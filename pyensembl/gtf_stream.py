# Licensed under the Apache License, Version 2.0 (the "License");
# you may not use this file except in compliance with the License.
# You may obtain a copy of the License at
#
#     http://www.apache.org/licenses/LICENSE-2.0
#
# Unless required by applicable law or agreed to in writing, software
# distributed under the License is distributed on an "AS IS" BASIS,
# WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
# See the License for the specific language governing permissions and
# limitations under the License.

"""Fast chunked binary GTF streaming for sparse transcript metadata (#593).

Avoids millions of per-line Python ``GzipFile.readline()`` calls and full
DataFrame materialization when reading sparse GTF attributes (``tag``,
``transl_table``, ``translation_table``) from compressed or plain GTF files.
"""

from collections import OrderedDict
import gzip
from os.path import abspath, isfile
import re
from typing import Any

from .common import file_fingerprint

GZIP_MAGIC = b"\x1f\x8b"
CHUNK_BYTES = 4 << 20  # 4 MiB binary chunks for fast C memmem scanning
ATTR_BATCH_SIZE = 4096
MAX_PROCESS_SCAN_CACHE = 8

# Strict left-to-right GTF attribute parser: consumes quoted strings intact
# (so semicolons inside quotes like `note "a; tag b";` are never misparsed).
# Any line containing backslash escapes or non-standard syntax falls back to
# gtfparse.attribute_parsing.expand_attribute_strings.
_GTF_ATTR_TOKEN_RE = re.compile(
    r'\s*([^\s;="\']+)\s+(?:"([^"\\]*)"|\'([^\'\\]*)\'|([^\s;"\'\\]+))\s*(?:;|$)'
)

_PROCESS_METADATA_CACHE: OrderedDict[
    tuple[str, Any],
    tuple[dict[str, set[str]], str | None, dict[str, frozenset[str]]],
] = OrderedDict()


def open_gtf_binary(path: str):
    """Open a plain or gzip-compressed GTF file for streaming binary reads."""
    raw = open(path, "rb")
    try:
        magic = raw.read(2)
        raw.seek(0)
        if magic == GZIP_MAGIC:
            return gzip.GzipFile(fileobj=raw, mode="rb")
    except Exception:
        raw.close()
        raise
    return raw


def _iter_needle_lines_in_block(body: bytes, needle: bytes):
    """Jump directly to lines in ``body`` containing ``needle`` via C ``bytes.find``."""
    pos = 0
    body_len = len(body)
    find = body.find
    rfind = body.rfind
    while True:
        idx = find(needle, pos)
        if idx == -1:
            break
        line_end = find(b"\n", idx)
        if line_end == -1:
            line_end = body_len
        pos = line_end + 1
        line_start = rfind(b"\n", 0, idx) + 1
        if body[line_start] == 35:  # '#'
            continue
        if line_end > line_start and body[line_end - 1] == 13:  # '\r'
            yield body[line_start : line_end - 1]
        else:
            yield body[line_start:line_end]


def iter_matching_gtf_lines(
    path: str,
    needles: tuple[bytes, ...],
    *,
    chunk_size: int = CHUNK_BYTES,
):
    """Yield non-comment GTF lines containing at least one byte ``needle``.

    Reads ``chunk_size`` binary blocks and jumps directly to matching lines via
    C ``bytes.find`` without splitting non-matching lines, retaining only the
    trailing partial line across chunk boundaries so boundary-straddling
    matches are never missed.

    Parameters
    ----------
    path : str
        Path to a plain or gzipped GTF file.
    needles : tuple of bytes
        Byte substrings; only lines containing at least one needle are yielded.
    chunk_size : int, optional
        Binary read block size in bytes (default 4 MiB).

    Yields
    ------
    bytes
        Raw matching GTF lines without trailing newline characters.
    """
    handle = open_gtf_binary(path)
    underlying = getattr(handle, "fileobj", None)
    try:
        carry = b""
        single_needle = needles[0] if len(needles) == 1 else None
        while True:
            chunk = handle.read(chunk_size)
            if not chunk:
                break
            if not carry and not any(needle in chunk for needle in needles):
                last_nl = chunk.rfind(b"\n")
                carry = chunk[last_nl + 1 :] if last_nl != -1 else chunk
                continue
            data = carry + chunk if carry else chunk
            last_nl = data.rfind(b"\n")
            if last_nl == -1:
                carry = data
                continue
            body = data[:last_nl]
            carry = data[last_nl + 1 :]
            if single_needle is not None:
                if single_needle in body:
                    yield from _iter_needle_lines_in_block(body, single_needle)
            else:
                present = [needle for needle in needles if needle in body]
                if len(present) == 1:
                    yield from _iter_needle_lines_in_block(body, present[0])
                elif present:
                    seen_starts: set[int] = set()
                    for needle in present:
                        pos = 0
                        body_len = len(body)
                        find = body.find
                        rfind = body.rfind
                        while True:
                            idx = find(needle, pos)
                            if idx == -1:
                                break
                            line_end = find(b"\n", idx)
                            if line_end == -1:
                                line_end = body_len
                            pos = line_end + 1
                            line_start = rfind(b"\n", 0, idx) + 1
                            if line_start in seen_starts or body[line_start] == 35:
                                continue
                            seen_starts.add(line_start)
                            if line_end > line_start and body[line_end - 1] == 13:
                                yield body[line_start : line_end - 1]
                            else:
                                yield body[line_start:line_end]
        if carry and carry[0] != 35:
            line = carry.rstrip(b"\r\n")
            if line and any(needle in line for needle in needles):
                yield line
    finally:
        handle.close()
        if underlying is not None:
            underlying.close()


def _extract_attr_column_bytes(line: bytes, feature_pos: int, feature_len: int) -> bytes | None:
    """Return the 9th-column bytes after ``\t<feature>\t`` without allocating a 9-list."""
    # Columns after feature: start, end, score, strand, frame -> 5 tabs.
    tab = line.find(b"\t", feature_pos + feature_len)
    for _ in range(4):
        if tab == -1:
            return None
        tab = line.find(b"\t", tab + 1)
    if tab == -1:
        return None
    return line[tab + 1 :].strip()


def _fast_extract_standard_tags(attr: bytes) -> tuple[str, list[str]] | None:
    """Extract ``(transcript_id, [tags])`` directly from canonical double-quoted GTF bytes.

    Mathematically guaranteed sound when every attribute has the canonical
    ``key "val";`` shape with no backslashes, single quotes, or embedded
    semicolons/quotes: ``'"; '`` cannot occur inside a double-quoted value.
    Returns ``None`` to fall back to the general parser on any other syntax.
    """
    if b"\\" in attr or b"'" in attr or not attr.endswith(b'";'):
        return None
    n_semi = attr.count(b";")
    if (
        attr.count(b'";') != n_semi
        or attr.count(b'"') != 2 * n_semi
        or attr.count(b'"; ') != n_semi - 1
        or b'";  ' in attr
        or b'";\t' in attr
        or b'tag  "' in attr
        or b'tag\t"' in attr
        or b'transcript_id  "' in attr
        or b'transcript_id\t"' in attr
    ):
        return None
    # Locate canonical top-level `transcript_id "..."` (at start or after `"; `).
    if attr.startswith(b'transcript_id "'):
        ts = 15
    else:
        ti = attr.find(b'"; transcript_id "')
        if ti == -1:
            return None
        ts = ti + 18
    te = attr.find(b'"', ts)
    if te == -1:
        return None
    # Reject repeated transcript_id attributes so fallback handles them identically.
    if attr.find(b'"; transcript_id "', te) != -1:
        return None
    tid = attr[ts:te].decode("utf-8", errors="replace")
    if not tid:
        return None

    found: list[str] = []
    if attr.startswith(b'tag "'):
        ge = attr.find(b'"', 5)
        if ge == -1:
            return None
        found.append(attr[5:ge].decode("utf-8", errors="replace"))
        tpos = ge
    else:
        tpos = 0
    while True:
        gi = attr.find(b'"; tag "', tpos)
        if gi == -1:
            break
        gs = gi + 8
        ge = attr.find(b'"', gs)
        if ge == -1:
            return None
        found.append(attr[gs:ge].decode("utf-8", errors="replace"))
        tpos = ge
    # If `tag` also appears with non-canonical spacing (e.g. `";  tag "`),
    # fall back only when our count of `; tag "` doesn't cover `tag` hits cleanly.
    if not found:
        return None
    return tid, found


def parse_gtf_attributes_fast(
    attr_text: str,
    target_keys: frozenset[str],
) -> dict[str, list[str]] | None:
    """Parse standard GTF attributes strictly left-to-right, returning ``None`` on fallback.

    Respects quoted strings containing semicolons (for example
    ``note "irrelevant; transl_table 9";``). Returns ``None`` if any backslash
    escape or unconsumed token appears so callers can delegate to
    ``gtfparse.attribute_parsing.expand_attribute_strings``.

    Parameters
    ----------
    attr_text : str
        Ninth-column GTF attribute string.
    target_keys : frozenset of str
        Attribute keys whose values should be collected.

    Returns
    -------
    dict of str to list of str, or None
        Collected raw values per requested key, or ``None`` if fallback parsing
        is required.
    """
    text = attr_text.strip()
    if not text:
        return {}
    if "\\" in text:
        return None
    length = len(text)
    pos = 0
    collected: dict[str, list[str]] = {}
    match_fn = _GTF_ATTR_TOKEN_RE.match
    while pos < length:
        match = match_fn(text, pos)
        if match is None:
            return None
        key = match.group(1)
        if key in target_keys:
            value = match.group(2)
            if value is None:
                value = match.group(3)
                if value is None:
                    value = match.group(4)
            if value is not None:
                collected.setdefault(key, []).append(value)
        pos = match.end()
    return collected


def parse_tag_strings(values: list[str]) -> frozenset[str]:
    """Normalize raw GTF ``tag`` values into a distinct ``frozenset[str]``."""
    tags: set[str] = set()
    for raw in values:
        if not raw:
            continue
        if "," in raw:
            for part in raw.split(","):
                stripped = part.strip()
                if stripped:
                    tags.add(stripped)
        else:
            stripped = raw.strip()
            if stripped:
                tags.add(stripped)
    return frozenset(tags)


def _flush_genetic_code_fallback(
    chunk: list[str],
    result: dict[str, set[str]],
    path: str,
) -> None:
    from gtfparse.attribute_parsing import expand_attribute_strings

    expanded = expand_attribute_strings(
        chunk,
        missing_value=None,
        usecols=("transcript_id", "transl_table", "translation_table"),
    )
    ids = expanded.get("transcript_id")
    t1 = expanded.get("transl_table")
    t2 = expanded.get("translation_table")
    for i in range(len(chunk)):
        identifier = ids[i] if ids is not None else None
        raw_values = (
            t1[i] if t1 is not None else None,
            t2[i] if t2 is not None else None,
        )
        cleaned = [
            item.strip()
            for value in raw_values
            if value is not None
            for item in str(value).split(",")
            if item.strip()
        ]
        if cleaned:
            if not identifier or "," in str(identifier):
                raise ValueError(
                    "Malformed translation-table declaration in %s" % path
                )
            result.setdefault(str(identifier), set()).update(cleaned)


def _flush_tag_fallback(
    chunk: list[str],
    result: dict[str, set[str]],
) -> None:
    from gtfparse.attribute_parsing import expand_attribute_strings

    expanded = expand_attribute_strings(
        chunk,
        missing_value=None,
        usecols=("transcript_id", "tag"),
    )
    ids = expanded.get("transcript_id")
    tag_values = expanded.get("tag")
    if ids is None or tag_values is None:
        return
    for identifier, raw_tags in zip(ids, tag_values):
        if not identifier or not raw_tags:
            continue
        parsed = parse_tag_strings([str(raw_tags)])
        if parsed:
            result.setdefault(str(identifier), set()).update(parsed)


def _record_fast_genetic_code(
    parsed: dict[str, list[str]],
    result: dict[str, set[str]],
    path: str,
) -> None:
    raw_values = [
        *parsed.get("transl_table", ()),
        *parsed.get("translation_table", ()),
    ]
    cleaned = [
        item.strip()
        for value in raw_values
        for item in value.split(",")
        if item.strip()
    ]
    if not cleaned:
        return
    tx_ids = [tid.strip() for tid in parsed.get("transcript_id", ()) if tid.strip()]
    unique_ids = set(tx_ids)
    if len(unique_ids) != 1 or "," in next(iter(unique_ids)):
        raise ValueError("Malformed translation-table declaration in %s" % path)
    result.setdefault(next(iter(unique_ids)), set()).update(cleaned)


def _record_fast_tags(
    parsed: dict[str, list[str]],
    result: dict[str, set[str]],
) -> None:
    raw_tags = parsed.get("tag")
    tx_ids = parsed.get("transcript_id")
    if not raw_tags or not tx_ids:
        return
    tags = parse_tag_strings(raw_tags)
    if tags:
        identifier = ",".join(tx_ids) if len(tx_ids) > 1 else tx_ids[0]
        if identifier:
            result.setdefault(identifier, set()).update(tags)


def _record_tag_list(tid: str, found: list[str], result: dict[str, set[str]]) -> None:
    existing = result.get(tid)
    if existing is None:
        tag_set: set[str] = set()
        for raw in found:
            if "," in raw:
                for part in raw.split(","):
                    stripped = part.strip()
                    if stripped:
                        tag_set.add(stripped)
            else:
                stripped = raw.strip()
                if stripped:
                    tag_set.add(stripped)
        if tag_set:
            result[tid] = tag_set
    else:
        for raw in found:
            if "," in raw:
                for part in raw.split(","):
                    stripped = part.strip()
                    if stripped:
                        existing.add(stripped)
            else:
                stripped = raw.strip()
                if stripped:
                    existing.add(stripped)


def stream_gtf_genetic_codes(path: str) -> dict[str, set[str]]:
    """Stream ``transl_table``/``translation_table`` declarations from a GTF.

    Uses chunked binary scanning so GTF files without translation-table
    declarations skip all line splitting and attribute parsing in C.
    """
    result: dict[str, set[str]] = {}
    fallback_chunk: list[str] = []
    needles = (b"transl_table", b"translation_table")
    features = frozenset((b"transcript", b"CDS"))
    target_keys = frozenset(("transcript_id", "transl_table", "translation_table"))

    for line in iter_matching_gtf_lines(path, needles):
        parts = line.split(b"\t", 8)
        if len(parts) < 9 or parts[2] not in features:
            continue
        attr_text = parts[8].decode("utf-8", errors="replace").strip()
        parsed = parse_gtf_attributes_fast(attr_text, target_keys)
        if parsed is None:
            fallback_chunk.append(attr_text)
            if len(fallback_chunk) >= ATTR_BATCH_SIZE:
                _flush_genetic_code_fallback(fallback_chunk, result, path)
                fallback_chunk.clear()
        else:
            _record_fast_genetic_code(parsed, result, path)
    if fallback_chunk:
        _flush_genetic_code_fallback(fallback_chunk, result, path)
    return result


def stream_gtf_transcript_tags(path: str) -> dict[str, frozenset[str]]:
    """Stream transcript ``tag`` attributes from a GTF using chunked binary I/O."""
    if not isfile(path):
        return {}
    collected: dict[str, set[str]] = {}
    fallback_chunk: list[str] = []
    needles = (b"\ttranscript\t",)
    target_keys = frozenset(("transcript_id", "tag"))

    for line in iter_matching_gtf_lines(path, needles):
        if b"tag" not in line:
            continue
        feature_pos = line.find(b"\ttranscript\t")
        if feature_pos == -1 or line.count(b"\t", 0, feature_pos) != 1:
            parts = line.split(b"\t", 8)
            if len(parts) < 9 or parts[2] != b"transcript":
                continue
            attr_bytes = parts[8].strip()
        else:
            attr_bytes = _extract_attr_column_bytes(line, feature_pos, 12)
            if attr_bytes is None:
                continue
        fast = _fast_extract_standard_tags(attr_bytes)
        if fast is not None:
            _record_tag_list(fast[0], fast[1], collected)
            continue
        attr_text = attr_bytes.decode("utf-8", errors="replace")
        parsed = parse_gtf_attributes_fast(attr_text, target_keys)
        if parsed is None:
            fallback_chunk.append(attr_text)
            if len(fallback_chunk) >= ATTR_BATCH_SIZE:
                _flush_tag_fallback(fallback_chunk, collected)
                fallback_chunk.clear()
        else:
            _record_fast_tags(parsed, collected)
    if fallback_chunk:
        _flush_tag_fallback(fallback_chunk, collected)
    return {tid: frozenset(tags) for tid, tags in collected.items()}


def stream_gtf_genetic_codes_and_tags(
    path: str,
) -> tuple[dict[str, set[str]], str | None, dict[str, frozenset[str]]]:
    """Stream both genetic-code declarations and transcript tags in one GTF pass (#593).

    Returns ``(genetic_codes, genetic_code_error, transcript_tags)`` so a
    malformed ``transl_table`` attribute raises only when genetic-code
    declarations are queried and never breaks unrelated tag lookups.
    """
    codes: dict[str, set[str]] = {}
    code_error: str | None = None
    tags_raw: dict[str, set[str]] = {}
    code_fallback: list[str] = []
    tag_fallback: list[str] = []
    needles = (b"transl_table", b"translation_table", b"\ttranscript\t")
    code_features = frozenset((b"transcript", b"CDS"))
    all_keys = frozenset(("transcript_id", "transl_table", "translation_table", "tag"))

    for line in iter_matching_gtf_lines(path, needles):
        has_code = b"transl_table" in line or b"translation_table" in line
        has_tag = b"\ttranscript\t" in line and b"tag" in line
        if not has_code and not has_tag:
            continue
        if has_tag and not has_code:
            feature_pos = line.find(b"\ttranscript\t")
            if feature_pos != -1 and line.count(b"\t", 0, feature_pos) == 1:
                attr_bytes = _extract_attr_column_bytes(line, feature_pos, 12)
                if attr_bytes is not None:
                    fast = _fast_extract_standard_tags(attr_bytes)
                    if fast is not None:
                        _record_tag_list(fast[0], fast[1], tags_raw)
                        continue
        parts = line.split(b"\t", 8)
        if len(parts) < 9:
            continue
        feature = parts[2]
        want_code = has_code and feature in code_features and code_error is None
        want_tag = has_tag and feature == b"transcript"
        if not want_code and not want_tag:
            continue
        attr_text = parts[8].decode("utf-8", errors="replace").strip()
        parsed = parse_gtf_attributes_fast(attr_text, all_keys)
        if parsed is None:
            if want_code:
                code_fallback.append(attr_text)
                if len(code_fallback) >= ATTR_BATCH_SIZE:
                    try:
                        _flush_genetic_code_fallback(code_fallback, codes, path)
                    except ValueError as exc:
                        code_error = str(exc)
                    code_fallback.clear()
            if want_tag:
                tag_fallback.append(attr_text)
                if len(tag_fallback) >= ATTR_BATCH_SIZE:
                    _flush_tag_fallback(tag_fallback, tags_raw)
                    tag_fallback.clear()
        else:
            if want_code:
                try:
                    _record_fast_genetic_code(parsed, codes, path)
                except ValueError as exc:
                    code_error = str(exc)
            if want_tag:
                _record_fast_tags(parsed, tags_raw)

    if code_fallback and code_error is None:
        try:
            _flush_genetic_code_fallback(code_fallback, codes, path)
        except ValueError as exc:
            code_error = str(exc)
    if tag_fallback:
        _flush_tag_fallback(tag_fallback, tags_raw)
    return codes, code_error, {tid: frozenset(values) for tid, values in tags_raw.items()}


def cached_gtf_metadata_scan(
    path: str,
) -> tuple[dict[str, set[str]], str | None, dict[str, frozenset[str]]]:
    """Return ``(genetic_codes, code_error, transcript_tags)`` from one GTF scan, memoized per process.

    Keyed by ``(abspath(path), file_fingerprint(path))`` so edits to the GTF
    invalidate immediately and zero files are ever written to disk.
    """
    resolved = abspath(path)
    fp = tuple(file_fingerprint(resolved))
    key = (resolved, fp)
    cached = _PROCESS_METADATA_CACHE.get(key)
    if cached is not None:
        _PROCESS_METADATA_CACHE.move_to_end(key)
        return cached
    scanned = stream_gtf_genetic_codes_and_tags(resolved)
    if tuple(file_fingerprint(resolved)) == fp:
        _PROCESS_METADATA_CACHE[key] = scanned
        while len(_PROCESS_METADATA_CACHE) > MAX_PROCESS_SCAN_CACHE:
            _PROCESS_METADATA_CACHE.popitem(last=False)
    return scanned


def clear_gtf_metadata_scan_cache() -> None:
    """Clear the process-local GTF metadata scan cache."""
    _PROCESS_METADATA_CACHE.clear()
