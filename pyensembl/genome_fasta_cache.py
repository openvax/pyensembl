"""Shared canonical Ensembl DNA and conservative orphan pruning.

The versioned assembly accession and file metadata identify an upstream
artifact. Ensembl CHECKSUMS are Unix checksums, not cryptographic digests.
Custom sources are deliberately excluded from this namespace.

Reads take no locks and write nothing. Downloads and index builds hold a
lock for their object only; the cache-wide lock covers the brief updates
of release references, release removal, and pruning.
"""

from contextlib import contextmanager
import hashlib
import json
import logging
import os
from pathlib import Path
import re
import shutil
import time
from urllib.error import HTTPError, URLError
from urllib.parse import urlsplit
from urllib.request import Request, urlopen

import datacache
from filelock import FileLock, Timeout

from .download_cache import cache_root
from .common import parse_md5sum_manifest, read_json, remove_if_exists, write_json
from .genome_fasta import GenomeFasta

logger = logging.getLogger(__name__)
_KEY = re.compile(r"^[0-9a-f]{64}$")
_SOURCE_PATH = re.compile(r"^/pub/release-(\d+)/(?:[^/]+/)?fasta/([^/]+)/dna/([^/]+)$")
_DATED_PATH = re.compile(
    r"^/pub/ensemblorganisms/(GC[AF])/(\d{3})/(\d{3})/(\d{3})/([1-9]\d*)/"
    r"([a-z][a-z0-9_]*)/(\d{4}_(?:0[1-9]|1[0-2]))/genome/"
    r"(unmasked|softmasked|hardmasked)\.fa\.bgz$"
)
_DATED_MASKS = {"unmasked": "none", "softmasked": "soft", "hardmasked": "hard"}
_PROVIDERS = {"ftp.ensembl.org", "ftp.ensemblgenomes.ebi.ac.uk"}
_COMPONENT = re.compile(r"[A-Za-z0-9][A-Za-z0-9_.-]*")
_ACCESSION = re.compile(r"GCA_\d+\.\d+")
# Ensembl says "corresponds to GenBank Assembly ID"; Ensembl Genomes omits
# the label and puts the accession on the next line.
_README_ACCESSION = re.compile(
    r"represented here corresponds to(?:\s+GenBank Assembly ID)?\s+(GCA_\d+\.\d+)"
)
_DNA_FILENAME = re.compile(
    r"(.+)\.(dna|dna_sm|dna_rm)\.(toplevel|primary_assembly)\.fa\.gz"
)


def dna_cache_root():
    """Shared DNA root, beside every genome's cache directory."""
    return Path(cache_root()) / "dna_cache"


def shared_dna_root(cache_directory):
    """The shared DNA root for a release cache, or None if sharing is unsafe.

    Pruning finds references by scanning release caches beside the root, so
    sharing requires the <cache>/<reference>/<annotation> layout. Windows
    default (appdirs) paths are not nested this way.
    """
    root = dna_cache_root()
    return root if Path(cache_directory).parent.parent == root.parent else None


def _dated_source(source):
    url = urlsplit(source)
    if (url.scheme == "https" and url.netloc == "ftp.ebi.ac.uk"
            and not url.query and not url.fragment):
        return _DATED_PATH.fullmatch(url.path)
    return None


def _dated_dimensions(match):
    prefix, first, second, third, version, provider, _, masking = match.groups()
    return "%s_%s%s%s.%s" % (prefix, first, second, third, version), provider, masking


def is_canonical_source(source):
    url = urlsplit(source)
    return (
        url.scheme == "https"
        and url.netloc in _PROVIDERS
        and _SOURCE_PATH.fullmatch(url.path) is not None
    ) or _dated_source(source) is not None


def canonical_source_options(source):
    """(genome_fasta_type, genome_fasta_mask) of official Ensembl DNA, or None."""
    if not is_canonical_source(source):
        return None
    dated = _dated_source(source)
    if dated is not None:
        return "toplevel", _DATED_MASKS[dated.group(8)]
    source_match = _SOURCE_PATH.fullmatch(urlsplit(source).path)
    if source_match is None:
        return None
    _, species, filename = source_match.groups()
    prefix = species.capitalize() + "."
    match = filename.startswith(prefix) and _DNA_FILENAME.fullmatch(filename[len(prefix):])
    if not match:
        return None
    _, sequence_type, coverage = match.groups()
    return coverage, {"dna": "none", "dna_sm": "soft", "dna_rm": "hard"}[sequence_type]


def release_genome_fasta(source, cache_directory, install_string_function=None):
    """Shared storage for canonical Ensembl DNA, otherwise release-private."""
    if is_canonical_source(source) and shared_dna_root(cache_directory) is not None:
        cls = SharedGenomeFasta
    else:
        cls = GenomeFasta
    if cls is SharedGenomeFasta and _dated_source(source) is not None:
        # Before dated sharing, these files were private to each release.
        # Keep using an installed private copy in place, including read-only
        # indexes/manifests. A registered shared reference takes precedence.
        private = GenomeFasta(source, cache_directory, install_string_function)
        reference = Path(cache_directory) / "genome_fasta_refs" / (private.directory.name + ".json")
        if os.path.lexists(private.materialized_path) and not os.path.lexists(reference):
            return private
    return cls(source, cache_directory, install_string_function)


def _identity_key(identity):
    return hashlib.sha256(json.dumps(identity, sort_keys=True).encode()).hexdigest()


def _object_directory(root, identity):
    """Expose biological dimensions in the path; keep file revisions distinct."""
    if identity.get("platform") == "ensemblorganisms" or (
        isinstance(identity.get("source"), str) and _dated_source(identity["source"]) is not None
    ):
        return _dated_object_directory(root, identity)
    if "source" in identity:
        source = identity["source"]
        if not isinstance(source, str) or not is_canonical_source(source):
            raise ValueError("Invalid source in shared genome FASTA identity")
        url = urlsplit(source)
        source_match = _SOURCE_PATH.fullmatch(url.path)
        if source_match is None:
            raise ValueError("Invalid source in shared genome FASTA identity")
        release, species, filename = source_match.groups()
        filename = filename.replace(".%s.dna" % release, ".dna", 1)
        provider, accession = url.netloc, "unverified"
    else:
        provider = identity.get("provider")
        species = identity.get("species")
        filename = identity.get("filename")
        accession = identity.get("assembly")
        if not isinstance(accession, str) or not _ACCESSION.fullmatch(accession):
            raise ValueError("Invalid assembly in shared genome FASTA identity")
    if not isinstance(provider, str) or provider not in _PROVIDERS:
        raise ValueError("Invalid provider in shared genome FASTA identity")
    if not isinstance(species, str) or not _COMPONENT.fullmatch(species):
        raise ValueError("Invalid species in shared genome FASTA identity")
    prefix = species.capitalize() + "."
    if not isinstance(filename, str) or not filename.startswith(prefix):
        raise ValueError("Invalid filename in shared genome FASTA identity")
    match = _DNA_FILENAME.fullmatch(filename[len(prefix) :])
    if match is None:
        raise ValueError("Invalid DNA format in shared genome FASTA identity")
    reference, sequence_type, coverage = match.groups()
    if not _COMPONENT.fullmatch(reference):
        raise ValueError("Invalid reference in shared genome FASTA identity")
    masking = {"dna": "unmasked", "dna_sm": "softmasked", "dna_rm": "hardmasked"}[
        sequence_type
    ]
    return (
        Path(root)
        / species
        / provider
        / (reference + "-" + accession)
        / coverage
        / masking
        / "fasta"
        / _identity_key(identity)[:16]
    )


def _dated_object_directory(root, identity):
    if "source" in identity:
        source = identity["source"]
        match = _dated_source(source) if isinstance(source, str) else None
        if match is None:
            raise ValueError("Invalid source in dated shared genome FASTA identity")
        accession, provider, masking = _dated_dimensions(match)
        accession += "-unverified"
    else:
        accession = identity.get("assembly")
        provider = identity.get("annotation_provider")
        masking = identity.get("masking")
        if (identity.get("provider") != "ftp.ebi.ac.uk"
                or not isinstance(accession, str)
                or not re.fullmatch(r"GC[AF]_\d{9}\.[1-9]\d*", accession)
                or not isinstance(provider, str)
                or not re.fullmatch(r"[a-z][a-z0-9_]*", provider)
                or not isinstance(masking, str) or masking not in _DATED_MASKS
                or not isinstance(identity.get("md5"), str)
                or not re.fullmatch(r"[0-9a-f]{32}", identity["md5"])
                or type(identity.get("compressed_size")) is not int
                or identity["compressed_size"] <= 0):
            raise ValueError("Invalid dated shared genome FASTA identity")
    return (Path(root) / "ensemblorganisms" / "ftp.ebi.ac.uk" / accession
            / provider / "toplevel" / masking / "fasta" / _identity_key(identity)[:16])


def head_content_length(
    url, *, timeout=60, max_retries=3, retry_backoff=0.5, offline=None
):
    """Fetch Content-Length via HEAD with bounded retries on transient errors.

    Enforces ``DATACACHE_OFFLINE`` / ``OPENVAX_OFFLINE`` (or explicit
    ``offline``) via :func:`datacache.require_online` before issuing any
    remote request.

    Parameters
    ----------
    url : str
        URL to probe with an HTTP ``HEAD`` request.
    timeout : float, optional
        Per-attempt socket timeout in seconds. Default is ``60``.
    max_retries : int, optional
        Maximum number of attempts on transient HTTP or transport errors.
        Default is ``3``.
    retry_backoff : float, optional
        Initial delay in seconds before retrying, doubled on each attempt.
        Default is ``0.5``.
    offline : bool or None, optional
        Explicitly forbid (``True``) or allow (``False``) remote requests.
        Default ``None`` honors ``DATACACHE_OFFLINE`` and ``OPENVAX_OFFLINE``.

    Returns
    -------
    int
        Parsed ``Content-Length`` header in bytes.

    Raises
    ------
    datacache.OfflineError
        If offline mode forbids probing a remote URL.
    """
    datacache.require_online(url, offline=offline)
    last_error = None
    for attempt in range(max_retries):
        try:
            with urlopen(Request(url, method="HEAD"), timeout=timeout) as response:
                return int(response.headers["Content-Length"])
        except HTTPError as error:
            if 400 <= error.code < 500 and error.code not in (408, 429):
                raise
            last_error = error
        except (OSError, URLError) as error:
            last_error = error
        if attempt + 1 < max_retries:
            time.sleep(retry_backoff * (2 ** attempt))
    if last_error is None:
        raise ValueError("max_retries must be at least 1")
    raise last_error


def _dated_remote_identity(source, match):
    accession, provider, masking = _dated_dimensions(match)
    directory, filename = source.rsplit("/", 1)
    manifest = datacache.fetch_bytes(
        directory + "/md5sum.txt",
        timeout=60,
        max_bytes=4 * 1024 * 1024,
        allow_empty=True,
    ).decode("utf-8")
    md5 = parse_md5sum_manifest(manifest, filename)
    length = head_content_length(source, timeout=60)
    if length <= 0:
        raise ValueError("No compressed size for this FASTA")
    return dict(platform="ensemblorganisms", provider="ftp.ebi.ac.uk",
                assembly=accession, annotation_provider=provider, masking=masking,
                md5=md5, compressed_size=length)


def _check_object_identity(root, directory, identity):
    # Metadata-derived paths may never traverse links out of the owned tree.
    # The root itself may be a link, e.g. to a larger disk.
    for path in (directory, *directory.parents):
        if path == root:
            break
        if path.is_symlink():
            raise ValueError("Symlink in shared genome FASTA path: %s" % path)
    if not directory.exists():
        return
    if not directory.is_dir() or (directory / "object.json").is_symlink():
        raise ValueError("Invalid shared genome FASTA object: %s" % directory)
    # Check for visible files before reading object.json so a concurrent
    # installer publishing object.json between the two checks cannot be
    # observed as missing object.json alongside visible files (#560).
    try:
        has_visible_files = any(
            not path.name.startswith(".") for path in directory.iterdir()
        )
    except FileNotFoundError:
        return
    if not has_visible_files:
        return  # An interrupted install has not published any files yet.
    state = read_json(directory / "object.json")
    if not isinstance(state, dict) or state.get("identity") != identity:
        # Keep the full identity authoritative, even if short leaf keys collide.
        raise ValueError("Conflicting shared genome FASTA identity: %s" % directory)


def _remote_identity(source):
    """Fetch small metadata; incomplete identity falls back to a single URL."""
    fallback = {"source": source}
    if not is_canonical_source(source):
        return fallback
    url = urlsplit(source)
    try:
        dated = _dated_source(source)
        if dated is not None:
            return _dated_remote_identity(source, dated)
        source_match = _SOURCE_PATH.fullmatch(url.path)
        if source_match is None:
            raise ValueError("Invalid source in shared genome FASTA identity")
        release, species, filename = source_match.groups()
        directory = source.rsplit("/", 1)[0]
        readme = datacache.fetch_bytes(
            directory + "/README",
            timeout=60,
            max_bytes=1024 * 1024,
            allow_empty=True,
        ).decode("utf-8")
        assembly = _README_ACCESSION.search(readme)
        if assembly is None:
            raise ValueError("No versioned assembly accession")
        checksums = datacache.fetch_bytes(
            directory + "/CHECKSUMS",
            timeout=60,
            max_bytes=4 * 1024 * 1024,
            allow_empty=True,
        ).decode("utf-8")
        entries = [line.split() for line in checksums.splitlines()]
        checksum = next(
            (
                fields[:2]
                for fields in entries
                if len(fields) == 3
                and fields[2] == filename
                and all(value.isdigit() for value in fields[:2])
            ),
            None,
        )
        if checksum is None:
            raise ValueError("No checksum for this FASTA")
        length = head_content_length(source, timeout=60)
        if length > 0:
            return {
                "provider": url.netloc,
                "species": species,
                "assembly": assembly.group(1),
                "filename": filename.replace(".%s.dna" % release, ".dna", 1),
                "checksum": [int(value) for value in checksum],
                "compressed_size": length,
            }
    except datacache.OfflineError:
        raise
    except (OSError, URLError, ValueError, TypeError, KeyError, UnicodeError):
        pass
    logger.warning(
        "Cannot establish shared DNA identity for %s; using a release-specific object",
        source,
    )
    return fallback


@contextmanager
def dna_cache_lock(root=None):
    root = Path(root) if root is not None else dna_cache_root()
    root.mkdir(parents=True, exist_ok=True)
    with FileLock(str(root / ".lock")):
        yield root


def _object_lock(root, directory, timeout=-1):
    """Serialize writes to one object; its leaf key names the lock."""
    locks = Path(root) / ".locks"
    locks.mkdir(parents=True, exist_ok=True)
    return FileLock(str(locks / (Path(directory).name + ".lock")), timeout=timeout)


def _remove_staging_files(directory):
    # Only call with the object lock held: nothing else is writing here.
    for path in directory.iterdir():
        if path.name.startswith(".") and not path.is_dir():
            remove_if_exists(path)


class SharedGenomeFasta(GenomeFasta):
    """Canonical DNA with a per-release reference and a shared immutable key."""

    def __init__(self, source, cache_directory, install_string_function=None):
        if not is_canonical_source(source):
            raise ValueError("Only official Ensembl DNA can use the shared cache")
        self.root = shared_dna_root(cache_directory)
        if self.root is None:
            raise ValueError(
                "Release cache %s is outside the shared DNA cache layout"
                % cache_directory
            )
        super().__init__(source, cache_directory, install_string_function)
        source_key = hashlib.sha256(self.source.encode()).hexdigest()
        self.reference_path = (
            Path(cache_directory) / "genome_fasta_refs" / (source_key + ".json")
        )
        self.key = None
        self.identity = None
        self._load_reference()

    def _load_reference(self):
        state = read_json(self.reference_path)
        if (
            isinstance(state, dict)
            and state.get("source") == self.source
            and "shared_key" in state
        ):
            key = state["shared_key"]
            identity = state.get("identity")
            if (
                not isinstance(key, str)
                or not _KEY.fullmatch(key)
                or not isinstance(identity, dict)
                or _identity_key(identity) != key
            ):
                raise ValueError(
                    "Invalid shared genome FASTA reference: %s" % self.reference_path
                )
            # Unlocked selection is safe here because _register() writes
            # reference_path only after object.json and the FASTA payload are
            # published under the object lock.
            self._select(key, identity)

    def _select(self, key, identity):
        directory = _object_directory(self.root, identity)
        _check_object_identity(self.root, directory, identity)
        if self.key != key:
            self._forget_reader()
        self.key = key
        self.identity = identity
        self._use_directory(directory)

    @property
    def installed_path(self):
        # Without a registered identity there is nothing shared to read, and a
        # release-private copy must not stand in for it.
        return super().installed_path if self.key is not None else None

    def _reference_state(self):
        return {"source": self.source, "shared_key": self.key, "identity": self.identity}

    def _register(self):
        """Record this release's reference; the caller holds the object lock."""
        with dna_cache_lock(self.root):
            write_json(self.reference_path, self._reference_state())
            write_json(self.manifest_path, self._reference_state())

    def prepare(self, download=False, overwrite=False, show_progress=False):
        self._load_reference()  # Another process may have registered it.
        if not download or (not overwrite and self._is_registered()):
            # Installed and registered DNA needs no lock or write, so a
            # read-only cache can repeat downloads like annotation downloads.
            return super().prepare(show_progress=show_progress)
        if self.key is None or self.identity is None or overwrite:
            identity = _remote_identity(self.source)
            key = _identity_key(identity)
            directory = _object_directory(self.root, identity)
        else:
            key = self.key
            identity = self.identity
            directory = self.directory
        with _object_lock(self.root, directory):
            # Validate path safety and identity under the object lock so a
            # concurrent installer cannot race between directory creation and
            # object.json publication, and failed checks never mutate selection.
            self._select(key, identity)
            if overwrite or self.installed_path is None:
                self.directory.mkdir(parents=True, exist_ok=True)
                _remove_staging_files(self.directory)
                write_json(self.directory / "object.json", {"identity": identity})
                self._download(
                    expected_size=identity.get("compressed_size"),
                    show_progress=show_progress,
                    expected_md5=identity.get("md5"),
                )
            # Register before releasing the object lock so pruning cannot
            # remove the object in between.
            self._register()
        return super().prepare()

    def _is_registered(self):
        return (
            self.installed_path is not None
            and read_json(self.reference_path) == self._reference_state()
        )

    def remember(self):
        if self.key is None or self._is_registered():
            return  # Leave an up-to-date (possibly read-only) cache untouched.
        with _object_lock(self.root, self.directory):
            if self.installed_path is not None:  # Not pruned meanwhile.
                self._register()

    def _ensure_index(self, path, fingerprint, overwrite=False):
        if overwrite or not self._index_is_current(fingerprint):
            with _object_lock(self.root, self.directory):
                _remove_staging_files(self.directory)
                super()._ensure_index(path, fingerprint, overwrite=overwrite)


def _reference_manifests(root):
    # Path.glob can silently skip unreadable directories. Pruning must fail
    # closed if any annotation directory cannot be inspected.
    try:
        for reference in root.parent.iterdir():
            if reference == root or not reference.is_dir():
                continue
            for annotation in reference.iterdir():
                if not annotation.is_dir():
                    continue
                manifest = annotation / "genome_fasta.json"
                try:
                    manifest.lstat()
                except FileNotFoundError:
                    pass
                else:
                    yield manifest
                try:
                    for path in (annotation / "genome_fasta_refs").iterdir():
                        if path.name.endswith(".json"):
                            yield path
                except FileNotFoundError:
                    pass
    except OSError as error:
        raise ValueError(
            "Cannot safely prune: unable to inspect release references"
        ) from error


def _owned_objects(root):
    """Find semantic object leaves without following symlinked directories."""

    def inaccessible(error):
        raise ValueError(
            "Cannot safely prune: unable to inspect DNA objects"
        ) from error

    # os.walk lists a symlinked root itself but no symlinks below it.
    for current, directories, files in os.walk(
        root, followlinks=False, onerror=inaccessible
    ):
        directory = Path(current)
        directories[:] = [
            name for name in directories if not (directory / name).is_symlink()
        ]
        if "object.json" not in files or (directory / "object.json").is_symlink():
            continue
        state = read_json(directory / "object.json")
        if not isinstance(state, dict) or not isinstance(state.get("identity"), dict):
            continue
        identity = state["identity"]
        try:
            expected = _object_directory(root, identity)
        except ValueError:
            continue
        if directory == expected:
            yield directory, _identity_key(identity)


def prune_genome_fastas(dry_run=False, cache_root=None):
    """Remove owned shared objects with no release references.

    Return (path, bytes) pairs. Malformed manifests abort the entire operation;
    dry_run performs the same reference checks without removing anything.
    Objects being downloaded or indexed are skipped. Attached local files,
    private downloads, and symlinks are never candidates.
    """
    root = Path(cache_root) if cache_root is not None else dna_cache_root()
    if not root.exists():
        return []
    with dna_cache_lock(root):
        referenced = set()
        for path in _reference_manifests(root):
            state = read_json(path)
            if not isinstance(state, dict) or not isinstance(state.get("source"), str):
                raise ValueError(
                    "Cannot safely prune: invalid genome FASTA manifest %s" % path
                )
            if "shared_key" in state:
                key = state["shared_key"]
                identity = state.get("identity")
                if (
                    not isinstance(key, str)
                    or not _KEY.fullmatch(key)
                    or not isinstance(identity, dict)
                    or _identity_key(identity) != key
                ):
                    raise ValueError(
                        "Cannot safely prune: invalid shared reference %s" % path
                    )
                try:
                    _object_directory(root, identity)
                except ValueError as error:
                    raise ValueError(
                        "Cannot safely prune: invalid shared reference %s" % path
                    ) from error
                referenced.add(key)
        candidates = []
        for directory, key in sorted(_owned_objects(root)):
            if key in referenced:
                continue
            try:
                with _object_lock(root, directory, timeout=0):
                    # Never traverse symlinked entries or report external sizes.
                    size = sum(
                        path.lstat().st_size
                        for path in directory.iterdir()
                        if not path.is_dir()
                    )
                    if not dry_run:
                        shutil.rmtree(directory)
            except Timeout:
                continue  # An install or index build is using it.
            candidates.append((str(directory), size))
        return candidates
