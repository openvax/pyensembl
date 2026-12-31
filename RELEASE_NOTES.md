# Release notes

Changes in each published version, newest first. These notes start at 2.27.2;
earlier versions are available as [Git tags](https://github.com/openvax/pyensembl/tags).

## 2.48.11

- Avoid triggering `BareIdIndexView.__len__()` / full-table `_all_bare_ids()` SQLite scans on missing transcript or protein IDs in `lookup_sequence_with_version_fallback` and `lookup_sequence_length_with_version_fallback` (#614).
- Persist the sparse `transcript_id -> translation_table` map in `_pyensembl_genetic_code_source` during indexing and `upgrade_index()`, replacing the unindexed full-table `CDS` scan in `AnnotationGeneticCodes.read_index()` with an O(1) metadata read while staying read-only compatible with older SQLite caches (#615).

## 2.48.10

- Run `pyensembl` without arguments to list the actions. If you mistype a flag before selecting an action, the error now identifies it (#616).

## 2.48.8

- Show and validate options per action. Reject unsupported selectors before pruning shared DNA (#611).

## 2.48.7

- Allow callers to roll back `drop_all_tables(commit=False)` even when no transaction was open (#608).
- Honor reserved SQLite names for every index in a batch when given a one-shot iterator (#609).

## 2.48.6

- Detect and reject conflicting normalized transcript-to-gene assignments in `Genome.transcript_to_gene_map()` before caching, reporting the original transcript and gene IDs deterministically regardless of GTF row order (both with and without a `gene_name` column) while permitting agreeing duplicate rows (#602).

## 2.48.5

- Store newly built FASTA sequence caches as block-compressed, on-demand SQLite indexes (`.seq.sqlite`) with bounded LRU caches via `FastaSequenceIndex` so single-transcript/protein lookups, membership checks, and version lookups avoid retaining multi-hundred-megabyte FASTA dictionaries in RAM (#605).
- Compute `Transcript.complete` from cached SQLite start/stop codon offsets and `SequenceData.sequence_length()` without materializing full cDNA/ncRNA sequences in memory, including streaming length scans on legacy `.json.gz` caches (#605).
- Extend `Genome.upgrade_index()` to upgrade legacy `.json.gz` / `.pickle` FASTA caches to `.seq.sqlite` in place while preserving full offline read-only compatibility for existing caches.

## 2.48.3

- Preserve explicit cache directories and local annotation paths in JSON, including `pathlib.Path` inputs. Resolve relative cache directories when constructed so later working-directory changes cannot redirect cleanup (#599).
- Reject recursive cache removal of the working directory, home directory, their ancestors and filesystem roots (#600). Recreate archives that lost their original paths when serialized by older versions.

## 2.48.2

- Require serializable 2.x (#597, #598).

## 2.48.0

- Eliminate repeated full-GTF cold-start scans on existing schema-3 SQLite databases (#593) and accelerate FASTA sequence dictionary loading:
  - Add `pyensembl.gtf_stream` with 4 MiB chunked binary GTF scanning, fast strict left-to-right GTF attribute parsing (with automatic `gtfparse` fallback), and a single-pass process-memoized scan shared by `AnnotationGeneticCodes` and `AnnotationTranscriptTags` while keeping legacy caches read-only and byte-identical.
  - Add explicit opt-in `Database.upgrade_metadata_columns()` and `Genome.upgrade_index()` to add missing `tag`, `transl_table`, and `translation_table` columns to existing writable schema-3 databases in place from a single streaming pass, eliminating GTF fallback scans across subsequent processes.
  - Fix stale tag reads in `AnnotationTranscriptTags.read_index()` when a remote-origin GTF on disk changes after indexing.
  - Accelerate `iter_fasta_ids` via 1 MiB chunked `\n>` scanning, add `ENS`/dot fast guards to `split_versioned_id` and `normalize_ensembl_id`, and streamline `SequenceData._add_to_fasta_dictionary` and `validate_sequence_dictionary`.

## 2.47.0

- Expose transcript GTF ``tag`` metadata and ``ccds_id`` on ``Transcript`` and ``Genome`` (#591):
  - Store the GTF ``tag`` column in newly indexed SQLite databases and expose ``Transcript.ccds_id``, ``Transcript.tags`` (``frozenset[str]``), ``Transcript.is_mane_select``, ``Transcript.is_mane_plus_clinical``, ``Transcript.is_ensembl_canonical``, and ``Genome.transcript_tags(transcript_id)``.
  - Preserve full read-only compatibility with pre-existing schema-3 databases by falling back to a cached streaming GTF scan when the SQLite ``transcript`` table predates the ``tag`` column.

## 2.46.2

- Preserve GENCODE's `_PAR_Y` locus suffix across `split_versioned_id`,
  `Database.installed_versions`, `SequenceData`, and versioned ID formatting so
  normalized `_PAR_Y` IDs round-trip cleanly into `Genome`, `Database`, and
  sequence lookups while remaining distinct from X-chromosome loci (#589).

## 2.45.0

- Scan all FASTA headers when validating legacy `.pickle` caches so mixed files
  with pipe-delimited or versioned IDs after an ordinary first header rebuild
  into the current versioned `.json.gz` format, while keeping current `.json.gz`
  loads fast (#582).
- Reject conflicting sequences for duplicate identifiers across multiple FASTA
  files in `SequenceData` with both source paths in the error, while keeping
  identical repeats accepted and order-independent (#583).
- Add canonical Ensembl/GENCODE ID helpers (`normalize_ensembl_id`,
  `parse_gencode_fasta_id`, `GencodeTranscriptHeader`) preserving `_PAR_Y` and
  bulk `Genome.transcript_to_gene_map()` (#585).

## 2.44.16

- Compute `Transcript.spliced_offset()` and `Transcript.__len__()` from cached
  `exon_intervals` rather than rebuilding `Transcript.exons` via SQLite on every
  call (#581).

## 2.44.15

- Honor `DownloadCache` validators on cache hits and local files. Validate
  staged copies before replacing a previously cached file (#579).

## 2.44.14

- Isolate FASTA iterators, keep full non-GENCODE pipe-delimited identifiers,
  and reject conflicting records with the same ID in one file (#575–#577).
  Earlier JSON sequence indexes rebuild from the FASTA on next use.

## 2.43.0

- Deduplicate `pyensembl.cli.help` onto the shared stdlib-only
  `datacache.cli_help` module, bumping the dependency to
  `datacache>=1.38.0,<2.0.0` while preserving every public symbol exported by
  `pyensembl.cli.help`.
- Enforce `datacache.require_online()` in
  `genome_fasta_cache.head_content_length()` and propagate
  `datacache.OfflineError` out of shared DNA remote-identity probing so
  `OPENVAX_OFFLINE` / `DATACACHE_OFFLINE` / `--offline` refuse remote HEAD and
  metadata probes immediately without creating partial cache directories.
- Enable `strict: true` in `mkdocs.yml` so documentation builds fail on any
  broken links, omitted files, or warnings.

## 2.42.1

- Simplify runtime dependency declaration from `datacache[progress]>=1.34.0,<2.0.0`
  to `datacache>=1.34.0,<2.0.0` now that `datacache` includes `tqdm` in its
  base package, while keeping `pyfaidx` for indexed random FASTA access and
  preserving the empty `pyensembl[progress]` compatibility extra (#500).

## 2.42.0

- Add shared subtle cyan CLI help and table styling in `pyensembl.cli.help`
  (`color_enabled`, `style_help`, `style_table_header`, `classify_status`,
  `style_status`, `HelpFormatter`, `HelpArgumentParser` with `color=False` on
  Python 3.14+ and plain `format_help()`), matching the OpenVax toolkit palette:
  one cyan hue (`\033[36m`), bold cyan headings/table headers, bold `usage:`,
  and dim/yellow status cells only, gated on TTY plus `NO_COLOR` and `TERM=dumb`
  (#514).
- Apply `HelpArgumentParser` to `pyensembl.cli.parser`, bold cyan headers and
  dim/yellow status styling to `pyensembl.cli.formatting.format_table()`,
  `list`, `dirs`, `inspect`, `verify`, and `available`, and ensure every CLI
  entry module (`pyensembl/shell.py`, `pyensembl/cli/main.py`) carries the
  `# PYTHON_ARGCOMPLETE_OK` marker within its first 1024 bytes (#514).

## 2.41.0

- Distinguish unambiguous FASTA contig naming aliases (such as `1` vs `chr1`,
  `MT` vs `chrM`, and version-preserving UCSC unplaced/unlocalized/alt/fix
  scaffold names) from genuinely unavailable or ambiguously aliased contigs
  in `Genome.index()` warnings, adding public `contig_alias_key()`,
  `GenomeFasta.classify_contigs()`, and `format_contig_coverage_warning()`
  helpers while retaining explicit assembly-identity disclaimers (#501).
- Route derived FASTA sequence-dictionary caches through a new public
  `datacache`-backed `pyensembl.fasta_cache` module (`FastaDictionaryCache`,
  `load_fasta_dictionary()`, `save_fasta_dictionary()`,
  `cached_dictionary_lost_versions()`) using a safe, versioned gzipped-JSON
  format (`.json.gz`) for newly written caches while preserving offline and
  read-only compatibility with existing legacy `.pickle` caches (#506).
- Split `pyensembl/shell.py` into a `pyensembl/cli/` package (`main`,
  `parser`, `formatting`, `logging_config`, `selection`, `install`, `listing`,
  `available`, `inspect`, `verify`, `delete`) with documented public
  functions, explicit parameters on `run_available()`, `selects_catalogue()`,
  and `available_catalogue()`, promoted `install_genome()` and
  `progress_available()` APIs, and `pyensembl.shell:run` / console script
  preserved unchanged (#504).

## 2.40.0

- Promote all cross-module underscore helpers to documented public APIs with NumPy
  docstrings: `versioned_ids.split_versioned_id()`, `common.atomic_output()`,
  `common.publish_file()`, `common.staging_path()`, `common.remove_if_exists()`,
  `common.read_progress()`, `common.read_json()`, `common.write_json()`,
  `download_cache.default_cache_directory()`, `download_cache.same_file_bytes()`,
  `DownloadCache.cache_path()`, `assembly.assembly_matches()`, and
  `dated_releases.cached_annotation_dates()` (#519).
- Add public `Species` registry accessors (`Species.all()`, `Species.get_by_latin_name()`,
  `Species.all_reference_names()`, `Species.get_by_reference_name()`,
  `Species.newest_release`) and public `Genome`/`EnsemblRelease` APIs
  (`annotation_sources()`, `annotation_status()`, `genome_fasta_status()`,
  `source_translation_table()`, `gtf_path_or_url`, `uses_annotation_checksums()`,
  `pinned_source_checksums()`, `pin_source_checksum()`), removing all cross-module
  reads/mutations of private attributes and deduplicating newest-release lookups (#519).
- Add AST boundary tests preventing cross-module private imports/attribute access (#519)
  and strengthen lazy-import subprocess tests confirming zero `EnsemblRelease`
  construction or cache inspection on `import pyensembl` (#510).

## 2.39.1

- Promote `AnnotationGeneticCodes.read_gtf()`, `AnnotationGeneticCodes.read_index()`,
  `AnnotationGeneticCodes.file_state()`, `add_translation_table_declarations()`,
  `genome_fasta_cache.head_content_length()`, and `ensembl_metadata.fetch_metadata_json()`
  to documented public APIs instead of private underscore helpers.

## 2.39.0

- Route remote metadata and checksum manifest GET requests (`annotation_integrity`,
  `genome_fasta_cache`, `ensembl_metadata`) through `datacache.fetch_bytes()` so
  they inherit datacache's retry/backoff, `User-Agent`, and `max_bytes` handling,
  and add bounded retries to `genome_fasta_cache` HEAD size checks (#517, #521).
- Replace the duplicate GTF attribute parser in `AnnotationGeneticCodes._read_gtf()`
  with a lazy `gtfparse.read_gtf()` call (#520).
- Remove the deprecated 2.11.0 shims: hidden `--orphan-genome-fastas` CLI flag and
  `download_genome_fasta=` / `genome_fasta_path=` keywords on `EnsemblRelease`
  (`EnsemblRelease.from_dict()` continues to deserialize saved 2.11.0 state) (#518).
- Remove the untested `--shared-prefix` CLI flag (#523).

## 2.38.0

Harmonize cache resolution, offline mode, and cache inspection with `datacache>=1.34.0` (#545):

- Honor `OPENVAX_DATA_CACHE` as a shared fallback behind `PYENSEMBL_CACHE_DIR`
  (resolving to `$OPENVAX_DATA_CACHE/pyensembl`) while keeping existing
  platform cache directories unchanged.
- Add `pyensembl dirs [--json]` to report the resolved cache root, why it was
  chosen (`origin`/`detail`), offline status, and per-subdirectory disk usage
  without creating directories or touching the network.
- Add `--offline` CLI flag (and respect `OPENVAX_OFFLINE` / `DATACACHE_OFFLINE`)
  to fail fast on remote download attempts while serving cached data, and honor
  `OPENVAX_NO_PROGRESS` / `DATACACHE_NO_PROGRESS` via `datacache.should_show_progress`.

## 2.37.0

Add `--json` output support to `pyensembl list` (#512, #526):

- `pyensembl list --json` prints installed Ensembl, pinned, and custom genomes
  as a deterministically sorted JSON array (`[]` when no genomes are installed),
  with keys `species`, `assembly`, `release`, `annotation`, `reference_dna`,
  and `cache_directory`.

## 2.36.1

Test-only change. The tests that rewrite a source file with the same size
now repeat the write until its ctime changes, so they also pass on
filesystems with coarse timestamps (Linux before 6.13, without multigrain
timestamps), where two writes in the same clock tick share a ctime.

## 2.36.0

Support `T2T-CHM13v2.0` (`GCA_009914755.4` / `hs1`, Ensembl rapid-release `2022_07`)
and checksum-pinned rapid-release assemblies natively in PyEnsembl (#541):

- Add `PinnedGenome`, `PinnedAssembly`, `ReferenceAlias`, `ContigAlias`,
  `RCRS_ACCESSION`, `pinned_assemblies()`, `pinned_reference_aliases()`,
  `resolve_pinned_assembly()`, `find_pinned_reference_name()`,
  `is_rcrs_reference()`, `contig_aliases()`, `normalize_pinned_contig()`,
  `pinned_contig_spellings()`, `pinned_contig_lengths()`, and
  `mitochondrion_note()` as lazy top-level exports.
- Pin Ensembl rapid-release `2022_07` GTF/cDNA/protein assets by SHA-256 and
  byte size, bundle the Ensembl GRCh38 rCRS (`NC_012920.1`) mitochondrion
  annotation alongside CHM13's unannotated native `MT` (`CP068254.1`), and
  explicitly reject coordinate-incompatible draft/older versions such as
  `T2T-CHM13v1.0`.
- Integrate pinned assemblies into `normalize_reference_name()`,
  `find_species_by_reference()`, `genome_for_reference_name()`,
  `available_releases()`, and the `pyensembl` CLI (`install`, `list`,
  `inspect`, `verify`, `available`, `delete-index-files`, `delete-all-files`).

## 2.35.0

Accept optional `species` and `assembly_accession` keyword arguments directly on
`pyensembl.Genome` (#540), preserving both across `to_dict()` / `from_dict()`
and passing `species` into reference genetic-code resolution so custom and
pinned genomes no longer require downstream subclasses. Also update
`tests/test_cli_database_recovery.py` for `datacache>=1.32.0` atomic SQLite
replacement (#542).

## 2.34.7

Maintenance only; no behaviour change for supported use. Removes the unused
`EnsemblRelease.normalize_init_values` classmethod, which had no callers
in PyEnsembl or the packages that depend on it (#522), and stops
pinning pickle protocol 2 (a Python 2 leftover) when writing cache files;
existing cache files still load. Also deletes the finished implementation
plans under `tasks/` and the one-off `scripts/benchmark_gtf_indexing.py`
(#513).

## 2.34.6

`pyensembl list` no longer reports the HGNC alias snapshot cached by
`GeneNameAliases.download_hgnc()` as a custom genome (#508). The scan for
custom genomes now skips every directory PyEnsembl itself keeps under the
cache root for other data: `dna_cache`, `aliases` and `dated_releases`.
Those three names are therefore reserved: a custom genome installed with one
of them as its `--reference-name` is not listed.

## 2.34.5

Define `Locus.__bool__` returning `True` so truthiness checks (`bool(transcript)`
or `if transcript:`) evaluate in constant time instead of falling back to
`Transcript.__len__()` and querying the `exon` SQLite table on cold or unindexed
genomes (#534). `len(locus)` and `len(transcript)` are unchanged.

## 2.34.4

Exit with argparse status 2 when a selection resolves to no genomes (#505),
before installation, inspection, verification or deletion can run. Automation
can now distinguish an empty selection from successful work.

## 2.34.3

Make `develop.sh` directly executable and install through the Python selected
by `PYTHON` (default `python`), with additional pip arguments forwarded.

## 2.34.2

Remove the obsolete Polars-to-pandas conversion in database creation: the GTF
loader already requests pandas output. Remove the excluded getting-started
source stub while retaining its generated redirect to the home page (#522).

## 2.34.1

2.34.0 was not published. Its release stopped on macOS, where three CLI tests
failed. They compared a cache's files before and after running the CLI,
including each file's ctime. macOS can tag a file that the CLI opens with
`com.apple.provenance`, which changes its ctime and nothing else. Those
comparisons now leave out ctime and still compare content, mode, inode, size
and mtime. This release contains 2.34.0's changes:

`Transcript.stop_codon_completed_by_polyadenylation` identifies mitochondrial
reading frames that end in `T` or `TA` and get the rest of a `TAA` stop codon
from the poly(A) tail (#527). In human these are MT-ND1, MT-ND2, MT-CO3,
MT-ND3, MT-ND4 and MT-CYB. Ensembl annotates no stop codon for them, so
`coding_sequence` and `three_prime_utr_sequence` were `None`. For these
transcripts `coding_sequence` now runs from the start codon to the end of the
transcript, ending in the `T` or `TA`, and `three_prime_utr_sequence` is
empty. `complete` is still `False`, since there's no annotated stop codon.

The property requires a mitochondrial contig and a genetic code in which `TAA`
is a stop: not NCBI tables 14 or 33, where it encodes tyrosine. Other
transcripts without a stop codon are unchanged.

## 2.33.2

Lookups by a feature type or attribute that an annotation lacks no longer
raise SQLite errors. The index has a table only for the features a GTF
contains and a column only for the attributes it uses, so a GTF without
`start_codon`, `stop_codon` or `CDS` rows made `Transcript.complete` and
`contains_start_codon` fail with `no such table` (#499), and one without
`transcript_name` made `transcripts_by_name` fail with `no such column` (#502).
Such a lookup now matches nothing: `complete`, `contains_start_codon` and
`start_codon_complete` are `False`, and `transcripts_by_name` raises the same
`ValueError` as for any name not in the annotation. Accessors that require a
feature, such as `start_codon_positions` or `coding_sequence_position_ranges`,
raise `ValueError` instead of `sqlite3.OperationalError`. Existing indexes are
used as they are.

## 2.33.1

`pyensembl available` with `--species`, `--assembly` or another selector
printed a `TypeError` traceback instead of its table whenever the selection
included a numbered release, as in `pyensembl available --species human`
(#507). `pyensembl verify --release 75` failed the same way. Command-line
tables now print numbered releases like any other value. `--json` output
and caches are unchanged.

## 2.33.0

Tab completion for the `pyensembl` command (#514), and a fast import (#510).
`import pyensembl` no longer reads the genome cache or imports datacache or
SQLite: public names load from their submodules on first use, and
`ensembl_grch36`/`37`/`38` are chosen from the cache the first time each is
used rather than at import. `from pyensembl import ...`, `pyensembl.X` and
`pyensembl.<submodule>` work as before. The command line imports genome code
only when an action runs, so a Tab press takes about 40 ms instead of 125 ms.
`--release` completes the releases in the cache, from directory names only,
and `--species` the registered species names; enable completion with
`activate-global-python-argcomplete`. Adds the `argcomplete` dependency and
requires datacache 1.30, whose lazy import keeps `--release` completion under
100 ms. Caches, output and exit codes are unchanged.

## 2.32.6

Install only what the library imports: `numpy` and `tinytimer` move from the
runtime dependencies to the `dev` extra, because only the tests use them
(#511). Ruff's target version is set explicitly to Python 3.11, matching
`requires-python`. Code, caches and output are unchanged.

## 2.32.5

Documentation only. The README follows the shared OpenVax layout (Install,
Quick start, Command line, Documentation, Development, License) and its
quick-start output is now checked with the documentation examples. The
documentation site lists the command-line reference before the API reference
and includes these release notes. The cache guide puts installation, status
and disk-space tasks before file-naming and storage details. Links to sections
of earlier READMEs still resolve.

## 2.32.4

Split the `pyensembl` command's `run()` into public, documented per-action
functions in `pyensembl.shell` (`validate_arguments`, `run_prune`,
`run_available`, `require_ensembl_releases`, `run_verify`, `run_install`),
and let `run(argv)` take an explicit argument list like the other OpenVax
command-line tools. Flags, messages and exit codes are unchanged: only
argument mistakes become one-line errors, while listing, checksum and data
failures keep their tracebacks. Existing caches are unaffected.

## 2.32.3

Remove the obsolete `typechecks` runtime dependency (#456). Keep built-in
string/integer validation, including boolean/integer subclasses, TypeError for
invalid types and ValueError for empty column names. Validate chromosome types
before memoization so a cached integer cannot admit a float or NumPy integer
(#497). Add initial type annotations, a `py.typed` marker and focused mypy checks
to lint/CI. Existing on-disk caches and indexes remain usable without changes.

## 2.32.2

Require datacache 1.29.3 so explicit `install --overwrite` can recover a corrupt
SQLite annotation index (#495). Recovery preserves the database inode, hard
links, ownership and permissions; a failed rebuild leaves the old database
intact. Normal installation and queries retain existing cache behavior. No
reinstall, migration or automatic repair is required.

## 2.32.1

Finish #387's CLI error handling and fix #494. Missing annotation or reference
DNA files now produce a concise runtime error (exit 1), while invalid arguments
remain argparse errors (exit 2). Explicitly empty GTF/FASTA paths, mirrors and
server URLs are rejected before dataset selection. Malformed data, checksum
failures and unexpected internal errors retain their tracebacks. Existing
cached data, source paths and indexing behavior are unchanged.

## 2.32.0

- Finish the unified numbered/dated release catalogue with scoped, reproducible
  full-GTF comparison evidence, explicit `latest` selection, and filtered
  `available` output. Serialization pins the concrete selection; existing
  defaults and cache paths are unchanged.
- Verify new canonical dated GTF/cDNA/peptide downloads against upstream MD5s.
  Add explicit read-only `verify_sources()` / `pyensembl verify`, preserve
  checksum pins through serialization, and warn for known subset annotations.
  Existing caches need no new metadata, migration, reinstall, or reindex.
- Let reference-name lookup and installed listings reuse known explicit-accession
  dated cache layouts, while keeping installed numbered releases preferred.

## 2.31.2

Include required test helpers and fixtures in source distributions (#489).
Exclude developer-local data and generated cache files. CI and deployment
now extract the source archive and run offline tests before publication.
Wheel contents and installed genome caches are unchanged.

## 2.31.1

Use the species' main (nuclear) genetic code for arbitrary scaffold names and
reference lookups without a contig (#490). This corrects the unnecessarily
unresolved result in 2.31.0. Preserve nonstandard nuclear codes, recognized
mitochondrial/plastid assignments, and explicit source/reference overrides.
Unknown species or explicitly unset tables remain unresolved. Existing caches
and serialized metadata stay usable in place without migration or reindexing.

## 2.31.0

Expose offline reference and transcript genetic-code metadata (#481).
`Genome.genetic_code()` returns a compartment-specific NCBI table assignment
with provenance or an explicit unknown reason. `Transcript.translation_table`
uses annotation declarations before reference/taxonomy defaults. Retain taxon
and species-ancestor IDs, including metadata returned by the new Ensembl API.
One `reference_metadata` argument supports custom contigs and assignments.

Pin metadata through JSON, pickle and mirrors. Existing source paths, cached
files and indexes remain unchanged: old indexes can read source declarations
from the installed GTF into memory without downloads, migration or reindexing.

## 2.30.1

Support tomato SL4.0 in Ensembl Genomes 63 (#453). Use its renamed source
directory and published cDNA/peptide files without requesting a nonexistent
ncRNA FASTA. Missing required files still fail installation. Existing SL3.0
numbered and dated selections keep their URLs, cache paths, and indexes.

## 2.30.0

Remove the unused `EnsemblAnnotation` class, module, and package export. Use
`EnsemblRelease(date, assembly_accession=accession, **options)` for the same
explicit dated selection. The removed class's imports and serialized objects
are no longer supported. Existing cache files, directory layouts, and indexes
remain reusable in place; no reinstall or migration is needed.

Exercise numbered, dated, inferred and explicit assembly choices by installing
tiny GTF/FASTA datasets, querying the resulting indexes, and reopening the
caches offline. Cover human, dog breeds, providers, coverage, optional DNA,
custom labels/directories and serialization.

Fix reopening previously installed private DNA attachments rewriting the
current attachment manifest (#485). Reuse existing indexed/materialized
sources without writes, and track new download-only local attachments
individually so switching between them also preserves the manifest.

## 2.28.3

Share new reference DNA downloads and indexes across dated Ensembl releases
when accession, provider, masking, upstream MD5 and compressed size agree
(#454). Verify downloaded bytes against the manifest before publication.
Missing metadata keeps URLs separate. Existing private dated DNA stays usable
in place, without migration, reindexing or metadata rewrites; numbered-release
shared caches retain their paths. Both EnsemblRelease and EnsemblAnnotation
benefit. Clarify that ordinary dated releases need only EnsemblRelease;
EnsemblAnnotation is for explicit assembly, provider and coverage selection.

## 2.28.2

Fix local transcript/protein FASTA index collisions (#467). Newly created
indexes identify the original source path and file contents; new cached copies
also identify their original paths. Changed local inputs select fresh indexes,
including in loaded readers, without deleting older generations. Unchanged
gzip copies with decompression enabled are reused without copying again. Existing
basename-only sources and indexes stay usable in place, with no reinstall or
automatic migration; they retain their historical source assumptions.

## 2.28.0

Add `EnsemblRelease(...).with_mirror(URL)` to reopen the same source-specific
Genome installed by `pyensembl install --custom-mirror URL` (#470). The CLI
uses this shared constructor. Mirror downloads and indexes retain their own
identity; the default EnsemblRelease constructor continues to select canonical
sources. See the cache guide for installation, Python/Varcode use and migration.

## 2.27.8

Restore in-place reuse of existing basename-only remote caches and their
SQLite/FASTA indexes after the 2.27.5 compatibility regression. Existing
installations need no reinstall, migration, renaming, or reindexing. New
downloads retain URL-specific identity; legacy caches retain their historical
source assumptions. Explicit refreshes leave legacy files intact.

## 2.27.2

Transcript.protein_id, Transcript.protein and Transcript.protein_sequence now
return None when a noncoding-only or custom annotation has no CDS protein_id
column. This fixes the missing-table error reported in #459 without changing
canonical protein identities in ordinary annotations.
