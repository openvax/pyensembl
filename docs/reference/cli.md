# Command-line reference

Run `pyensembl ACTION [options]`. [Installation](../index.md#install),
[assembly selection](../guides/assembly-selection.md), [data inspection](../guides/cache.md)
and [reference DNA](../guides/reference-dna.md) explain the main workflows.
Dated releases of the new platform use `--release YYYY_MM`, e.g.
`--release 2026_04`; other new-platform datasets use the Python constructor
described in the [platform guide](../guides/assembly-selection.md#dated-releases).

## Commands and options

Run `pyensembl ACTION --help` for the options accepted by each action, for
example `pyensembl inspect --help`. Global options such as `--offline` can go
before or after the action. Use `--release` and `--species` with `inspect`
to select datasets. `list` shows all installations.

`prune` covers the entire shared reference DNA cache. Preview its candidates
with `pyensembl prune --dry-run`. Selectors such as `--release` are rejected.

```text
usage: pyensembl ACTION [options]

Manage genome data. Run pyensembl ACTION --help for action-specific options.

options:
  -h, --help          show this help message and exit

  --version           show program's version number and exit

  -v, --verbose       Show detailed progress, including download and database
                      steps

  --json              Print JSON for list, dirs, inspect, available or verify

  --offline           Forbid remote downloads (equivalent to
                      OPENVAX_OFFLINE=1)

actions:
  ACTION
    install           download and index genome data (skips what is already
                      done)

    list              show installed genomes, whether they are indexed, and
                      their DNA

    dirs              show where PyEnsembl's cache lives, why it resolved
                      there, and disk usage

    inspect           inspect selected source files, indexes, and download
                      provenance offline

    verify            verify recorded dated-annotation checksums without
                      repair

    available         show supported species, assemblies, and Ensembl releases

    delete-index-files
                      delete indexes, keeping downloaded files (needs
                      --release)

    delete-all-files  delete all of a genome's local data (needs --release)

    prune             delete shared reference DNA that no installed release
                      uses

examples:
  pyensembl install --release 75 77                     human releases 75 and 77
  pyensembl install --release 110 --species mouse       a mouse release
  pyensembl install --release 2026_04                   a dated release (new Ensembl platform)
  pyensembl install --reference-name GRCh37             newest release for GRCh37
  pyensembl install --release 110 --with-genome-fasta   also install reference DNA
  pyensembl install --reference-name GRCh38 --annotation-name my_genes \
      --gtf URL_OR_PATH --transcript-fasta URL_OR_PATH  a custom genome
  pyensembl list
  pyensembl dirs --json
  pyensembl inspect --release 93 --json
  pyensembl delete-all-files --release 75
  pyensembl prune --dry-run
```

## Tab completion

`pyensembl` completes actions and options when you press Tab, the releases
in your cache after `--release`, and species names after `--species`. Turn it
on once with `activate-global-python-argcomplete`, which enables it for every
installed command that supports argcomplete, or for this command only with
`eval "$(register-python-argcomplete pyensembl)"` in your shell's startup
file. Completion reads only the cache's directory names and the built-in
species list; it never opens data files or uses the network.

## Errors and exit status

Argument mistakes, such as an unknown species/release, conflicting selectors,
or an explicitly empty source path, print a concise argparse error and exit 2.
An empty `--gtf`, FASTA path, `--custom-mirror`, or `--server` never falls back
to downloading the default Ensembl dataset. Omit an unused option instead;
spaces in legitimate file paths are preserved.

Missing annotation files or reference DNA print `pyensembl: error: ...` and
exit 1. Malformed GTF data, corrupt databases, checksum failures, and unexpected
internal errors retain their tracebacks for diagnosis. A concrete deletion
request with nothing installed remains a successful no-op.
