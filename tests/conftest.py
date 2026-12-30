"""Prepare the same local Ensembl releases as the CI install step."""


def pytest_configure(config):
    """Refresh installed indexes once before collection and xdist worker startup."""
    import os

    if hasattr(config, "workerinput") or config.option.collectonly or "PYTEST_CURRENT_TEST" in os.environ:
        return

    from pyensembl import EnsemblRelease

    releases = (("human", 75), ("human", 77), ("human", 93), ("mouse", 93))
    for species, release in releases:
        with EnsemblRelease(release, species=species) as genome:
            # Missing or read-only installations may be intentional. Never download here.
            state = genome.inspect_data()
            if not state["installed"]:
                continue
            database = state["files"]["gtf_index"].path
            if os.access(database, os.W_OK) and os.access(os.path.dirname(database), os.W_OK):
                genome.upgrade_index()
