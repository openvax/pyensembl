import gzip
import os
import stat
from pathlib import Path

import datacache
import pytest
from pytest import raises as assert_raises
from pyensembl.download_cache import DownloadCache, MissingLocalFile, MissingRemoteFile


from .data import data_path

download_cache = DownloadCache(
    reference_name="__test_reference",
    annotation_name="__test_annotation",
    copy_local_files_to_cache=False,
)


@pytest.mark.parametrize("kind", ["remote", "direct", "identical", "missing-source"])
def test_validator_checks_the_file_returned_without_fetching(tmp_path, kind):
    cache = DownloadCache(
        "reference", "annotation", cache_directory_path=str(tmp_path / "cache"),
        copy_local_files_to_cache=kind != "direct",
    )
    source = tmp_path / "input"
    source.write_bytes(b"data")
    if kind == "remote":
        location = "https://example.invalid/input"
        expected = cache.cache_path(location)
        Path(expected).parent.mkdir(exist_ok=True)
        Path(expected).write_bytes(b"data")
    else:
        location = str(source)
        expected = cache.download_or_copy_if_necessary(location)
        if kind == "missing-source":
            source.unlink()
    seen = []

    def reject(path):
        seen.append(path)
        return False

    with pytest.raises(datacache.FileValidationError):
        cache.download_or_copy_if_necessary(location, validator=reject)
    assert seen == [expected]


@pytest.mark.parametrize("refresh", [False, True])
def test_rejected_local_copy_is_never_published(tmp_path, refresh):
    cache = DownloadCache(
        "reference", "annotation", cache_directory_path=str(tmp_path / "cache"),
        copy_local_files_to_cache=True,
    )
    source = tmp_path / "input"
    destination = Path(cache.cache_path(str(source)))
    if refresh:
        source.write_bytes(b"original")
        cache.download_or_copy_if_necessary(str(source))
    source.write_bytes(b"replacement")

    def reject(path):
        assert Path(path).read_bytes() == b"replacement"
        raise ValueError("unexpected contents")

    with pytest.raises(datacache.FileValidationError, match="unexpected contents"):
        cache.download_or_copy_if_necessary(str(source), overwrite=refresh, validator=reject)
    if refresh:
        assert destination.read_bytes() == b"original"
    else:
        assert not destination.exists()


def test_download_cache_missing_local_file():
    # clear the cache
    download_cache.delete_cache_directory()
    with assert_raises(MissingLocalFile):
        download_cache.download_or_copy_if_necessary(
            path_or_url="test_file_doesn_not_exist.file"
        )


def test_download_cache_missing_remote_file():
    # clear the cache
    download_cache.delete_cache_directory()
    with assert_raises(MissingRemoteFile):
        download_cache.download_or_copy_if_necessary(
            path_or_url="ftp://NOTAURL.NOTAURL.NOTAURL"
        )


def test_download_cache_custom_location(tmp_path, monkeypatch):
    test_file = "refseq.ucsc.small.gtf"
    tmp_dir = str(tmp_path)

    print("DIR: %s" % tmp_dir)
    assert tmp_dir is not None

    monkeypatch.setenv("PYENSEMBL_CACHE_DIR", tmp_dir)

    # We need another instance of DownloadCache
    # that copies files over to cache folder
    download_cache = DownloadCache(
        reference_name="test_reference",
        annotation_name="test_annotation",
        copy_local_files_to_cache=True,
    )

    # clean up
    download_cache.delete_cache_directory()
    full_path = download_cache.download_or_copy_if_necessary(
        download_if_missing=True, path_or_url=data_path(test_file)
    )
    assert os.path.dirname(full_path) == os.path.join(
        tmp_dir, "pyensembl", "test_reference", "test_annotation"
    )
    assert full_path == download_cache.cached_path(data_path(test_file))
    with open(full_path, "rb") as copied, open(data_path(test_file), "rb") as source:
        assert copied.read() == source.read()


@pytest.mark.parametrize("decompress", [False, True])
def test_downloads_follow_the_umask_and_decompress_on_request(tmp_path, decompress):
    source = tmp_path / "annotation.gtf.gz"
    source.write_bytes(gzip.compress(b"gtf rows\n"))
    cache = DownloadCache(
        "reference", "annotation",
        decompress_on_download=decompress,
        cache_directory_path=str(tmp_path / "cache"),
    )
    previous = os.umask(0o002)
    try:
        path = cache.download_or_copy_if_necessary(source.as_uri(), download_if_missing=True)
    finally:
        os.umask(previous)
    # Shared caches must be readable by the group, not only the downloader.
    assert stat.S_IMODE(os.stat(path).st_mode) == 0o664
    assert path.endswith(".gtf") == decompress
    with open(path, "rb") as handle:
        data = handle.read()
    assert (data if decompress else gzip.decompress(data)) == b"gtf rows\n"


def test_cache_deletion_protects_working_directory_and_home(tmp_path, monkeypatch):
    from unittest.mock import patch

    home = tmp_path / "home"
    work = tmp_path / "work" / "project"
    home.mkdir()
    work.mkdir(parents=True)
    monkeypatch.setenv("HOME", str(home))
    monkeypatch.chdir(work)
    alias = tmp_path / "alias"
    alias.symlink_to(work)
    with patch("pyensembl.download_cache.rmtree") as remove:
        for path in (".", work, work.parent, alias, home, tmp_path, tmp_path.anchor):
            cache = DownloadCache("test", "test", cache_directory_path=path)
            with pytest.raises(ValueError, match="Refusing"):
                cache.delete_cache_directory()
        remove.assert_not_called()


def test_relative_cache_deletion_uses_original_directory(tmp_path, monkeypatch):
    other = tmp_path / "other"
    other.mkdir()
    (tmp_path / "cache").mkdir()
    (other / "cache").mkdir()
    monkeypatch.chdir(tmp_path)
    cache = DownloadCache("test", "test", cache_directory_path="cache")
    monkeypatch.chdir(other)
    cache.delete_cache_directory()
    assert not (tmp_path / "cache").exists()
    assert (other / "cache").is_dir()
