"""Read one saved assessment from a directory or ZIP without extracting members."""

import gzip
import io
import json
import stat
import zlib
from contextlib import contextmanager
from pathlib import Path, PurePosixPath
from zipfile import BadZipFile, ZipFile

from .common import require

REPORT_NAMES = {"manifest.json", "properties.tsv", "biophysics.tsv", "residues.tsv"}


def _logical_name(name):
    return name[:-3] if name.lower().endswith(".gz") else name


def _zip_members(archive):
    """Choose one manifest and resolve all tables relative to its parent."""
    entries = []
    roots = []
    for info in archive.infolist():
        if info.is_dir():
            continue
        path = PurePosixPath(info.filename)
        if _logical_name(path.name) not in REPORT_NAMES:
            continue
        require(
            not path.is_absolute()
            and ".." not in path.parts
            and "\\" not in info.filename
            and info.filename == info.orig_filename
            and not path.parts[0].endswith(":"),
            "Unsafe report path in ZIP",
        )
        entries.append((path, info))
        if _logical_name(path.name) == "manifest.json":
            roots.append(path.parent)
    require(len(roots) == 1, "Expected exactly one manifest.json in the ZIP")
    for path, info in entries:
        if path.parent == roots[0]:
            kind = stat.S_IFMT(info.external_attr >> 16)
            require(kind in (0, stat.S_IFREG), f"Unsafe ZIP member {path.name}")
            require(not info.flag_bits & 1, f"Encrypted ZIP member {path.name}")
            yield path.name, info


def _unique_keys(pairs):
    fields = dict(pairs)
    require(len(fields) == len(pairs), "Duplicate JSON key in manifest.json")
    return fields


class ReportFiles:
    def __init__(self, entries, archive=None):
        self.archive = archive
        self.members = {}
        for name, member in entries:
            key = _logical_name(name)
            if key in REPORT_NAMES:
                require(key not in self.members, f"Ambiguous report file {key}")
                self.members[key] = (name, member)

    @contextmanager
    def open(self, key):
        require(key in self.members, f"Missing or unsafe file {key}")
        name, member = self.members[key]
        if self.archive is None:
            require(member.is_file() and not member.is_symlink(), f"Missing or unsafe file {name}")
            raw = member.open("rb")
        else:
            raw = self.archive.open(member)
        with raw:
            if name != key:
                with gzip.GzipFile(fileobj=raw, mode="rb") as stream:
                    yield stream
            else:
                yield raw

    def manifest(self):
        with self.open("manifest.json") as raw:
            with io.TextIOWrapper(raw, encoding="utf-8-sig") as text:
                data = json.load(text, object_pairs_hook=_unique_keys)
        require(isinstance(data, dict), "Invalid manifest.json")
        return data


@contextmanager
def open_report(source):
    path = Path(source)
    try:
        if path.is_dir():
            yield ReportFiles((p.name, p) for p in path.iterdir())
        else:
            require(path.is_file() and not path.is_symlink(), "Expected a report directory or ZIP")
            with ZipFile(path) as archive:
                yield ReportFiles(_zip_members(archive), archive)
    except (BadZipFile, gzip.BadGzipFile, EOFError, zlib.error, NotImplementedError) as exc:
        raise ValueError(f"Invalid or unsupported compressed report: {exc}") from exc
