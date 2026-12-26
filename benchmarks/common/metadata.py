"""Run metadata of the OSET benchmarks: the OSET commit, the date, the environment (package versions, platform,
CPU), the databases, the protocol, the record lists and the parameters of every method, written as metadata.json
next to each report.

A run refuses a dirty tree (uncommitted changes under python/src or benchmarks, the results folders and the
application leaderboards aside, since every run rewrites them) unless it
is given ``--allow-dirty``; such a run is marked "+dirty" with the sha256 of the diff in its header and metadata.
Every run records the sha256 of the shipped calibrations (config/protocol.json, shipped_calibrations) it used.

``require_clean`` also starts (or joins) the run's archive (``archive.begin``); the run-record functions are taped
(``archive.taped``), so a report regenerated from the archive (``--from-archive``) names the commit, the date and
the environment of the run that made its numbers, not those of the replay.

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import datetime
import hashlib
import json
import os
import platform
import subprocess
import sys

from benchmarks.common import archive
from benchmarks.common.data import NEW, db_info

#: the folders whose uncommitted changes mark a run "+dirty"
CODE_DIRS = ("python/src", "benchmarks")
SHORT_HASH = 7                  # characters of a short commit hash
HASH_BLOCK = 1 << 20            # bytes read at a time when hashing a file
DIFF_HASH_CHARS = 12            # characters of the diff hash of a dirty run


def _git(*args):
    try:
        r = subprocess.run(["git", *args], cwd=NEW, capture_output=True, text=True, check=False)
        return r.stdout.strip() if r.returncode == 0 else None
    except OSError:
        return None


#: the file name of an application leaderboard (benchmarks/<application>/LEADERBOARD.md), rewritten by every run
LEADERBOARD = "LEADERBOARD.md"
#: the chapter of an application (benchmarks/<application>/README.md), whose generated blocks a run rewrites
CHAPTER = "README.md"
#: the folder of an application's key figures (benchmarks/<application>/figures/), copied there by every run
CHAPTER_FIGURES = "figures"


#: the pages of benchmarks.common.pages beside the chapters and leaderboards (written by every complete run)
PAGES_ROOT = ("OVERVIEW.md", "HOW-TO-READ.md")
PAGES_APP = ("METHODS.md", "APPENDIX-agreement.md")
PAGES_FIGURES = "figures-leaderboard"


def _is_result(line):
    """True for a `git status --porcelain` line of a file a run writes: one under a benchmark's results folder
    (benchmarks/<application>/<benchmark>/results/), an application leaderboard (benchmarks/<application>/
    LEADERBOARD.md), an application chapter (README.md, whose generated blocks a run rewrites; its prose holds no
    code), a key figure of the chapter (benchmarks/<application>/figures/), the suite's README.md (benchmarks/
    README.md, whose index of the applications every run rewrites) or a page of benchmarks.common.pages
    (OVERVIEW.md, HOW-TO-READ.md and figures/ of benchmarks/; METHODS.md, APPENDIX-agreement.md and
    figures-leaderboard/ of an application)."""
    path = line[3:].strip().strip('"')
    parts = path.split("/")
    if "benchmarks" not in parts:
        return False
    after = parts[parts.index("benchmarks") + 1:]
    return ("results" in after or after == [CHAPTER] or (len(after) == 1 and after[0] in PAGES_ROOT)
            or (len(after) >= 1 and after[0] == CHAPTER_FIGURES)
            or (len(after) == 2 and after[1] in (LEADERBOARD, CHAPTER, *PAGES_APP))
            or (len(after) >= 2 and after[0].startswith("ecg-") and after[1] in (CHAPTER_FIGURES, PAGES_FIGURES)))


@archive.taped("metadata.oset_commit", per_benchmark=True)
def oset_commit():
    """(short hash, '+dirty' when python/src or benchmarks have uncommitted changes besides results)."""
    h = _git("rev-parse", f"--short={SHORT_HASH}", "HEAD") or "unknown"
    st = _git("status", "--porcelain", "--", *CODE_DIRS) or ""
    dirty = any(ln and not _is_result(ln) for ln in st.splitlines())
    return h, "+dirty" if dirty else ""


@archive.taped("metadata.diff_hash", per_benchmark=True)
def diff_hash():
    """sha256 (first 12 characters) of the uncommitted diff of python/src and benchmarks, the files a run or the
    page build writes aside (the same files ``_is_result`` leaves out of the dirty flag: results, leaderboards, the
    chapters, the generated pages of the root and of each application, and their figure folders), so that
    regenerating the pages does not change the hash."""
    skip = (":(exclude)benchmarks/*/*/results", f":(exclude)benchmarks/*/{LEADERBOARD}",
            f":(exclude)benchmarks/*/{CHAPTER}", f":(exclude)benchmarks/{CHAPTER}",
            f":(exclude)benchmarks/{CHAPTER_FIGURES}",
            *(f":(exclude)benchmarks/{p}" for p in PAGES_ROOT),
            *(f":(exclude)benchmarks/*/{p}" for p in PAGES_APP),
            *(f":(exclude)benchmarks/ecg-*/{d}" for d in (CHAPTER_FIGURES, PAGES_FIGURES)))
    d = _git("diff", "HEAD", "--", *CODE_DIRS, *skip) or ""
    u = _git("ls-files", "--others", "--exclude-standard", "--", *CODE_DIRS, *skip) or ""
    return hashlib.sha256((d + u).encode()).hexdigest()[:DIFF_HASH_CHARS]


def require_clean(allow_dirty):
    """Exit with a message on a dirty tree unless `allow_dirty`; returns the run-record string of the header. Starts
    (or joins) the run's archive (archive.begin; the calling benchmark is found from the call stack). A replay
    (--from-archive) is never refused: its numbers are those of the archived run, whose run record it prints."""
    archive.begin()
    h, dirty = oset_commit()
    if dirty and not allow_dirty and not archive.replaying():
        raise SystemExit("refused: python/src or benchmarks has uncommitted changes; commit them, or run with "
                         "--allow-dirty (the report is then marked +dirty with the diff's hash)")
    return f"{h}{dirty} (diff sha256 {diff_hash()})" if dirty else h


def cpu_model():
    """The CPU model string (macOS sysctl, Linux /proc/cpuinfo), else platform.processor()."""
    try:
        r = subprocess.run(["sysctl", "-n", "machdep.cpu.brand_string"], capture_output=True, text=True, check=False)
        if r.returncode == 0 and r.stdout.strip():
            return r.stdout.strip()
    except OSError:
        pass
    try:
        with open("/proc/cpuinfo") as f:     # Linux: the CPU model is in the kernel's cpuinfo
            for ln in f:
                if ln.lower().startswith("model name"):
                    return ln.split(":", 1)[1].strip()
    except OSError:
        pass
    return platform.processor() or "unknown"


@archive.taped("metadata.file_record")
def file_record(path):
    """{path relative to the repository root, sha256, the last commit touching it} of a file (e.g. a calibration)."""
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for b in iter(lambda: f.read(HASH_BLOCK), b""):
            h.update(b)
    rel = os.path.relpath(path, NEW)
    return {"path": rel, "sha256": h.hexdigest(), "last_commit": _git("log", "-1", "--format=%h %cs", "--", rel)}


@archive.taped("metadata.environment", per_benchmark=True)
def environment():
    """Python, platform, CPU and the versions of oset and the numerical packages."""
    from importlib import metadata as im

    import matplotlib
    import numpy
    import scipy
    try:
        oset_version = im.version("oset")
    except im.PackageNotFoundError:
        oset_version = "source tree (python/src)"
    return {"python": sys.version.split()[0], "platform": platform.platform(), "machine": platform.machine(),
            "cpu": cpu_model(), "cpu_count": os.cpu_count(), "oset": oset_version, "numpy": numpy.__version__,
            "scipy": scipy.__version__, "matplotlib": matplotlib.__version__}


@archive.taped("metadata.today", per_benchmark=True)
def today():
    """The date of the run (ISO, local time)."""
    return datetime.datetime.now(datetime.timezone.utc).astimezone().date().isoformat()


def build(application, benchmark, dbs, methods, split=None, extra=None, argv=None):
    """The metadata dict of one run."""
    from benchmarks.common import config
    h, dirty = oset_commit()
    return {"application": application, "benchmark": benchmark, "date": today(),
            "oset_commit": h + dirty, "diff_sha256": diff_hash() if dirty else None, 
            "protocol": config.protocol(), "method_set": file_record(config.CONFIG / "methods.json"),
            "command": " ".join([f"python -m benchmarks.{application.replace('-', '_')}.{benchmark}",
                                 *(argv if argv is not None else sys.argv[1:])]),
            "data_root": "$OSET_DATA_ROOT" if "OSET_DATA_ROOT" in os.environ else "datasets/test-data",
            "databases": {d: db_info(d) for d in dbs}, "split": split, "methods": methods,
            "shipped_calibrations": shipped_calibrations(), "environment": environment(),
            "run_id": archive.run_dir().name if archive.run_dir() else None,
            "regenerated_from_archive": archive.replaying() or None, **(extra or {})}


def shipped_calibrations():
    """{path: file_record} of the shipped calibrations (config/protocol.json, shipped_calibrations): the sha256 of
    each file as the run read it."""
    from benchmarks.common import config
    return {p: file_record(NEW / p) for p in config.protocol().get("shipped_calibrations", [])}


def write(path, meta):
    """Write `meta` as JSON."""
    with open(path, "w") as f:
        json.dump(meta, f, indent=1, default=str)
        f.write("\n")
