"""Run every OSET benchmark in order (cardiologists first, 12SL second, robustness, peak detection, timing last),
then refresh the leaderboards.

    python -m benchmarks.run_all [--only name,name] [--workers N] [--limit N] [--no-cache] [--out DIR]
                                 [--allow-dirty]
    python -m benchmarks.run_all --report-only [--only name,name] [--out DIR]
    python -m benchmarks.run_all --from-archive RUN_DIR [--only name,name] [--out DIR] [--no-pages]
    python -m benchmarks.run_all --archive-run RUN_DIR ...      (resume an interrupted run into its folder)
    python -m benchmarks.run_all --archive-run RUN_DIR --add NAME --only name,name [--bench-args "--methods a,b"]
                                                                (an addition to a completed run)

The benchmarks are those of common/report.ORDER, application by application (common/report.APPLICATIONS), the
timing benchmark last; a name is the module below benchmarks, e.g. ecg_fiducial_points.qtdb.

This one command regenerates every table, figure and leaderboard. With --report-only no benchmark runs: the report
text, the Methods sections and the leaderboards are rebuilt from the stored results (benchmarks.common.report_only;
every number from the run, the figures of the run kept). A benchmark whose databases are not found under
the data root is skipped with a message. A dirty tree is refused unless --allow-dirty (then marked in every report).
The timing benchmark runs last, alone, in one process.

Every run writes its archive (benchmarks.common.archive: $OSET_BENCH_ARCHIVE/<run_id>/, outside the checkout):
the raw outputs, the data reads of the scoring, the per-beat and per-record tables, the WFDB annotations and the
manifest. --from-archive RUN_DIR regenerates every report, scores.csv, figure and leaderboard of that run from its
archive alone (no cache, no method call, no database read); --archive-run RUN_DIR resumes a run into its folder.

A complete run and --from-archive without --only end with the benchmark pages of the run (benchmarks.common.pages:
OVERVIEW.md, HOW-TO-READ.md and, per application, README.md, LEADERBOARD.md, METHODS.md, APPENDIX-agreement.md and
their figures, every number from the run folder); a page check that fails fails the command; --no-pages skips them.

An addition (--add NAME, with --archive-run and --only) runs only the benchmarks named, with --bench-args appended to
each command line (e.g. --methods of the new methods; the reference row is needed for the paired comparisons, its raw
outputs come from the cache), into the existing run: its tables, scenarios, taped reads, manifest section and results
carry '+NAME' (per_beat/<application>.<benchmark>+NAME.csv.gz, RUN_DIR/results/<application>/<benchmark>+NAME/,
reports under RUN_DIR/additions/NAME/ unless --out), so no table or result of the run, and nothing in the repository,
is replaced; records.csv and scenarios.csv gain rows; the manifest's "additions" records the addition's commit,
times and command lines. --from-archive replays the additions after the run's own benchmarks. Without --add, a
benchmark that a run of another commit completed is refused.

A run archived before the renaming of three applications (benchmarks.RENAMED: ecg_delineation, ecg_measurements and
ecg_qrs_detection, now ecg_fiducial_points, ecg_12lead_measurements and ecg_r_peak_detection) is replayed and
extended under the new names: --from-archive runs the renamed modules and --only and --add accept either name.

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import argparse
import importlib
import os
import shlex
import sys
import tempfile
import time
from pathlib import Path

from benchmarks import current_name
from benchmarks.common import archive, report, runner

#: the benchmark run last, alone, in one process (it takes no --workers, --limit or --no-cache)
TIMING = "ecg_fiducial_points.timing"
#: the benchmarks without a --limit option
NO_LIMIT = ("ecg_r_peak_detection.nstdb", TIMING)


def parse_only(text):
    """The set of benchmark names of --only (comma-separated modules below benchmarks); an old application name of
    benchmarks.RENAMED is read as its new one (ecg_delineation.qtdb -> ecg_fiducial_points.qtdb)."""
    return {current_name(s.strip()) for s in text.split(",") if s.strip()}


def benchmarks():
    """[(module below benchmarks, accepts --limit)] in the order run: every benchmark of report.ORDER, application
    by application, the timing benchmark last."""
    names = [report.module(app, b).split(".", 1)[1] for app in report.APPLICATIONS for b in report.ORDER[app]]
    names = [n for n in names if n != TIMING and n not in FROM_RUN] + ([TIMING] if TIMING in names else [])
    return [(n, n not in NO_LIMIT) for n in names]


#: the benchmarks that read the run folder (report.FROM_RUN), run after the others with --run
FROM_RUN = tuple(report.module(a, b).split(".", 1)[1] for a, bs in report.FROM_RUN.items() for b in bs)


def run_from_run(rd, only=(), out=""):
    """The FROM_RUN benchmarks on the run folder rd (each reads the run's tables; nothing delineated)."""
    for name in FROM_RUN:
        if only and name not in only:
            continue
        print(f"== {name} (from the run {Path(rd).name})", flush=True)
        importlib.import_module(f"benchmarks.{name}").main(["--run", str(rd)] + (["--out", out] if out else []))


BENCHMARKS = tuple(benchmarks())


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.strip().splitlines()[0])
    ap.add_argument("--only", default="", help="comma-separated module names, e.g. ecg_fiducial_points.qtdb")
    ap.add_argument("--workers", type=int, default=runner.DEFAULT_WORKERS)
    ap.add_argument("--limit", type=int, default=0)
    ap.add_argument("--no-cache", action="store_true")
    ap.add_argument("--out", default="", help="results root (default benchmarks/: each benchmark's results/ folder)")
    ap.add_argument("--allow-dirty", action="store_true", help="run on a tree with uncommitted changes (marked)")
    ap.add_argument("--report-only", action="store_true",
                    help="rebuild the reports and leaderboards from the stored results; no benchmark runs")
    ap.add_argument("--from-archive", default="", metavar="RUN_DIR",
                    help="regenerate the reports of an archived run from its archive alone (no method call)")
    ap.add_argument("--archive-run", default="", metavar="RUN_DIR",
                    help="write into this run folder (resume an interrupted run); default: a new run")
    ap.add_argument("--add", default="", metavar="NAME",
                    help="an addition to the --archive-run run: only the --only benchmarks, written beside its own")
    ap.add_argument("--bench-args", default="", help="arguments appended to each benchmark's command line")
    ap.add_argument("--no-pages", action="store_true",
                    help="do not build the benchmark pages (benchmarks.common.pages) at the end")
    args = ap.parse_args(argv)
    only = parse_only(args.only)
    if args.report_only:
        from benchmarks.common import report_only
        return report_only.main(only, args.out or None)
    if args.from_archive:
        return from_archive(args.from_archive, only, args.out, pages=not args.no_pages)
    if args.add:
        if not (args.archive_run and only):
            raise SystemExit("--add needs --archive-run RUN_DIR (a completed run) and --only (the benchmarks to add)")
        if not (Path(args.archive_run).expanduser() / "manifest.json").is_file():
            raise SystemExit(f"--add: {args.archive_run} is not a run folder (no manifest.json)")
        os.environ[archive.ADD_ENV] = args.add
        archive.addition()                          # checks the name
    if args.archive_run:
        os.environ[archive.RUN_ENV] = str(os.path.abspath(os.path.expanduser(args.archive_run)))
    rd = archive.start_run()
    for name, full in BENCHMARKS:
        if only and name not in only:
            continue
        sub = ["--workers", str(args.workers)] if name != TIMING else []
        if full and args.limit:
            sub += ["--limit", str(args.limit)]
        if args.no_cache and name != TIMING:
            sub += ["--no-cache"]
        if args.out:
            sub += ["--out", args.out]
        if args.allow_dirty:
            sub += ["--allow-dirty"]
        sub += shlex.split(args.bench_args)
        t0 = time.perf_counter()
        print(f"== {name} {' '.join(sub)}", flush=True)
        archive.set_argv(sub)
        importlib.import_module(f"benchmarks.{name}").main(sub)
        print(f"== {name}: {time.perf_counter() - t0:.0f} s", flush=True)
    if rd is not None and not args.add and archive.run_dir() is not None and archive.run_dir().parent.name != archive.SEALED:
        run_from_run(rd, only, args.out)
    if not args.add:
        # (an addition leaves the repository's leaderboards alone: its reports are not the stored results)
        report.write_leaderboards(args.out or None)
        if rd is not None and not only and not args.no_pages:
            build_pages(rd, args.out)


def build_pages(rd, out="", rescored=None):
    """The benchmark pages of the run folder rd (benchmarks.common.pages) under out (default benchmarks/); a build
    check that fails fails the command. `rescored`: the benchmarks folder holding the reports of the run scored
    again from its archive (--from-archive); the pages then read the score tables of those reports entirely, and
    the run's post-hoc analyses computed again by the same protocol, in a temporary folder (the archive is only
    read)."""
    from benchmarks.common import pages
    print(f"== pages (from the run {Path(rd).name})", flush=True)
    if rescored is None:
        problems = pages.build(rd, out or None)
    else:
        from benchmarks.ecg_fiducial_points import archive_analyses
        with tempfile.TemporaryDirectory(prefix="oset-bench-analyses-") as tmp:
            with archive.outside_replay():
                archive_analyses.main(["--run", str(rd), "--out", tmp, "--rescored", str(rescored)])
            problems = pages.build(rd, out or None, rescored=rescored, analyses=tmp)
    if problems:
        raise SystemExit("the benchmark pages fail their build checks (above)")


def _strip_out(argv):
    out, skip = [], False
    for a in argv:
        if skip:
            skip = False
            continue
        if a == "--out":
            skip = True
            continue
        if a.startswith("--out="):
            continue
        out.append(a)
    return out


def from_archive(run, only=(), out="", pages=True):
    """Regenerate the reports, scores, figures and leaderboards of the benchmarks the archived run `run` completed,
    from its archive alone (archive.enter_replay), each with the command line it ran with (--out replaced)."""
    rd = archive.enter_replay(run)
    for msg in archive.replay_differences(rd):
        print(f"--from-archive: warning: {msg}", file=sys.stderr, flush=True)
    plan = archive.replay_plan(rd)
    if not plan:
        raise SystemExit(f"--from-archive: {rd} holds no completed benchmark")
    for name, sub, add in plan:
        if only and name not in only:
            continue
        sub = _strip_out(sub) + (["--out", out] if out else [])
        if add:
            os.environ[archive.ADD_ENV] = add
        else:
            os.environ.pop(archive.ADD_ENV, None)
        t0 = time.perf_counter()
        print(f"== {name}{f' +{add}' if add else ''} (from the archive {rd.name}) {' '.join(sub)}", flush=True)
        importlib.import_module(f"benchmarks.{name}").main(sub)
        print(f"== {name}: {time.perf_counter() - t0:.0f} s", flush=True)
    os.environ.pop(archive.ADD_ENV, None)
    if rd.parent.name != archive.SEALED:
        # computed now from the run's tables, by this checkout: not a replay (no tape of their run record)
        with archive.outside_replay():
            run_from_run(rd, only, out)
    for msg in archive.replay_differences(rd):
        if msg.startswith("raw/"):
            print(f"--from-archive: note: {msg}", file=sys.stderr, flush=True)
    report.write_leaderboards(out or None)
    if pages and not only:
        # the reports just written are the run scored again by the current protocol: the pages read their score
        # tables entirely (pagedata.rescored), so a page and its report print the same numbers and marks
        build_pages(rd, out, rescored=out or Path(__file__).resolve().parent)
    return rd


if __name__ == "__main__":
    main()
