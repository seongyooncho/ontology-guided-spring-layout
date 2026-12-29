#!/usr/bin/env python3
"""Single entry point for an offline replication of the yeast benchmark."""
from argparse import ArgumentParser
import csv
import gzip
import hashlib
import os
from pathlib import Path
import shutil
import subprocess
import sys

from scripts.render import ARCHIVE, MAIN, render
from scripts.selection import TABLES, apply_selection, check_selection

ROOT = Path(__file__).resolve().parent
DATA = ROOT / "data"
RESULTS = ROOT / "results"
BUILD = ROOT / "build"
SITE = ROOT / "docs" / "index.html"


def call(folder, *args):
    print("+", *args, flush=True)
    subprocess.run(args, cwd=folder, check=True)


def require_same(a, b):
    if a.read_bytes() != b.read_bytes():
        raise SystemExit(f"Different contents: {a} and {b}")


def stage(folder, *, cached):
    """Work on copies. A full run never consumes archived scores or coordinates."""
    folder.mkdir(parents=True, exist_ok=True)
    paths = [
        "src/layout",
        "src/data",
        "src/evaluation",
        "src/models",
        "tests",
        "data/snapshots",
        "data/evidence",
    ]
    seen = set()
    for path in paths:
        for f in (ROOT / path).iterdir():
            if not f.is_file() or f.suffix not in {
                ".py",
                ".cjs",
                ".cpp",
                ".sh",
                ".csv",
                ".json",
            }:
                continue
            if f.name in seen:
                raise ValueError("Duplicate staged file " + f.name)
            seen.add(f.name)
            shutil.copyfile(f, folder / f.name)
    if cached:
        for compressed in (RESULTS / "reference").glob("*.gz"):
            with gzip.open(compressed, "rb") as inp, (folder / compressed.stem).open(
                "wb"
            ) as out:
                shutil.copyfileobj(inp, out)
    call(folder, sys.executable, "split.py")
    require_same(folder / "fold_assignment.csv", DATA / "splits/fold_assignment.csv")


def fit(folder):
    for year in ("2006", "2021", "2026"):
        call(folder, "sh", "compute.sh", year)
    for script in ("cross.sh", "ablate.sh", "scene.sh", "folds.sh"):
        call(folder, "sh", script)
    require_same(folder / "fold_assignment.csv", DATA / "splits/fold_assignment.csv")


def score(folder, *, cached):
    flags = ["--cached"] if cached else []
    for script in ("bench.py", "folds.py", "cross.py"):
        call(folder, sys.executable, script, *flags)
    call(folder, sys.executable, "audit.py")
    if cached:
        for directory in ("metrics", "rankings"):
            for ref in (RESULTS / directory).glob("*.csv"):
                require_same(folder / ref.name, ref)


def compare_fit(folder):
    """Report exact matches without treating platform round-off as a failed fit."""
    different = []
    count = 0
    for compressed in sorted((RESULTS / "reference").glob("*.gz")):
        count += 1
        if (
            gzip.decompress(compressed.read_bytes())
            != (folder / compressed.stem).read_bytes()
        ):
            different.append(compressed.stem)
    for directory in ("metrics", "rankings"):
        for ref in sorted((RESULTS / directory).glob("*.csv")):
            count += 1
            if ref.read_bytes() != (folder / ref.name).read_bytes():
                different.append(ref.name)
    print(f"Exact matches against reference files: {count - len(different)}/{count}")
    if different:
        print(
            "Inspect differences in build/full before comparing results:",
            ", ".join(different),
        )


def paper_benchmark(cached=True, resume=False):
    """Audit saved predictions or train all models with publication-level splits."""
    directory = ROOT / "experiments/by_paper"
    if not cached:
        flags = ["--resume"] if resume else []
        call(ROOT, sys.executable, directory / "fit.py", *flags)
        call(ROOT, sys.executable, directory / "baselines.py")
        call(ROOT, sys.executable, directory / "score_papers.py")
    output = (RESULTS if cached else BUILD) / "by_paper"
    for script in ["report.py", "matched.py"]:
        call(
            ROOT, sys.executable, directory / script, *(["--cached"] if cached else [])
        )
    call(ROOT, sys.executable, directory / "audit.py", output)
    return output


def partner_benchmark(cached=True, reuse_first=False):
    """Evaluate the same hidden partners under three whole-paper assignments."""
    directory = ROOT / "experiments/balanced"
    if not cached:
        if reuse_first:
            for seed in (1402026, 1402027, 1402028):
                flags = ["--already-fitted"] if seed == 1402026 else []
                call(
                    ROOT,
                    sys.executable,
                    directory / "train.py",
                    "--seed",
                    str(seed),
                    *flags,
                )
            call(ROOT, sys.executable, directory / "train.py", "--combine-only")
        else:
            call(ROOT, sys.executable, directory / "train.py")
    output = (RESULTS if cached else BUILD) / "balanced"
    call(
        ROOT,
        sys.executable,
        directory / "evaluate.py",
        *(["--cached"] if cached else []),
    )
    call(ROOT, sys.executable, directory / "audit.py", output)
    call(
        ROOT,
        sys.executable,
        directory / "influence.py",
        *(["--cached"] if cached else []),
    )
    return output


def refit_strengths(resume=False):
    experiment = ROOT / "experiments/go_weight"
    for name in (
        "run",
        "score",
        "inner",
        "select_weights",
        "temporal",
        "history",
        "package",
    ):
        flags = (
            ["--resume"]
            if resume and name in ("run", "inner", "temporal", "history")
            else []
        )
        call(ROOT, sys.executable, experiment / (name + ".py"), *flags)


def rescore(folder, weights):
    apply_selection(folder, weights)
    for script in ("bench.py", "folds.py"):
        call(folder, sys.executable, script, "--cached")
    call(folder, sys.executable, "audit.py")
    check_selection(folder, weights)


def test(folder):
    call(folder, sys.executable, "-m", "unittest", "discover", "-v")
    demo = ROOT / "examples/proteasome"
    comparison = subprocess.check_output(["node", demo / "compare.cjs"], cwd=folder)
    if comparison != (demo / "comparison.csv").read_bytes():
        # Math functions can differ slightly between JavaScript runtimes.
        reference = list(csv.reader((demo / "comparison.csv").read_text().splitlines()))
        actual = list(csv.reader(comparison.decode().splitlines()))
        assert reference[0] == actual[0]
        for a, b in zip(reference[1:], actual[1:], strict=True):
            assert a[:-1] == b[:-1] and abs(float(a[-1]) - float(b[-1])) < 1e-8
    print(
        "Verified the four-protein example against 960 recorded distances.", flush=True
    )
    call(folder, "node", ROOT / "tests/species.cjs", folder / MAIN)
    call(folder, "node", ROOT / "tests/orbit.cjs", folder / MAIN)
    for script in ("check.cjs", "archive-check.cjs"):
        call(folder, "node", script)


def sources(folder, root):
    """Verify external archives before extracting to an isolated directory."""
    folder.mkdir(parents=True, exist_ok=True)
    with (DATA / "versions.csv").open(newline="") as source:
        for row in csv.DictReader(source):
            file = root / row["release"] / row["file"]
            with file.open("rb") as stream:
                if hashlib.file_digest(stream, "sha256").hexdigest() != row["sha256"]:
                    raise SystemExit(f"Archive digest mismatch: {file}")
    raw = ROOT / "src/data"
    # The legacy extractor expects the three December inputs together.
    for name, release in [
        ("gene_ontology.obo", "2006-12-01"),
        ("sgd.gaf.gz", "2006-12-01"),
        ("BIOGRID-ORGANISM-2.0.23.tab.zip", "2.0.23"),
    ]:
        shutil.copyfile(root / release / name, folder / name)
    call(folder, sys.executable, raw / "prepare2006.py", folder)
    for date, grid in [("2021-12-15", "4.4.204"), ("2026-01-23", "5.0.264")]:
        call(
            folder,
            sys.executable,
            raw / "snapshot.py",
            date[:4],
            root / date / "go-basic.obo",
            root / date / "sgd.gaf.gz",
            root / grid,
        )
    for directory in ("snapshots", "evidence"):
        for f in (DATA / directory).iterdir():
            if f.suffix in {".json", ".csv"}:
                require_same(f, folder / f.name)
    print("All three extracted panels match the checked-in snapshots.")


def main():
    if sys.version_info < (3, 11) or not __debug__:
        raise SystemExit("Use Python 3.11+ with assertions enabled.")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument(
        "action",
        choices=[
            "check",
            "build",
            "full",
            "site",
            "evaluate",
            "sources",
            "test",
            "weights",
            "papers",
            "partners",
        ],
        nargs="?",
        default="check",
    )
    parser.add_argument(
        "inputs",
        nargs="*",
        help="For evaluate: split predictions.csv [column]. For sources: input directory.",
    )
    args = parser.parse_args()
    action = args.action
    if action == "sources":
        if len(args.inputs) != 1:
            parser.error("sources requires the upstream input directory")
        sources(BUILD / "sources", Path(args.inputs[0]).resolve())
        return
    if action == "evaluate":
        if len(args.inputs) not in (2, 3):
            parser.error("evaluate requires a split and a score CSV")
        split, source, *column = args.inputs
        folder = BUILD / "evaluate"
        stage(folder, cached=True)
        for year in ("2006", "2021"):
            shutil.copyfile(
                RESULTS / f"rankings/ranks{year}.csv", folder / f"ranks{year}.csv"
            )
        call(
            folder,
            sys.executable,
            "evaluate.py",
            split,
            Path(source).resolve(),
            *column,
        )
        return
    if args.inputs:
        parser.error("unexpected extra arguments")
    if action == "partners":
        print("Partner ranking:", partner_benchmark(cached=False))
        return
    if action == "papers":
        print("Paper holdout results:", paper_benchmark(cached=False, resume=True))
        return
    if action == "weights":
        refit_strengths(resume=True)
        print("Rebuilt weight experiment under build/go_weight.")
        return
    if action == "test":
        os.environ["PYTHONPATH"] = os.pathsep.join(
            str(ROOT / "src" / k) for k in ("evaluation", "models")
        )
        call(ROOT, sys.executable, "-m", "unittest", "discover", "-s", "tests", "-v")
        return
    cached = action != "full"
    folder = BUILD / ("cached" if cached else "full")
    stage(folder, cached=cached)
    if not cached:
        fit(folder)
    score(folder, cached=cached)
    if not cached:
        compare_fit(folder)
        refit_strengths()
    weights = (RESULTS if cached else BUILD) / "go_weight"
    rescore(folder, weights)
    if cached:
        for name in TABLES:
            require_same(
                folder / (name + ".csv"), RESULTS / "selected" / (name + ".csv")
            )
    papers = paper_benchmark(cached=cached)
    balanced = partner_benchmark(cached=cached, reuse_first=True)
    render(folder, weights, papers, balanced)
    if action in ("check", "full", "site"):
        test(folder)
    if action == "site":
        shutil.copyfile(folder / MAIN, SITE)
    if action == "check":
        require_same(folder / MAIN, SITE)
        print("Reference tables and docs/index.html match the rebuild.")
    print("Website:", folder / MAIN)
    print("Research archive:", folder / ARCHIVE)


if __name__ == "__main__":
    main()
