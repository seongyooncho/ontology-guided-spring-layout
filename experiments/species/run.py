#!/usr/bin/env python3
"""Rebuild the three publication-split benchmarks from five local release files.

Use BioGRID 5.0.264 and the January 23, 2026 GO release. Requires Python 3.9+,
NumPy, SciPy and a C++17 compiler on macOS or Linux. A full run writes to
build/species and results/species. Run python3 run.py site with Python 3.11+ to update docs/index.html. Use --check-inputs
to verify downloads without rebuilding the report.
"""

import argparse
import hashlib
import importlib.util
import json
import os
from pathlib import Path
import platform
import shlex
import shutil
import subprocess
import sys

if __package__:
    from . import ppi
else:
    import ppi

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
BUILD = ROOT / "build/species"
PANELS = ("ecoli", "yeast", "human")

# Byte-level hashes for the ontology and compressed GAF files used in the fits.
GO_FILES = {
    "obo": ("go-basic.obo", "eee63704b5fe1c4680440341e07e759e92a472f3d30272e4f47497aa97943391"),
    "ecoli": ("ecocyc.gaf.gz", "669f5df0890444a61b1746a42e1e1f99bf79fb4cb89c1f72e4ec2ef039d05a6b"),
    "yeast": ("sgd.gaf.gz", "1e6a1aa0fec1dfe11aba324fd73a7b457165dc032dbb48558cdc8ca3f208ebc9"),
    "human": ("goa_human.gaf.gz", "938917f502ae4448babbcaf85019e4def54aaf6aa823b0a7ea894f4ad3da6ccb"),
}


def parse_args():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--biogrid", type=Path, required=True, help=ppi.ARCHIVE)
    for key, (name, _) in GO_FILES.items():
        flag = "--obo" if key == "obo" else f"--{key}-gaf"
        parser.add_argument(flag, dest=key, type=Path, required=True, help=name)
    parser.add_argument("--jobs", type=int, default=4, help="Parallel fits per stage (default 4)")
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--check-inputs", action="store_true", help="Verify all five SHA-256 digests and stop")
    mode.add_argument("--dry-run", action="store_true", help="Print commands without reading inputs or running fits")
    args = parser.parse_args()
    if args.jobs < 1:
        parser.error("--jobs must be positive")
    for field in ("biogrid", *GO_FILES):
        setattr(args, field, getattr(args, field).expanduser().resolve())
    return args


def verify_inputs(args):
    # Use the same archive checksum as the standalone extractor.
    ppi.verify(args.biogrid)
    print("Verified", args.biogrid, flush=True)
    for key, (name, expected) in GO_FILES.items():
        path = getattr(args, key)
        if hashlib.sha256(path.read_bytes()).hexdigest() != expected:
            raise ValueError(f"Expected {name} with SHA-256 {expected}, received {path}")
        print("Verified", path, flush=True)


def compilers(cxx, dest):
    # The shared library runs inside Python, which can use Rosetta on Apple silicon.
    if sys.platform == "darwin":
        shared = ["-dynamiclib", "-arch", platform.machine()]
    elif sys.platform.startswith("linux"):
        shared = ["-shared", "-fPIC", "-march=native"]
    else:
        raise ValueError("This runner supports macOS and Linux")
    for name, binary, flags in (
        ("sample", "sample", []),
        ("orbit", "fit-orbit", ["-march=native", "-fno-math-errno"]),
        ("neural", "neural64", ["-ffp-contract=off"]),
        ("structural", "structural", ["-march=native"]),
        ("rank", "rank.so", shared),
    ):
        yield [cxx, "-O3", "-std=c++17", *flags, HERE / f"{name}.cpp", "-o", dest / binary]


def run(args):
    cxx = os.environ.get("CXX", "c++")
    jobs = str(args.jobs)
    if not args.dry_run:
        verify_inputs(args)
        if args.check_inputs:
            return
        if sys.byteorder != "little":
            raise ValueError("The binary query and score files require a little-endian host")
        for library in ("numpy", "scipy"):
            if importlib.util.find_spec(library) is None:
                raise ValueError(f"Install {library} for {sys.executable}")
        if not shutil.which(cxx):
            raise ValueError(f"Cannot find {cxx}. Set CXX to a C++17 compiler executable")
        BUILD.mkdir(parents=True, exist_ok=True)

    def call(*cmd, **env):
        prefix = [f"{key}={value}" for key, value in env.items()]
        print("+", *prefix, shlex.join(map(str, cmd)), flush=True)
        if not args.dry_run:
            subprocess.run(cmd, check=True, cwd=ROOT, env={**os.environ, **env})

    for cmd in compilers(cxx, BUILD):
        call(*cmd)
    python = sys.executable
    call(python, HERE / "ppi.py", args.biogrid, "--species", *PANELS)
    for kind in PANELS:
        folder = BUILD / kind
        call(python, HERE / "prepare.py", kind, args.obo, getattr(args, kind))
        # Derive each graph size from its extraction, never from a previous run.
        n = "<n from panel.json>" if args.dry_run else json.loads((folder / "panel.json").read_text())["n"]
        call(BUILD / "sample", folder, str(n))
    for model in ("neural", "struct"):
        call(python, HERE / "predict.py", model, "--jobs", jobs)
    call(python, HERE / "layouts.py", N_JOBS=jobs, PANELS=",".join(PANELS))
    for stage in ("tune", "evaluate"):
        call(python, HERE / "score.py", stage, "--jobs", jobs)


if __name__ == "__main__":
    try:
        run(parse_args())
    except (OSError, ValueError, subprocess.CalledProcessError) as error:
        sys.exit(str(error))
