"""Refit a full panel at its selected GO spring multiplier and export one scene."""
import csv
import json
import os
import subprocess
from concurrent.futures import ThreadPoolExecutor

from run import DATA, SOLVER, WORK, prepare, simulate, path_for, compile_solver


def layout(year, pct, workers=4):
    graph = json.loads((DATA / f"snapshots/{year}.json").read_text())
    folder = WORK / str(year)
    prepare(graph, folder, 32)
    with ThreadPoolExecutor(max_workers=workers) as pool:
        list(pool.map(simulate, [(folder, pct, i, True) for i in range(32)]))
    binary = WORK / "scene"
    subprocess.run(
        [
            os.getenv("CXX", "c++"),
            "-O3",
            "-ffp-contract=off",
            "-std=c++17",
            "-DOUTPUT_ALL_NODES=1",
            SOLVER,
            "-o",
            binary,
        ],
        check=True,
    )
    # At zero weight, only protein coordinates are used.
    job = folder / ("go0.job" if pct else "ppi0.job")
    output = subprocess.check_output([binary, str(pct / 100)], input=job.read_bytes())
    coords = list(map(float, output.split()))
    assert coords[:420] == list(
        map(float, path_for(folder, pct, 0).read_text().split())
    )
    (WORK / f"scene{year}.json").write_text(json.dumps([round(x, 9) for x in coords]))
    print(f"Full panel {year}: {pct}% GO", flush=True)


def choose_2026():
    with (WORK / "summary.csv").open() as source:
        rows = [r for r in csv.DictReader(source) if float(r["ppi_pct"]) == 100]
    row = max(
        rows, key=lambda r: (float(r["k100"]), float(r["ap"]), -float(r["go_pct"]))
    )
    return float(row["go_pct"])


if __name__ == "__main__":
    from run import BINARY

    if not BINARY.exists():
        compile_solver()
    layout(2026, choose_2026())
