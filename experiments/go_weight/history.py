"""Apply the selected 10% coefficient to the two existing historical panels."""
import argparse
import csv
import gzip
import json
from concurrent.futures import ThreadPoolExecutor

from run import BINARY, DATA, ROOT, WORK, compile_solver, path_for, prepare, simulate
from score import COLUMNS, REF, rank, write_csv

YEARS = (2006, 2021)
REPEATS = 32


def launch(workers, resume):
    if not BINARY.exists():
        compile_solver()
    for year in YEARS:
        panel = json.loads((DATA / f"snapshots/{year}.json").read_text())
        folder = WORK / str(year)
        prepare(panel, folder, REPEATS)
        with ThreadPoolExecutor(max_workers=workers) as pool:
            list(pool.map(simulate, [(folder, 10, i, resume) for i in range(REPEATS)]))
        print("Finished", year, flush=True)


def evaluate_history(cached=False):
    dest = WORK
    if cached:
        dest = WORK / "replay"
    dest.mkdir(exist_ok=True, parents=True)
    filename = "history_positions.tsv.gz"
    stream = (
        gzip.open(REF / filename, "rt")
        if cached
        else gzip.GzipFile(filename=dest / filename, mode="wb", mtime=0)
    )
    results = []
    with stream:
        for year in YEARS:
            graph = json.loads((DATA / f"snapshots/{year}.json").read_text())
            genes = [p[0] for p in graph["p"]]
            with (ROOT / f"results/rankings/ranks{year}.csv").open() as fp:
                eligible = {
                    (r["a"], r["b"]): bool(r["first_year"]) for r in csv.DictReader(fp)
                }
            labels = {k for k, v in eligible.items() if v}
            assert not set(eligible).intersection(tuple(e[:2]) for e in graph["e"])
            positions = []
            for i in range(REPEATS):
                key = f"{year},{i}"
                if cached:
                    k, line = stream.readline().rstrip().split("\t")
                    assert k == key
                else:
                    line = path_for(WORK / str(year), 10, i).read_text().strip()
                    stream.write((key + "\t" + line + "\n").encode())
                positions.append(line)
            stats = rank(
                genes,
                set(eligible),
                labels,
                [positions[i] for i in sorted(range(REPEATS), key=lambda i: i % 4)],
            )
            row = dict(
                cutoff=year,
                go_pct=10,
                candidates=len(eligible),
                later=len(labels),
                **{k: stats[k] for k in COLUMNS},
            )
            print(row, flush=True)
            results.append(row)
        if cached:
            assert not stream.read()
    write_csv(dest / "history.csv", results)
    if cached:
        assert (dest / "history.csv").read_bytes() == (REF / "history.csv").read_bytes()


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, default=4)
    parser.add_argument("--resume", action="store_true")
    parser.add_argument("--cached", action="store_true")
    args = parser.parse_args()
    if not args.cached:
        launch(args.workers, args.resume)
    evaluate_history(args.cached)
