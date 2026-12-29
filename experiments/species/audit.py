"""Check nested paper splits and query files against the extracted BioGRID TSVs.

Run after prepare.py and sample.cpp, with or without fitted model outputs.
Requires NumPy. Does not verify the extraction from BioGRID, GO files, model
scores or random generator implementation. No files are written.
"""
import argparse
import csv
import json
import os
import random
from pathlib import Path

for env in ("OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "OMP_NUM_THREADS",
            "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[env] = "1"

import numpy as np


ROOT = Path(__file__).resolve().parents[2] / "build/species"
SEEDS = (1402026, 1402027, 1402028)
PANELS = ("ecoli", "yeast", "human")


def packed(a, b, n):
    """Pack ordered endpoints, after checking that the pair is canonical."""
    assert np.all((a >= 0) & (a < b) & (b < n)), "invalid endpoints"
    return a * n + b


def read_panel(folder):
    panel = json.loads((folder / "panel.json").read_text())
    n = panel["n"]
    assert panel["species"] == folder.name and n * n < 2**31
    with (folder / "nodes.tsv").open() as f:
        nodes = list(csv.DictReader(f, delimiter="\t"))
    assert [int(x["id"]) for x in nodes] == list(range(n))
    assert len({x["biogrid"] for x in nodes}) == n
    a, b, p = np.loadtxt(folder / "ppi.tsv", dtype=np.int32, skiprows=1).T
    keys = packed(a, b, n)
    assert np.all(p > 0)
    assert np.all((keys[1:] > keys[:-1]) |
                  ((keys[1:] == keys[:-1]) & (p[1:] > p[:-1]))), "PPI order or duplicates"
    pairs, first, count = np.unique(keys, return_index=True, return_counts=True)
    tests, sizes = np.unique(p[first[count == 1]], return_counts=True)
    assert (len(pairs), np.sum(count == 1), len(tests), sizes.max()) == (
        panel["ppi"], panel["single"], panel["test_papers"], panel["max_single"])
    assert len(np.unique(p)) == panel["papers"]
    return n, keys, p


def assignments(folder, r, p):
    ids, indices = np.unique(p, return_inverse=True)
    shuffled = ids.tolist()
    random.Random(SEEDS[r]).shuffle(shuffled)
    expected = np.arange(len(ids))[np.argsort(shuffled)] % 5
    pubs, folds = np.loadtxt(folder / f"folds{r}.tsv", dtype=np.int32).T
    assert np.array_equal(ids, pubs) and np.array_equal(folds, expected), "bad paper splits"
    return folds[indices]


def read_train(folder, n, expected):
    with (folder / "train.txt").open() as f:
        size, m = map(int, f.readline().split())
        assert (size, m) == (n, len(expected)), "unexpected training graph size"
        edges = np.loadtxt(f, dtype=np.int32).reshape(-1, 2)
    actual = packed(*edges.T, n)
    assert np.array_equal(actual, expected), "wrong training pairs after removing papers"
    degree = np.bincount(edges.ravel(), minlength=n)
    return np.array([int(d).bit_length() for d in degree], dtype=np.int32)


class Universe:
    """The outer test uses all observations. Inner validation omits outer papers."""

    def __init__(self, n, keys, p, folds):
        self.n = n
        self.keys, self.folds = keys, folds
        observed, first, counts = np.unique(keys, return_index=True, return_counts=True)
        self.a, self.b = divmod(observed, n)
        pos = first[counts == 1]
        self.single = keys[pos]
        self.pubs = p[pos]
        self.groups = folds[pos]
        # A packed lookup fits all human pairs in 48 MB.
        bits = np.zeros((n * n + 7) // 8, dtype=np.uint8)
        np.bitwise_or.at(bits, observed >> 3, (1 << (observed & 7)).astype(np.uint8))
        self.bits = bits

    def train(self, validation):
        return np.unique(self.keys[self.folds != validation])

    def capacity(self, bands, x, y):
        """Count unseen partners in the true partner's training-degree band."""
        totals = np.bincount(bands)
        width = len(totals)
        blocked = np.bincount(self.a * width + bands[self.b], minlength=self.n * width)
        blocked += np.bincount(self.b * width + bands[self.a], minlength=self.n * width)
        blocked = blocked.reshape(self.n, width)
        return totals[bands[y]] - blocked[x, bands[y]] - (bands[x] == bands[y])

    def targets(self, meta, validation, bands):
        pubs, x, y, m = meta.T
        assert np.array_equal(meta[::2, :3], meta[1::2, :3][:, [0, 2, 1]]), "directions"
        code = packed(x[::2], y[::2], self.n)
        assert len(np.unique(code)) == len(code), "duplicate target"
        idx = np.searchsorted(self.single, code)
        assert np.array_equal(self.single[idx], code), "target lacks unique support"
        assert np.array_equal(self.pubs[idx], pubs[::2]) and np.all(self.groups[idx] == validation)
        expected, available = np.unique(self.pubs[self.groups == validation], return_counts=True)
        sampled, actual = np.unique(pubs[::2], return_counts=True)
        assert np.array_equal(sampled, expected), "missing or unexpected test papers"
        assert np.array_equal(actual, np.minimum(6, available)), "wrong per-paper sample size"
        assert np.array_equal(m, np.minimum(32, self.capacity(bands, x, y))), "wrong match count"

    def rivals(self, pairs, anchor, target, bands=None, count=None):
        a, b = pairs[:, :, 0], pairs[:, :, 1]
        keys = packed(a, b, self.n)
        assert np.all((a == anchor) | (b == anchor)), "changed anchor"
        other = a + b - anchor
        if bands is not None:
            valid = np.arange(32) < count
            assert np.all(bands[other] == bands[target]), "wrong degree band"
            assert np.array_equal(other == target, ~valid), "bad padding"
            keys = keys[valid]
            other[~valid] = self.n
        assert not np.any((self.bits[keys >> 3] >> (keys & 7)) & 1), "reported alternative"
        other.sort(axis=1)
        assert np.all((other[:, 1:] != other[:, :-1]) |
                      (other[:, 1:] == self.n)), "duplicate alternative"

    def queries(self, path, validation, bands, test):
        meta = np.fromfile(path.with_suffix(".meta"), dtype=np.uint32).reshape(-1, 4)
        self.targets(meta, validation, bands)
        width = 132 if test else 33
        binary = path.with_suffix(".bin")
        assert binary.stat().st_size == len(meta) * width * 8, "query length"
        if not len(meta):
            return meta, None
        pairs = np.memmap(binary, dtype=np.uint32, mode="r", shape=(len(meta), width, 2))
        for start in range(0, len(meta), 4096):
            sl = slice(start, start + 4096)
            x, y, m = (meta[sl, col:col + 1] for col in (1, 2, 3))
            block = pairs[sl]
            assert np.array_equal(block[:, 0], np.sort(meta[sl, 1:3], axis=1)), "wrong positive"
            if test:
                self.rivals(block[:, 1:100], x, y)
            self.rivals(block[:, -32:], x, y, bands, m)
        if test:
            # Compare exact random alternatives across repeats, storing partner IDs only.
            partners = (pairs[:, 1:100, 0] + pairs[:, 1:100, 1] - meta[:, 1:2]).astype(np.uint16)
            return meta, partners
        return meta, None


def audit(folder):
    n, keys, p = read_panel(folder)
    for r in range(len(SEEDS)):
        folds = assignments(folder, r, p)
        degrees = {}
        outer_rows, random_sets = [], []
        inner_rows = 0
        for outer in (None, *range(5)):
            test = outer is None
            if test:
                universe = Universe(n, keys, p, folds)
            else:
                use = folds != outer
                universe = Universe(n, keys[use], p[use], folds[use])
            for val in range(5):
                if val == outer:
                    continue
                i, j = (val, val) if test else sorted((val, outer))
                d = folder / f"r{r}_{i}{j}"
                path = d / ("eval" if test else f"val{outer}")
                try:
                    if (i, j) not in degrees:
                        degrees[i, j] = read_train(d, n, universe.train(val))
                    meta, rivals = universe.queries(path, val, degrees[i, j], test)
                except Exception as exc:
                    raise RuntimeError(f"{path}: {exc}") from exc
                if test and len(meta):
                    outer_rows.append(meta)
                    random_sets.append(rivals)
                elif not test:
                    inner_rows += len(meta)
            del universe
        assert len(degrees) == 15
        rows = np.concatenate(outer_rows)
        order = np.lexsort((rows[:, 2], rows[:, 1]))
        rows = rows[order]
        random_partners = np.concatenate(random_sets)[order]
        assert np.all(np.any(rows[1:, 1:3] != rows[:-1, 1:3], axis=1)), "reused direction"
        if r == 0:
            reference = rows[:, :3]
            background = random_partners
            common = rows[:, 3] > 0
        else:
            assert np.array_equal(reference, rows[:, :3]), "targets changed across repeats"
            assert np.array_equal(background, random_partners), "random sets changed across repeats"
            common &= rows[:, 3] > 0
        print(f"{folder.name} seed {SEEDS[r]} passed | {len(rows)//2:,} test pairs | "
              f"{np.count_nonzero(rows[:, 3]):,}/{len(rows):,} matched directions | "
              f"{inner_rows:,} inner directions", flush=True)
    pub, x, y = reference[common].T
    pairs = np.minimum(x, y) * n + np.maximum(x, y)
    print(f"{folder.name} matched across all seeds | {common.sum():,} directions | "
          f"{len(np.unique(pairs)):,} pairs | {len(np.unique(pub)):,} papers", flush=True)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with Python assertions enabled")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, default=ROOT)
    parser.add_argument("species", nargs="*", metavar="SPECIES", help="ecoli, yeast or human (default all)")
    args = parser.parse_args()
    for name in args.species or PANELS:
        if name not in PANELS:
            parser.error(f"unknown species {name!r}")
        audit(args.root / name)
