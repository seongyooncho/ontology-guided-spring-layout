"""Construct the partner-ranking tasks without using any model scores."""
from collections import Counter, defaultdict
from statistics import mean
from graphs import SEEDS, assign, split


def pair(x, y):
    return (x, y) if x < y else (y, x)


def links(omit=()):
    """Derive labels and unreported alternatives from the allowed papers alone."""
    references = defaultdict(set)
    for r in split.ppi:
        if r["pmid"] not in omit:
            references[r["a"], r["b"]].add(r["pmid"])
    targets = {k: next(iter(v)) for k, v in references.items() if len(v) == 1}
    background = split.pairs - references.keys()
    return targets, background


def degrees(graph):
    return Counter(x for a, b, _ in graph["e"] for x in (a, b))


def tasks(graph, test, targets, background):
    """Associate each held-out directed pair with its PMID and control pools."""
    d = degrees(graph)
    out = {}
    allowed = defaultdict(list)
    for a, b in sorted(background):
        allowed[a].append((a, b))
        allowed[b].append((a, b))
    for (a, b), pmid in sorted(targets.items()):
        if pmid not in split.papers[test]:
            continue
        for x, y in [(a, b), (b, a)]:
            alts = allowed[x]
            assert alts and (a, b) not in alts
            matched = [
                p
                for p in alts
                if d[p[0] if p[1] == x else p[1]].bit_length() == d[y].bit_length()
            ]
            out[x, y] = (pmid, matched, alts)
    return out


def common_tasks():
    targets, background = links()
    valid = set()
    pool = {}
    for i, seed in enumerate(SEEDS):
        assign(seed)
        eligible = set()
        for j in split.FOLDS:
            t = tasks(split.construct([j]), j, targets, background)
            pool[seed, j] = t
            eligible.update(k for k, (_, matched, _) in t.items() if matched)
        valid = eligible if i == 0 else valid & eligible
    assert (
        len(targets) == 352
        and len(set(targets.values())) == 83
        and len(background) == 8679
    )
    assert len(valid) == 669 and len({pair(*k) for k in valid}) == 350
    return pool, valid, targets, background


def compare(values, true, controls, top=False):
    v = values[true]
    wins = ties = 0
    for c in controls:
        n = values[c]
        wins += v > n
        ties += v == n
    if top:
        ahead = len(controls) - wins - ties
        return max(0, min(1, (5 - ahead) / (1 + ties)))
    return (wins + ties / 2) / len(controls)


def aggregate(values, questions, eligible=None, metric="matched"):
    """Average directions, then interactions. Return one value per publication."""
    groups = defaultdict(lambda: defaultdict(list))
    for key, (paper, matched, alts) in questions.items():
        if metric == "matched" and (
            not matched or (eligible is not None and key not in eligible)
        ):
            continue
        k = pair(*key)
        controls = matched if metric == "matched" else alts
        groups[paper][k].append(compare(values, k, controls, metric == "top5"))
    return {p: mean(mean(v) for v in items.values()) for p, items in groups.items()}
