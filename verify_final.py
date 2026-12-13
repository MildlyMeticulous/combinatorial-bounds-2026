"""Python 3.10+ standard library. Run from any directory. No network required."""

from pathlib import Path
from itertools import combinations
from collections import Counter
import json

from sr_cg_counterexample.rounding import verify_rounding
from spherical_codes.verify import verify_all as verify_spherical_codes

ROOT = Path(__file__).resolve().parent


def check(condition, message):
    if not condition:
        raise ValueError(message)


def covering():
    words = set()
    for line in (
        (ROOT / "d10_3_asymmetric_covering/code_n10_R3_M30.txt")
        .read_text(encoding="utf-8")
        .splitlines()
    ):
        if not line.strip() or line.startswith("#"):
            continue
        decimal, binary = line.split()
        c = int(decimal)
        check(0 <= c < 1024 and binary == f"{c:010b}", line)
        check(c not in words, "duplicate codeword")
        words.add(c)
    check(len(words) == 30, "wrong code size")
    hits = Counter()
    for c in words:
        bits = [1 << i for i in range(10) if c & (1 << i)]
        for k in range(4):
            for erased in combinations(bits, k):
                hits[c - sum(erased)] += 1
    check(set(hits) == set(range(1024)), "incomplete covering")
    print(
        "Covering PASS",
        len(words),
        "codewords,",
        len(hits),
        "covered,",
        sum(v == 1 for v in hits.values()),
        "covered exactly once",
    )


def permutations():
    identity = bytes(range(13))
    generators = [
        bytes(g)
        for g in (
            [1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 0, 11, 12],
            [9, 4, 6, 7, 1, 8, 2, 3, 5, 0, 11, 10, 12],
            [0, 9, 3, 2, 8, 6, 5, 7, 4, 1, 10, 11, 12],
        )
    ]
    for g in generators:
        check(bytes(sorted(g)) == identity, "invalid generator")
    # Finite closure under composition of permutations is a group.
    tables = [bytes.maketrans(identity, g) for g in generators]
    group = [identity]
    seen = {identity}
    for g in group:
        for table in tables:
            h = g.translate(table)
            if h not in seen:
                group.append(h)
                seen.add(h)
    check(len(group) == 95040, "incorrect order")
    internal = min(sum(x != i for i, x in enumerate(g)) for g in group[1:])
    check(internal == 8, "short internal distance")
    witness = json.loads(
        (ROOT / "m13_5_permutation_code/m12_witness_114cosets.json").read_text(
            encoding="utf-8"
        )
    )
    reps = witness.pop("reps")
    check(
        witness == dict(n=13, d=5, Gsize=95040, cosets=114, size=10834560),
        "invalid metadata",
    )
    check(
        len(reps) == 114
        and all(
            isinstance(r, list)
            and all(type(x) is int for x in r)
            and sorted(r) == list(identity)
            for r in reps
        ),
        "invalid representatives",
    )
    # Bit j of masks[i][x] flags g_j(i) == x. For each pair r,s,
    # min d(rG,sG) = min_g d(r^-1 s,g) by Hamming invariance.
    buf = [[bytearray((len(group) + 7) // 8) for _ in identity] for _ in identity]
    for j, g in enumerate(group):
        for i, x in enumerate(g):
            buf[i][x][j // 8] |= 1 << (j % 8)
    masks = [[int.from_bytes(b, "little") for b in row] for row in buf]
    distances = Counter()
    for r, s in combinations(reps, 2):
        # Bit-sliced addition counts all 13 agreements for every g in parallel.
        a = b = c = d = 0
        for i, x in enumerate(s):
            t = masks[i][r.index(x)]
            a, t = a ^ t, a & t
            b, t = b ^ t, b & t
            c, t = c ^ t, c & t
            d ^= t
        check(not (d & (a | b | c)), "at least nine agreements")
        # Determine the maximum agreement count, including pairs below eight.
        candidates = (1 << len(group)) - 1
        best = 0
        for weight, plane in [(8, d), (4, c), (2, b), (1, a)]:
            if candidates & plane:
                candidates &= plane
                best += weight
        distances[13 - best] += 1
    check(distances == {5: 2562, 6: 3694, 7: 185}, "unexpected distance distribution")
    print(
        "Permutation PASS",
        len(group),
        "group elements, internal minimum",
        internal,
        "coset pairs",
        sum(distances.values()),
        "distance counts",
        dict(distances),
        "size",
        len(group) * len(reps),
        "gain over 10454400",
        len(group) * len(reps) - 10454400,
    )


if __name__ == "__main__":
    covering()
    permutations()
    verify_rounding()
    verify_spherical_codes()
