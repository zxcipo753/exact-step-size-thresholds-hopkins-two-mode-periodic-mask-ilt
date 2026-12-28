#!/usr/bin/env python3
"""R14-A2. Exact finite certificates for the specified synthetic stencil.

Run with Python 3.9+ (standard library). Add --thresholds to print each
positive breakpoint, in increasing order. No files or web access needed.
"""
from argparse import ArgumentParser
from collections import Counter
from fractions import Fraction
from itertools import product

ALPHABET = range(4)
PAIR = ((0, 0), (1, 0), (0, 1), (1, 1))
SWAP = (0, 2, 1, 3)
POPCOUNT = (0, 1, 1, 2)
MULT = 16385
MARGIN = 497
BOUNDARY = 1003


def check(ok, detail):
    if not ok:
        raise AssertionError(detail)


def columns(n, word):
    return tuple((word >> (2 * j)) & 3 for j in range(n))


def encode(cols):
    return sum(c << (2 * j) for j, c in enumerate(cols))


def bits(word):
    return bin(word).count("1")


# Global calculation. Gather the analytic gradient from all affected sites.
def whole(n, word):
    x = [(word >> i) & 1 for i in range(2 * n)]
    a, b, losses = [], [], []
    for i, center in enumerate(x):
        j, r = divmod(i, 2)
        left, right = x[i - 2], x[(i + 2) % (2 * n)]
        p = 4 * center + left + right + 2 * x[i ^ 1]
        q = 2 * (left - right)
        e = p * p + q * q - 64 * int((j + r) % 4 >= 2)
        losses.append(e * e)
        a.append(p * e)
        b.append(2 * q * e)
    scores = []
    for i, center in enumerate(x):
        right = (i + 2) % (2 * n)
        g = (4 * a[i] + 2 * a[i ^ 1] + a[i - 2] - b[i - 2]
             + a[right] + b[right])
        scores.append((2 * center - 1) * g)
    return sum(losses), tuple(scores)


def step(n, x, lam):
    """lambda = 1024/eta, with a strict comparison."""
    e, scores = whole(n, x)
    y = x ^ sum(1 << i for i, u in enumerate(scores) if u > lam)
    return y, e, whole(n, y)[0]


# Independent local calculation. Each argument is a pair of real pixel values
# evaluated at integers. Differentiate by an exact quartic difference formula.
def local_loss(h, left, center, right):
    total = 0
    for r in (0, 1):
        p = left[r] + 4 * center[r] + 2 * center[1 - r] + right[r]
        target = ((h + r) % 4) // 2
        total += (p**2 + 4 * (left[r] - right[r])**2 - 64 * target)**2
    return total


def differences(h, c):
    a, b, mid, d, e = [PAIR[v] for v in c]

    def value(r, offset):
        z = list(mid)
        z[r] += offset
        return (local_loss(h - 1, a, b, z) + local_loss(h, b, z, d)
                + local_loss(h + 1, z, d, e))

    answer = []
    for r in (0, 1):
        total = value(r, -2) - 8 * value(r, -1) + 8 * value(r, 1) - value(r, 2)
        check(total % 48 == 0, ("quartic derivative", h, c, r))
        answer.append((2 * mid[r] - 1) * (total // 48))
    return tuple(answer)


def local_tables():
    losses = {(h, c): local_loss(h, *(PAIR[v] for v in c))
              for h in ALPHABET for c in product(ALPHABET, repeat=3)}
    scores = {(h, c): differences(h, c)
              for h in ALPHABET for c in product(ALPHABET, repeat=5)}
    levels = sorted({u for pair in scores.values() for u in pair if u > 0},
                    reverse=True)
    check((len(levels), levels[0], levels[-1]) == (483, 3655, 1), "score set")
    check(levels[150:153] == [1005, 1003, 995], "endpoint regimes")
    return losses, scores, levels


def check_width(n, losses, scores, levels):
    """Direct full-mask scan of all nonempty, tied-group prefixes."""
    size = 4**n
    data = []
    seen = set()
    for x in range(size):
        energy, u = whole(n, x)
        data.append((energy, u))
        c = columns(n, x)
        w = c[-2:] + c + c[:2]
        total = 0
        for j in range(n):
            key = (j % 4, w[j:j + 5])
            seen.add(key)
            check(scores[key] == u[2*j:2*j + 2], ("score", n, x, j))
            total += losses[j % 4, w[j + 1:j + 4]]
        check(total == energy, ("energy", n, x))
    expected = {k for k in scores if n == 8 or k[1][0] == k[1][4]}
    check(seen == expected, ("five-column coverage", n))

    counts, failures, increases = Counter(), Counter(), Counter()
    # delta / Hamming distance, minimized separately at each entering score.
    least = {}
    for x, (energy, u) in enumerate(data):
        groups = {}
        for i, v in enumerate(u):
            if v > 0:
                groups[v] = groups.get(v, 0) | (1 << i)
        y = x
        for v in sorted(groups, reverse=True):
            y ^= groups[v]
            drop = energy - data[y][0]
            m = bits(x ^ y)
            counts[v] += 1
            if drop <= 0:
                failures[v] += 1
            if drop < 0:
                increases[v] += 1
            if v not in least or drop * least[v][1] < m * least[v][0]:
                least[v] = (drop, m)
    boundary = max(failures)
    margin = min(Fraction(a, b) for v, (a, b) in least.items() if v > boundary)
    stats = (len(counts), sum(counts.values()), boundary, failures[boundary],
             sum(v > boundary for v in counts), margin)
    reference = {4: (221, 1251, 882, 4, 86, 138),
                 8: (483, 650813, 1003, 264, 151, 497)}
    check(stats == reference[n], ("width", n, stats))
    check(increases[boundary] == failures[boundary], "flat first failure")
    check((sum(counts[v] for v in counts if v > boundary), counts[boundary])
          == {4: (369, 8), 8: (160964, 992)}[n], "prefix counts")
    if n == 8:
        check(set(counts) == set(levels), "global/local levels disagree")
    print(f"N={n}: {size} masks, {stats[1]} changed prefixes, "
          f"first failure just above {Fraction(1024, boundary)}, "
          f"sharp drop/bit={margin}")
    return sorted(counts, reverse=True)


# Sparse integer potential. The four key digits are c,d,c',d' in that order.
# Phase 0 key 3300 and phase 3 key 1310 use one extra bit each.
P0 = {
    "0300": 700, "0301": 1000, "0302": 700, "1110": 1079,
    "1310": 1000, "1312": 2000, "2120": 500, "2220": -200,
    "2300": 1000, "2320": 1000, "2322": 1000, "3010": -100,
    "3110": 1150, "3111": 70, "3130": 1000, "3210": -161,
    "3230": -1000, "3310": 1000, "3332": 1000,
}
P3 = {
    "0301": 615, "1030": -1000, "1131": -1000, "1232": -1000,
    "1311": 1000, "1333": -2000, "2320": 2000, "2321": 1100,
    "3230": 500, "3330": 2000, "3331": 700,
}


def potential(h, old6, new2):
    # The two new columns are the updates at positions 2 and 3 of old6.
    _, b, c, d, e, _ = old6
    u, v = new2
    sign = 1
    if h in (1, 2):
        h = (1 - h) % 4
        b, c, d, e = SWAP[e], SWAP[d], SWAP[c], SWAP[b]
        u, v = SWAP[v], SWAP[u]
        sign = -1
    key = f"{c}{d}{u}{v}"
    if h == 0 and key == "3300":
        z = (3800, 3500)[e & 1]
    elif h == 3 and key == "1310":
        z = (2100, 1500)[b & 1]
    else:
        z = (P0 if h == 0 else P3).get(key, 0)
    return sign * z


def edge_scores(scores, h, old):
    return (scores[(h - 1) % 4, old[:5]], scores[h, old[1:6]],
            scores[(h + 1) % 4, old[2:]])


def updated(old, triples, lam):
    return tuple(c ^ int(u > lam) ^ (2 * int(v > lam))
                 for c, (u, v) in zip(old[2:5], triples))


def charge(losses, h, old, new):
    delta = losses[h, new] - losses[h, old[2:5]]
    m = POPCOUNT[old[3] ^ new[1]]
    return delta, m


def check_sparse(losses, scores):
    """Check every edge and every distinct safe local output on that edge."""
    rows = []
    for h in ALPHABET:
        total, tight, min_slack = 0, 0, None
        for old in product(ALPHABET, repeat=7):
            triples = edge_scores(scores, h, old)
            # For integer u, lambda = u-1 includes the group at u.
            # max(BOUNDARY, *local_scores) realizes the unchanged triple in the safe range.
            active = {v for pair in triples for v in pair if v > BOUNDARY}
            lambdas = [max(active, default=BOUNDARY)] + [v - 1 for v in active]
            for lam in lambdas:
                new = updated(old, triples, lam)
                delta, m = charge(losses, h, old, new)
                src = potential(h, old[:6], new[:2])
                dst = potential((h + 1) % 4, old[1:], new[1:])
                slack = dst - src - delta - MARGIN * m
                check(slack >= 0, ("potential", h, old, lam, new, slack))
                tight += int(slack == 0)
                total += 1
                min_slack = slack if min_slack is None else min(min_slack, slack)
        rows.append((total, tight, min_slack))
    check(rows == [(33348, 16896, 0), (33216, 16700, 0),
                   (26696, 16896, 0), (33216, 16700, 0)], "local slacks")
    check(sum(a for a, _, _ in rows) == 126476, "local output count")
    print("Sparse potential (outputs, tight, min slack) by phase:", rows)


def check_full_graph(losses, scores, levels):
    """Second certificate, no sparse table. Regenerate potentials separately.

    Edge number i is phase followed by seven base-four digits, oldest first.
    Only the weights affected by an entering threshold need to be rebuilt.
    Each regime gets fresh potentials and a complete final inequality test.
    """
    changes = {q: [] for q in levels if q > BOUNDARY}
    targets, old_cost, new_code = [], [], []
    for h in ALPHABET:
        for old in product(ALPHABET, repeat=7):
            i = len(targets)
            targets.append(((h + 1) % 4) * 4096 + (i % 4096))
            old_cost.append(losses[h, old[2:5]])
            new_code.append(16 * old[2] + 4 * old[3] + old[4])
            for j, pair in enumerate(edge_scores(scores, h, old)):
                for r, u in enumerate(pair):
                    if u > BOUNDARY:
                        changes[u].append((i, 1 << (4 - 2*j + r)))
    cost = [losses[h, c] for h in ALPHABET for c in product(ALPHABET, repeat=3)]
    check(len(targets) == 65536 and len(changes) == 151, "graph sizes")
    w, m = [0] * 65536, [0] * 65536
    largest = 0
    for q in sorted(changes, reverse=True):
        for i, bit in changes[q]:
            new_code[i] ^= bit
            if bit & 12:  # center digit occupies bits 2,3 of new_code
                m[i] += 1
            w[i] = cost[64 * (i // 16384) + new_code[i]] - old_cost[i] + MARGIN*m[i]
        p = [0] * 16384
        for _ in range(3):
            for i, weight in enumerate(w):
                t = targets[i]
                candidate = p[i // 4] + weight
                if candidate > p[t]:
                    p[t] = candidate
        for i, weight in enumerate(w):
            if p[targets[i]] < p[i // 4] + weight:
                raise AssertionError(("full potential", q, i))
        largest = max(largest, max(p))
    check(largest == 7488, ("largest potential", largest))
    print(f"Full graph: 16384 states, 65536 edges, {len(changes)} nontrivial "
          f"safe regimes, max generated potential={largest}")


def check_cycle(losses, scores):
    x = columns(8, 190)
    trace, seen = [], set()
    for j in range(8):
        h = j % 4
        old = tuple(x[(j + k) % 8] for k in range(-3, 4))
        seen.add((h, old[:6]))
        triples = edge_scores(scores, h, old)
        # The unsafe global cell is 995 <= lambda < 1003.
        new = updated(old, triples, 995)
        check(new == updated(old, triples, 1002), ("first cell", j))
        trace.append(charge(losses, h, old, new))
    check(len(seen) == 8, "non-simple witness")
    check(trace == [(-738, 0), (816, 2), (784, 0)] + [(0, 0)] * 5, trace)
    weight = sum(MULT * d + int(m > 0) for d, m in trace)
    check(weight == 14123871, "cycle weight")
    print(f"First unsafe cycle: 190 -> 178, delta E=862, weight={weight}")


def check_witnesses():
    # Expected scores identify entire intervals, including both sides of ties.
    for x, u in [(62, (-782, 666, 1454, 882, -174, -454, 266, 90)),
                 (126, (-670, 772, 1548, 882, 114, -244, -508, 98)),
                 (245, (1158, -798, 774, 226, 62, -82, 958, 1454))]:
        check(whole(4, x)[1] == u, ("width 4 scores", x))
    cases = [
        (62, 882, 58, 7558, 6212), (62, 881, 50, 7558, 8962),
        (245, 882, 52, 8292, 7878), (126, 882, 122, 5508, 3686),
        (126, 772, 114, 5508, 6436), (126, 114, 112, 5508, 5830),
        (126, 98, 96, 5508, 10884), (126, 1, 224, 5508, 10950),
    ]
    for x, lam, y, before, after in cases:
        check(step(4, x, lam) == (y, before, after), ("width 4", x, lam))

    for n in (8, 12, 16, 20):
        offset = 16384 * ((n - 8) // 4)
        tests = [(190, 1003, 186, 23816, 22470),
                 (190, 1002, 178, 23816, 24678),
                 (190, 683, 178, 23816, 24678),
                 (3392, 1003, 2112, 29030, 28036)]
        for x, lam, y, before, after in tests:
            check(step(n, x, lam) == (y, before + offset, after + offset),
                  ("padding", n, x, lam))
        for x, first, pairs in [
            (190, -2, [(0, 15), (3, -49), (-605, 683), (1454, 1003),
                       (-82, 107), (355, 299), (-61, -49), (0, 15)]),
            (3392, 1, [(-177, 0), (271, 110), (-763, 331), (1210, -428),
                       (1069, -134), (195, 522), (-177, -177)])]:
            expected = [(0, 0)] * n
            for j, pair in enumerate(pairs, first):
                expected[j % n] = pair
            check(whole(n, x)[1] == sum(expected, ()), ("padded scores", n, x))
        for x, lam, y, before, after in cases[3:]:
            xx = encode(columns(4, x) * (n // 4))
            yy = encode(columns(4, y) * (n // 4))
            check(step(n, xx, lam) == (yy, before * (n // 4), after * (n // 4)),
                  ("periodic repetition", n, x, lam))
    print("Endpoint ties, sharp margins, zero padding and repeated 126: PASS")


def check_obstructions(losses, scores):
    x = encode((3, 3, 2, 0, 0, 0, 0, 1))
    check(step(8, x, 1003) == (x ^ 15, 30728, 27524), "synchronous control")
    check(whole(8, x ^ 12)[0] == 30822, "partial-update control")
    old_ring, new_ring = "00133320", "00100020"
    contexts = ["3200013", "2000133", "0001330", "0013302",
                "0333322", "1033200", "0332000", "3320001"]
    charges = []
    for j, context in enumerate(contexts):
        h, old = j % 4, tuple(map(int, context))
        new = updated(old, edge_scores(scores, h, old), 1003)
        for ring, triple in ((old_ring, old[2:5]), (new_ring, new)):
            check(triple == tuple(int(ring[(j + k) % 8]) for k in (-1, 0, 1)),
                  ("coarse graph overlap", j))
        d, m = charge(losses, h, old, new)
        charges.append(d + MARGIN * m)
    check(charges == [0, 0, 2078, 1666, -7198, 1666, 2078, 0], charges)
    check(sum(charges) == 290, "coarse graph")
    real = step(8, encode(tuple(map(int, old_ring))), 1003)
    check(columns(8, real[0]) == (0, 0, 1, 1, 0, 2, 2, 0), "real ring")
    print("Negative controls: partial update +94, spurious coarse cycle +290")


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--thresholds", action="store_true",
                        help="also list the ordered rational thresholds")
    args = parser.parse_args()
    losses, scores, levels = local_tables()
    print("Local tables: 8192 exact quartic derivatives, 483 positive levels")
    four = check_width(4, losses, scores, levels)
    check_width(8, losses, scores, levels)
    if args.thresholds:
        for name, values in (("N=4", four), ("N>=8, 4|N", levels)):
            print(name, " ".join(str(Fraction(1024, v)) for v in values))
    check_sparse(losses, scores)
    check_full_graph(losses, scores, levels)
    check_cycle(losses, scores)
    check_witnesses()
    check_obstructions(losses, scores)
    print("PASS R14-A2 | eta*(4)=512/441 | eta*(N>=8, 4|N)=1024/1003")


if __name__ == "__main__":
    main()
