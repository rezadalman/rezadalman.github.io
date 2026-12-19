"""Verify dyadic comparison blocks, square tiling, and signed chain scores."""
from collections import Counter, defaultdict
from fractions import Fraction
from itertools import combinations, product
from random import Random

import itertools


def cross(o, a, b):
    return (a[0] - o[0]) * (b[1] - o[1]) - (a[1] - o[1]) * (b[0] - o[0])


def hull(pts):
    pts = sorted(set(pts))
    if len(pts) <= 2:
        return pts
    lo = []
    for p in pts:
        while len(lo) >= 2 and cross(lo[-2], lo[-1], p) <= 0:
            lo.pop()
        lo.append(p)
    up = []
    for p in reversed(pts):
        while len(up) >= 2 and cross(up[-2], up[-1], p) <= 0:
            up.pop()
        up.append(p)
    return lo[:-1] + up[:-1]


def in_hull(q, H):
    if len(H) == 1:
        return q == H[0]
    if len(H) == 2:
        a, b = H
        return (cross(a, b, q) == 0
                and min(a[0], b[0]) <= q[0] <= max(a[0], b[0])
                and min(a[1], b[1]) <= q[1] <= max(a[1], b[1]))
    return all(cross(H[i], H[(i + 1) % len(H)], q) >= 0 for i in range(len(H)))


def brute(P, w):
    n = len(P)
    best = 0
    for m in range(1, n + 1):
        for sub in itertools.combinations(range(n), m):
            H = hull([P[i] for i in sub])
            val = sum(w[i] for i in range(n) if in_hull(P[i], H))
            best = max(best, val)
    return best


class BIT:
    def __init__(self, n):
        self.t = [0] * (n + 1)
        self.n = n

    def add(self, i, v):
        i += 1
        while i <= self.n:
            self.t[i] += v
            i += i & -i

    def pre(self, i):                       # sum over ranks 0 .. i-1
        s = 0
        while i > 0:
            s += self.t[i]
            i -= i & -i
        return s

    def suf(self, i):                       # sum over ranks >= i
        return self.pre(self.n) - self.pre(i)


def slope_tables(P, w):
    """A_ge and A_gt for every ordered pair with x_a < x_b."""
    n = len(P)
    order = sorted(range(n), key=lambda i: P[i][0])
    NEG = None
    Age = [[NEG] * n for _ in range(n)]
    Agt = [[NEG] * n for _ in range(n)]
    for a in range(n):
        Q = [q for q in order if P[q][0] > P[a][0]]
        if not Q:
            continue
        slope = {q: Fraction(P[q][1] - P[a][1], P[q][0] - P[a][0]) for q in Q}
        vals = sorted(set(slope.values()))
        rank = {v: i for i, v in enumerate(vals)}
        bit = BIT(len(vals))
        j = 0
        for b in Q:                          # Q is in increasing x
            while j < len(Q) and P[Q[j]][0] <= P[b][0]:
                bit.add(rank[slope[Q[j]]], w[Q[j]])
                j += 1
            r = rank[slope[b]]
            Age[a][b] = bit.suf(r)
            Agt[a][b] = bit.suf(r + 1)
    return Age, Agt


def colors(p, table, slopes):
    lo, hi = min(slopes[e] for e in table), max(slopes[e] for e in table)
    labels = sorted({v for edge in table for v in edge})
    ranks = []
    for axis in (lambda x, y: y-lo*x, lambda x, y: hi*x-y):
        order = sorted(labels, key=lambda v: (axis(*p[v]), p[v][0]))
        ranks.append({v: i for i, v in enumerate(order)})
    result = {}
    for u, v in table:
        key = []
        for rank in ranks:
            i, j = rank[u], rank[v]
            assert i < j
            level = (i ^ j).bit_length()
            key.append((level, i >> level))
        result[u, v] = tuple(key)
    return result


def chunks(values, side):
    for start in range(0, len(values), side):
        yield values[start:start+side]


def join(p, slopes, left, right, cutoff, stats, lengths, mass):
    incoming, outgoing = defaultdict(lambda: defaultdict(set)), defaultdict(lambda: defaultdict(set))
    for (s, a), key in colors(p, left, slopes).items():
        incoming[a][key].add(s)
    for (a, t), key in colors(p, right, slopes).items():
        outgoing[a][key].add(t)
    groups = defaultdict(list)
    for a in incoming.keys() & outgoing.keys():
        for i, j in product(incoming[a], outgoing[a]):
            groups[i, j].append(a)

    out = left | right
    expected = {(s, a, t) for s, a in left for b, t in right if a == b}
    old = {e: scores.copy() for e, scores in lengths.items()}
    bound = 1+sum(abs(w[1]) for w in old.values())
    missing = -5*bound
    packed = {}
    if lengths and isinstance(mass, int):
        bits = (len(p)**2).bit_length()
        stride = 4*mass+1
        mask = (1 << (stride*bits))-1
        for edge, table in old.items():
            packed[edge] = sum(1 << (bits*(r*stride+mass+v)) for r, v in table.items())
    seen = set()
    left_faces, right_faces, output_faces = Counter(), Counter(), Counter()
    for (i, j), mid in groups.items():
        src, dst = sorted(incoming[mid[0]][i]), sorted(outgoing[mid[0]][j])
        assert all(incoming[a][i] == set(src) and outgoing[a][j] == set(dst) for a in mid)
        x, y, z = len(src), len(mid), len(dst)
        left_faces.update(product(src, mid))
        right_faces.update(product(mid, dst))
        output_faces.update(product(src, dst))
        h = min(x, y, z)
        for label in (i, j):
            assert all(2**(level-1) >= h for level, _ in label)
        stats['blocks'] += 1
        side = h if h > cutoff else 1
        stats['nontrivial'] += side > 1
        stats['multi middle'] += y > side > 1
        stats['uneven tiles'] += any(k % side for k in (x, y, z))
        for S, V, T in product(*(chunks(v, side) for v in (src, mid, dst))):
            for s, t in product(S, T):
                assert (s, t) in out
                for a in V:
                    assert (s, a, t) not in seen
                    seen.add((s, a, t))
                out[s, t] = max(out[s, t], max(left[s, a]+right[a, t] for a in V))
                if lengths:
                    tile = {}
                    for r in {r for a in V for r in old[s, a]}:
                        for q in {q for a in V for q in old[a, t]}:
                            score = max(old[s, a].get(r, missing)+old[a, t].get(q, missing)
                                        for a in V)
                            if score >= -bound:
                                tile[r+q] = max(tile.get(r+q, missing), score)
                    if packed:
                        value = sum(packed[s, a]*packed[a, t] for a in V)
                        decoded = {}
                        for k in range(2, len(p)):
                            block = (value >> (k*bits*stride)) & mask
                            if block:
                                decoded[k] = (block.bit_length()-1)//bits-2*mass
                        assert decoded == tile
                        stats['encoded entries'] += 1
                    for k, score in tile.items():
                        lengths[s, t][k] = max(lengths[s, t].get(k, missing), score)
    assert seen == expected
    bits = max(1, (len(p)-1).bit_length())
    assert left_faces.keys() <= left.keys()
    assert right_faces.keys() <= right.keys()
    assert output_faces.keys() <= out.keys()
    assert max(left_faces.values(), default=0) <= bits**2
    assert max(right_faces.values(), default=0) <= bits**2
    assert max(output_faces.values(), default=0) <= bits**4
    direct = left | right
    for s, a, t in expected:
        direct[s, t] = max(direct[s, t], left[s, a]+right[a, t])
    assert out == direct
    stats['joins'] += 1
    stats['triples'] += len(seen)
    stats['single-slope child joins'] += (
        len({slopes[edge] for edge in left}) == 1
        or len({slopes[edge] for edge in right}) == 1
    )
    return out


def audit(points, weights, stats, cutoff=0, exhaustive=True):
    weight_at = dict(zip(points, weights))
    weights = [weight_at[q] for q in sorted(points)]
    points = sorted(points)
    n = len(points)
    span = max(y for x, y in points)-min(y for x, y in points)+1
    p = [(span*x+y, y) for x, y in points]
    slopes = {(s, t): Fraction(p[t][1]-p[s][1], p[t][0]-p[s][0])
              for s, t in combinations(range(n), 2)}
    ge, gt = slope_tables(p, weights)
    groups = defaultdict(list)
    for edge, slope in slopes.items():
        groups[slope].append(edge)

    def chains(keys, upper, unit):
        if len(keys) == 1:
            return {(s, t): 1 if unit else -gt[s][t] if upper else ge[s][t]
                    for s, t in groups[keys[0]]}
        total = sum(len(groups[k]) for k in keys)
        before = mid = 0
        while 2*(before+len(groups[keys[mid]])) < total:
            before += len(groups[keys[mid]])
            mid += 1
        assert 2*max(before, total-before-len(groups[keys[mid]])) <= total
        table = None
        for part in (keys[:mid], keys[mid:mid+1], keys[mid+1:]):
            if not part:
                continue
            child = chains(part, upper, unit)
            table = child if table is None else join(
                p, slopes, table, child, cutoff, stats, exact[upper], sum(map(abs, weights)))
        return table

    for unit in (False, True):
        exact = [{e: {1: -gt[e[0]][e[1]] if upper else ge[e[0]][e[1]]} for e in slopes}
                 if exhaustive and not unit else {} for upper in (False, True)]
        lo, hi = (chains(sorted(groups, reverse=u), u, unit) for u in (False, True))
        assert lo.keys() == hi.keys() == slopes.keys()
        if exhaustive:
            best = max(lo[s, t]+hi[s, t]+(0 if unit else weights[s]) for s, t in slopes)
            if unit:
                assert best == max(len(hull(sub)) for r in range(2, n+1)
                                   for sub in combinations(points, r))
            else:
                assert max(0, best, *weights) == brute(points, weights)
                found, expected = {}, {}
                for s, t in slopes:
                    for r, u in exact[0][s, t].items():
                        for q, v in exact[1][s, t].items():
                            if r+q >= 3:
                                score = weights[s]+u+v
                                found[r+q] = max(found.get(r+q, score), score)
                for k in range(3, n+1):
                    for sub in combinations(points, k):
                        poly = hull(sub)
                        if len(poly) == k:
                            val = sum(w for pt, w in zip(points, weights) if in_hull(pt, poly))
                            expected[k] = max(expected.get(k, val), val)
                assert found == expected
                stats['exact counts'] += n-2
    stats['inputs'] += 1
    stats['hull checks'] += 2*exhaustive


def reverse_product(A, B):
    n = len(A)
    W = max(abs(v) for row in A+B for v in row)
    penalty = (3*n+3)*(W+1)
    paths = {}
    for t in range(3*n):
        for s in reversed(range(t)):
            w = -penalty
            if s < n <= t < 2*n:
                w = A[s][t-n]
            elif n <= s < 2*n <= t:
                w = B[s-n][t-2*n]
            paths[s, t] = max([w]+[paths[s, a]+paths[a, t] for a in range(s+1, t)])
    for i, j in product(range(n), repeat=2):
        assert paths[i, 2*n+j] == max(A[i][a]+B[a][j] for a in range(n))


if __name__ == '__main__':
    stats = Counter()
    rng = Random(149)
    grid = list(product(range(3), repeat=2))
    for points in combinations(grid, 5):
        audit(points, [rng.randrange(-9, 10) for _ in points], stats)
    for n in range(3, 11):
        for _ in range(32):
            points = rng.sample(list(product(range(6), repeat=2)), n)
            audit(points, [Fraction(rng.randrange(-15, 16), 7) for _ in points], stats)
        audit([(0, i) for i in range(n)], [-1]*n, stats)
        audit([(i, i*i) for i in range(n)], [0]*n, stats)
    for n in (24, 39, 64):
        for points in ([(i, i*i) for i in range(n)],
                       [(i, rng.randrange(-1000, 1001)) for i in range(n)]):
            for cutoff in (0, 2):
                audit(points, [rng.randrange(-10**30, 10**30) for _ in points],
                      stats, cutoff, False)
    assert all(stats[k] for k in (
        'nontrivial', 'multi middle', 'uneven tiles', 'single-slope child joins',
    ))
    matrices = [[v[:2], v[2:]] for v in product((-1, 0, 1), repeat=4)]
    for A, B in product(matrices, repeat=2):
        reverse_product(A, B)
        stats['reverse products'] += 1
    print(stats)
