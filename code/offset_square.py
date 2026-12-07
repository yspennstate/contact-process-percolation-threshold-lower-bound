"""Exact two-tiling comparison. Read a 4x4 source from boundary_relations --source.

Arguments: source.tsv, profile.txt, target numerator, target denominator,
output prefix. Writes two full-order input files. Also tests both comparisons
on the single-site addition graph with a separate integer maximum flow.
"""
import argparse
from collections import deque
from pathlib import Path

SIDE = 4
N = SIDE * SIDE
SIZE = 1 << N
UNIT = 1 << 58
FULL = SIZE - 1
PORTS = [v for v in range(N) if v % 4 in (0, 3) or v // 4 in (0, 3)]
CORNERS = {0, 3, 12, 15}
ADJ = [[w for w in range(N) if abs(v % 4 - w % 4) + abs(v // 4 - w // 4) == 1]
       for v in range(N)]


def relation(mask):
    """Use bit 16*i+j for connection i,j and diagonals for open corners."""
    bits = 0
    remaining = mask
    while remaining:
        origin = (remaining & -remaining).bit_length() - 1
        remaining ^= 1 << origin
        pending = [origin]
        boundary = []
        while pending:
            v = pending.pop()
            if v in PORTS:
                boundary.append(v)
            for w in ADJ[v]:
                if remaining >> w & 1:
                    remaining ^= 1 << w
                    pending.append(w)
        for i, v in enumerate(boundary):
            if v in CORNERS:
                bits |= 1 << (16 * v + v)
            for w in boundary[:i]:
                bits |= 1 << (16 * max(v, w) + min(v, w))
    return bits


def classify():
    bitpos = []
    for g in range(8):
        move = []
        for v in range(N):
            x, y = v % 4, v // 4
            if g & 1:
                x, y = y, x
            if g & 2:
                x = 3 - x
            if g & 4:
                y = 3 - y
            move.append(1 << (x + 4*y))
        bitpos.append(move)
    classes = [-1]*SIZE
    canonical = {}
    representatives = []
    for mask in range(SIZE):
        if classes[mask] >= 0:
            continue
        members = [v for v in range(N) if mask >> v & 1]
        images = {sum(move[v] for v in members) for move in bitpos}
        key = min(relation(image) for image in images)
        if key not in canonical:
            canonical[key] = len(representatives)
            representatives.append(mask)
        for image in images:
            classes[image] = canonical[key]
    return classes, representatives


def transpose(mask):
    return (mask & 9) | ((mask & 2) << 1) | ((mask & 4) >> 1)


def reverse(mask):
    return sum(((mask >> k) & 1) << (3-k) for k in range(4))


def tile_laws(classes, nclass, profile, denom, p, q):
    assert len(profile) == 16 and sum(profile) == denom and min(profile) > 0
    assert all(profile[s] == profile[transpose(s)] for s in range(16))
    assert 0 < p < q
    # In the first tiling, local bit 0 points towards the outer corner.
    # After shifting by (2,2), both local coordinates are reversed.
    loc = [(x//2 + 2*(y//2), int(x in (1, 2)) + 2*int(y in (1, 2)))
           for y in range(4) for x in range(4)]
    laws = [[0]*nclass for _ in range(3)]
    bern = [UNIT * p**j * (q-p)**(N-j) // q**N for j in range(N+1)]
    denominator = denom**4
    flipped = [profile[reverse(s)] for s in range(16)]
    for mask, cl in enumerate(classes):
        blocks = [0]*4
        for v, (block, bit) in enumerate(loc):
            blocks[block] |= ((mask >> v) & 1) << bit
        for law, weights in zip(laws[:2], (profile, flipped)):
            mass = UNIT
            for s in blocks:
                mass *= weights[s]
            law[cl] += mass // denominator
        laws[2][cl] += bern[mask.bit_count()]
    missing = [UNIT - sum(law) for law in laws]
    # Stage-one target down, stage-two source up, final target down.
    for law, vertex, deficit in zip(laws, (0, FULL, 0), missing):
        assert 0 <= deficit <= SIZE
        law[classes[vertex]] += deficit
    return laws, missing


def addition_graph(classes, nclass):
    edges = [set() for _ in range(nclass)]
    for mask, cl in enumerate(classes):
        bits = mask ^ FULL
        while bits:
            bit = bits & -bits
            target = classes[mask | bit]
            if target != cl:
                edges[cl].add(target)
            bits ^= bit
    return edges


def flow(edges, balance):
    """FIFO push-relabel on upward moves induced by adding one site."""
    n = len(edges)
    source, sink = n, n+1
    residual = [dict() for _ in range(n+2)]

    def arc(u, v, cap):
        residual[u][v] = cap
        residual[v].setdefault(u, 0)

    for u, targets in enumerate(edges):
        for v in targets:
            arc(u, v, UNIT)
    for u, value in enumerate(balance):
        if value > 0:
            arc(source, u, value)
        elif value < 0:
            arc(u, sink, -value)
    height = [n+3]*(n+2)
    height[sink] = 0
    bfs = deque([sink])
    while bfs:
        u = bfs.popleft()
        for v in residual[u]:
            if v != source and height[v] == n+3 and residual[v][u]:
                height[v] = height[u] + 1
                bfs.append(v)
    height[source] = n+2
    excess = [0]*(n+2)
    active = deque()
    for u, cap in residual[source].items():
        residual[u][source] += cap
        residual[source][u] = 0
        excess[u] = cap
        active.append(u)
    while active:
        u = active.popleft()
        while excess[u]:
            for v, cap in residual[u].items():
                if cap and height[u] == height[v]+1:
                    if v < n and excess[v] == 0:
                        active.append(v)
                    amt = min(cap, excess[u])
                    residual[u][v] -= amt
                    residual[v][u] += amt
                    excess[u] -= amt
                    excess[v] += amt
                    if not excess[u]:
                        break
            if excess[u]:
                height[u] = 1 + min(height[v] for v, cap in residual[u].items() if cap)
    return excess[sink]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('source', type=Path)
    parser.add_argument('profile', type=Path)
    parser.add_argument('p', type=int)
    parser.add_argument('q', type=int)
    parser.add_argument('prefix')
    args = parser.parse_args()
    classes, reps = classify()
    with args.source.open() as f:
        side, n = map(int, next(f).split())
        rows = [list(map(int, line.split())) for line in f]
    assert side == SIDE and n == len(reps) and reps == [row[0] for row in rows]
    source = [row[1] for row in rows]
    assert min(source) >= 0 and sum(source) == UNIT
    den, *weights = map(int, args.profile.read_text().split())
    (first, shifted, target), missing = tile_laws(classes, n, weights, den, args.p, args.q)
    edges = addition_graph(classes, n)
    print('classes', n, 'addition arcs', sum(map(len, edges)), 'rounding deficits', *missing)
    for stage, (a, b) in enumerate(((source, first), (shifted, target)), start=1):
        balance = [x-y for x, y in zip(a, b)]
        assert sum(balance) == 0
        with open(f'{args.prefix}-{stage}.tsv', 'w') as out:
            print(side, n, file=out)
            for mask, value in zip(reps, balance):
                print(mask, value, file=out)
        required = sum(max(z, 0) for z in balance)
        sent = flow(edges, balance)
        print('stage', stage, 'required', required, 'transported', sent, 'deficit', required-sent)


if __name__ == '__main__':
    main()
