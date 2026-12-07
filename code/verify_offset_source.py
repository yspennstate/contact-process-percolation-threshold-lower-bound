"""Check a 4x4 source TSV by gathering incoming transitions on configuration orbits.

Usage: python3 -B verify_offset_source.py rate_numerator rate_denominator
       steps source.tsv. NumPy uses only 64-bit integer operations.
"""
import argparse
from pathlib import Path

import numpy as np

from offset_square import ADJ, FULL, N, SIZE, UNIT, classify


def check(a, b, steps, source):
    assert 0 < 2*a <= b <= 10000 and steps > 0
    masks = np.arange(SIZE, dtype=np.int64)
    minimal = masks.copy()
    for swap in (False, True):
        for xflip in (False, True):
            for yflip in (False, True):
                transformed = np.zeros(SIZE, dtype=np.int64)
                for v in range(N):
                    x, y = v % 4, v // 4
                    if swap:
                        x, y = y, x
                    w = (3-x if xflip else x) + 4*(3-y if yflip else y)
                    transformed |= ((masks >> v) & 1) << w
                minimal = np.minimum(minimal, transformed)
    reps, orbit, mult = np.unique(minimal, return_inverse=True, return_counts=True)
    count = len(reps)
    degree = N*(b+4*a)
    incoming = np.empty((count, N+1), dtype=np.int64)
    weight = np.empty_like(incoming)
    stay = np.full(count, degree, dtype=np.int64)
    for v, neighbors in enumerate(ADJ):
        infected = reps >> v & 1
        births = a*(4-len(neighbors) + sum(reps >> w & 1 for w in neighbors))
        stay -= np.where(infected, b, births)
        incoming[:, v] = orbit[reps ^ (1 << v)]
        weight[:, v] = np.where(infected, births, b)
    incoming[:, N] = np.arange(count)
    weight[:, N] = stay
    assert weight.min() >= 0
    assert int((mult @ weight).sum()) == SIZE * degree
    mass = np.array([UNIT*(2**int(r).bit_count())//(3**N) for r in reps], dtype=np.int64)
    mass[-1] += UNIT - int(mass @ mult)
    # Split the multiply-add into two 32-bit limbs. Both component sums and
    # the final remainder fit in signed int64 for all supported denominators.
    base = 1 << 32
    for _ in range(steps):
        before = mass[incoming]
        high = ((before >> 32)*weight).sum(axis=1)
        low = ((before & (base-1))*weight).sum(axis=1)
        mass = (high//degree)*base + ((high % degree)*base + low)//degree
    missing = UNIT-int(mass @ mult)
    assert missing >= 0
    mass[-1] += missing
    assert reps[-1] == FULL and int(mass @ mult) == UNIT
    classes, labels = classify()
    agg = [0]*len(labels)
    for cl, value in zip(classes, mass[orbit]):
        agg[cl] += int(value)
    with source.open() as stream:
        assert list(map(int, next(stream).split())) == [4, len(labels)]
        rows = [tuple(map(int, line.split())) for line in stream]
    assert rows == list(zip(labels, agg))
    print(f'{a}/{b}, {steps} steps, {count} configuration orbits, rounding deficit {missing}, '
          f'all {len(rows)} source relation masses match')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('a', type=int)
    parser.add_argument('b', type=int)
    parser.add_argument('steps', type=int)
    parser.add_argument('source', type=Path)
    args = parser.parse_args()
    check(args.a, args.b, args.steps, args.source)
