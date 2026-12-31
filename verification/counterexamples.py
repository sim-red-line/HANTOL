"""Build two finite counterexamples as full rational channel matrices.

Run with Python 3.11+ without -O. All comparisons precede decimal display.
"""
import csv
from fractions import Fraction as F
from pathlib import Path

from certify import branch
from series import log, psi


def check_channel(rows, factor=None):
    assert len({len(row) for row in rows}) == 1
    assert all(sum(row) == 1 and min(row) > 0 for row in rows)
    if factor is not None:
        assert all(max(col) <= factor * min(col) for col in zip(*rows))


def information(prior, rows):
    marginal = [sum(p * x for p, x in zip(prior, col)) for col in zip(*rows)]
    return sum(p * x * log(x / y) for p, row in zip(prior, rows)
               for x, y in zip(row, marginal))


def check(m, k, t, zeta, record):
    size, factor = m + 1, k + 1
    T = (k - t) / m
    pi = [t / k] + [T / k] * m
    assert sum(pi) == 1 and T >= t > 0
    v = [1 + zeta] + [F(1)] * m
    base = sum(1 / x for x in v) / (k + size)
    weights = [(1 / x - base) / k for x in v]
    assert sum(weights) == base and min(weights) > 0

    # The last column in the parent is the observed rejection symbol.
    conditional = [[u * w * (factor if i == j else 1)
                    for j, w in enumerate(weights)] for i, u in enumerate(v)]
    rates = [k / (factor - 1 / v[0]) / u for u in v]
    parent = [[s * x for x in row] + [1 - s] for s, row in zip(rates, conditional)]
    direct = [[F(factor if i == j else 1, k + size) for j in range(size)]
              for i in range(size)]
    check_channel(parent, factor)
    check_channel(direct, factor)
    check_channel(conditional)
    assert any(max(col) > factor * min(col) for col in zip(*conditional))

    a = 1 / sum(p / s for p, s in zip(pi, rates))
    original = [a * p / s for p, s in zip(pi, rates)]
    assert sum(original) == 1 and 0 < a < 1
    assert [p * sum(row[:-1]) / a for p, row in zip(original, parent)] == pi
    assert (int(record['M']), int(record['k']), F(record['a_rational'])) == (size, k, a)

    # The two smallest scaled weights give the least pairwise merge penalty.
    cost = information(pi, direct)
    margin = psi(t + T) - psi(t) - psi(T) - cost
    assert margin.l > 0
    gain = information(pi, conditional) - cost
    one, two = branch(a, 1), branch(a, 2)
    assert gain.l > one.h and one.l > two.h
    for key, box in [('margin', margin), ('gap', gain), ('branch', one)]:
        lo, hi = F(record[key + '_lo']), F(record[key + '_hi'])
        assert lo <= hi and lo <= box.h and box.l <= hi
    print(f'M={size}, D={factor}, rejection={float(1-a):.12g}')
    print(f'  gain {float(gain.l):.12g} > large-D limit {float(one.h):.12g} nats')


def main():
    if not __debug__:
        raise RuntimeError('Run without optimization')
    path = Path(__file__).resolve().parent / 'reference' / 'rare.tsv'
    with path.open(encoding='ascii', newline='') as f:
        six, thirty_three = list(csv.DictReader(f, delimiter='\t'))[-2:]
    check(5, 2**80, F(1, 24), F(1, 200), six)
    check(32, 1024, F(8, 5), F(1, 25), thirty_three)
    print('PASS both finite counterexamples')


if __name__ == '__main__':
    main()
