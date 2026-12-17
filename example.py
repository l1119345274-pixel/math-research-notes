"""Note 020. Count unit distances in two explicit placements, using integers.

A point (i, j, t) has Cartesian coordinates (i + j/2, j*sqrt(3)/2 + t).
The vertical offset t is 1 only for the translated copy. The written proof
handles optimality. This program only checks the two displayed witnesses.
"""
import argparse
from itertools import combinations


def unit(p, q):
    i, j, t = (a - b for a, b in zip(p, q))
    # Four times the squared distance is
    # (2*i + j)^2 + 3*j^2 + 4*t^2 + 4*j*t*sqrt(3).
    return j * t == 0 and (2*i + j)**2 + 3*j*j + 4*t*t == 4


def placements(m):
    if m not in range(6, 37, 6):
        raise ValueError('Use 6, 12, 18, 24, 30 or 36 for this small demo.')
    a = [(i, j, 0) for i in range(m) for j in range(m - 1)
         if j == 0 or i % 6 in (0, 1, 3)]
    b = [(i, j, 1) for i, j, _ in a]
    c = [(m - 1 - i, m - 1 - j, 0) for i, j, _ in a]
    return a, b, c


def edges(a, b):
    points = a + b
    if len(set(points)) != len(points):
        raise ValueError('The displayed placements must have no shared vertices.')
    for i, k in combinations(range(len(points)), 2):
        if unit(points[i], points[k]):
            yield points[i], points[k], i < len(a) <= k


def check(m):
    a, b, c = placements(m)
    total = []
    for label, second, prediction in [
        ('translation', b, (13*m*m - 4*m)//6 - 2),
        ('half-turn', c, 3*m*m - 4*m + 1),
    ]:
        pairs = list(edges(a, second))
        cross = sum(int(row[2]) for row in pairs)
        same = len(pairs) - cross
        if len(pairs) != prediction or same != (5*m*m - 2*m)//3 - 2:
            raise ArithmeticError('The enumeration disagrees with note 020.')
        total.append(len(pairs))
        print(f'{label:12}  {same} internal + {cross} cross = {len(pairs)}')
    print(f'm = {m}, {len(a)} points per copy, difference = {total[1] - total[0]}')


if __name__ == '__main__':
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument('m', nargs='?', default=18, type=int, choices=range(6, 37, 6))
    check(cli.parse_args().m)
