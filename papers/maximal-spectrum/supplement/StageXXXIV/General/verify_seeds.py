"""Exact independent verification of the small seed input to the width theorem.

Masks are the numerical data in Nowicki & Eve, Siora IV, collected p.52,
record 25424272. Each mask encodes the minus signs of a retained row.
Original numerical source
https://maciejnowicki-hyperintelligence-eve.com/paper/25424272-neul-siora-i-vi-advances-toward-the-hadamard-conjecture-improved-symmetric-exponen/

No downloads needed. Run with Python 3.10+ without -O.
The computation here uses elimination modulo 101 on all columns, followed
by testing split sums of the free signs against the determined signs.
"""
from itertools import combinations

SEEDS = {
    (20, 12): [
        0, 1047552, 1016800, 601770,
        643254, 371286, 293346, 120650,
    ],
    (36, 14): [
        0, 68719214592, 68585520640, 28198189674,
        23457044378, 52565681900, 25020111996, 41363789610,
        44446483826, 10584421478, 26102187788, 36991030964,
        15796080222, 40547167030, 12450582496, 64598907876,
        20892182954, 46759096508, 7762846508, 20047432882,
        45603150110, 1062943568,
    ],
    (36, 15): [
        0, 68719214592, 68585520640, 7223617890,
        29205289420, 14585106006, 28876281206, 36940755622,
        15596289208, 18933015780, 38237665218, 55634962846,
        48631983588, 56961751086, 45288434972, 48726041466,
        22195239702, 60698503882, 26693985068, 39672202398,
        3684224590,
    ],
    (36, 17): [
        0, 68719214592, 68585520640, 7223617890,
        29205289420, 14585106006, 28876281206, 53355293358,
        2070259656, 26702105520, 39666898342, 53812108554,
        25001681302, 7682964276, 60682055060, 37896396466,
        40391767324, 37486218076, 15622527630,
    ],
    (36, 18): [
        0, 68719214592, 68585520640, 7223617890,
        29205289420, 14585106006, 28876281206, 54030732120,
        26649356966, 36292221130, 22963198014, 44655769968,
        43936629142, 20998311694, 53377442492, 56058600866,
        54018862196, 49422389818,
    ],
    (36, 19): [
        0, 68719214592, 68585520640, 7223617890,
        29205289420, 14585106006, 28876281206, 19694806628,
        42170409758, 23164736120, 37802785478, 52234767018,
        47595600052, 6346782444, 27425303702, 55134880986,
        35359543508,
    ],
    (40, 21): [
        0, 1099510579200, 1098438933504, 296133510300,
        963636605212, 663738566966, 322073014180, 59683087722,
        229401054028, 695191755886, 878565289816, 181780736808,
        122771413642, 936914874604, 852193383266, 589683144326,
        419484625074, 791989226962, 65441488982,
    ],
}

def free_coefficients(rows, n, p=101):
    a = [[1 - 2*((row >> i) & 1) for i in range(n)] for row in rows]
    pivots = []
    for j in range(n):
        h = len(pivots)
        k = next((i for i in range(h, len(a)) if a[i][j]), None)
        if k is None:
            continue
        a[k], a[h] = a[h], a[k]
        z = pow(a[h][j], -1, p)
        a[h] = [(v*z) % p for v in a[h]]
        for i, r in enumerate(a):
            if i != h:
                a[i] = [(x-r[j]*y) % p for x, y in zip(r, a[h])]
        pivots.append(j)
    assert len(pivots) == len(a)
    assert all(row[j] == int(k == l)
               for k, row in enumerate(a) for l, j in enumerate(pivots))
    return [[-row[j] % p for row in a] for j in range(n) if j not in pivots]

def sums(cols, fixed):
    out = [fixed]
    for col in cols:
        out = [[x+s*y for x, y in zip(a, col)] for a in out for s in (1,-1)]
    return out

def check(n, b, rows, p=101):
    assert len(rows) == n-b and all(0 <= r < 1 << n for r in rows)
    assert all((s ^ t).bit_count() == n//2 for s, t in combinations(rows, 2))
    cols = free_coefficients(rows, n, p)
    assert len(cols) == b
    # Orient the first free sign positively. Reduce only after adding halves.
    left = sums(cols[1:b//2], cols[0])
    right = sums(cols[b//2:], [0]*len(rows))
    assert len(left)*len(right) == 1 << (b-1)
    hits = 0
    for x in left:
        for y in right:
            if (x[0]+y[0]) % p in (1, p-1):
                hits += 1
                if all((a+c) % p in (1, p-1) for a, c in zip(x, y)):
                    raise AssertionError((n, b, x, y))
    return len(left)*len(right), hits

if __name__ == '__main__':
    assert __debug__
    assert {b for n, b in SEEDS} == {12, 14, 15, 17, 18, 19, 21}
    for (n, b), rows in SEEDS.items():
        tests, first = check(n, b, rows)
        print(f'n={n:2d}  deficit={b:2d}  orientations={tests:7d}  first={first:6d}  solutions=0')
