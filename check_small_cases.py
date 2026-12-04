#!/usr/bin/env python3
"""Check the applications of theorem hypotheses for L <= 16.

This is a finite check of hypotheses. It uses no graph enumeration, color search, or third-party packages.
Profiles list the edge counts of the stars in nonincreasing order. The order of the two targets does not matter.
The last pair is handled by the separate two-matching argument in the manuscript.
"""

from collections import Counter
from itertools import combinations_with_replacement
from typing import Iterator, List, Optional, Tuple


Profile = Tuple[int, ...]
Diagonal = List[Tuple[int, int]]
LIMIT = 16
ADDITIONAL_PAIR = ((2, 1, 1), (4, 2, 1), 16)


def partitions(total: int, maximum: int) -> Iterator[Profile]:
    """Yield the nonincreasing partitions of total with parts <= maximum."""
    if total == 0:
        yield ()
        return
    for part in range(min(total, maximum), 0, -1):
        for suffix in partitions(total - part, part):
            yield (part,) + suffix


def diagonals(a: Profile, b: Profile) -> List[Diagonal]:
    """Group the pairs of component sizes by their diagonal index."""
    groups: List[Diagonal] = [[] for _ in range(len(a) + len(b) - 1)]
    for i, red_size in enumerate(a):
        for j, blue_size in enumerate(b):
            groups[i + j].append((red_size, blue_size))
    return groups


def threshold(r: int, z: int) -> int:
    """Evaluate the paper's matching threshold T(r,z), for r,z >= 2."""
    return max(z // 2, r - 1 + (z - 2) // r)


def coverage(a: Profile, b: Profile, groups: List[Diagonal]) -> Optional[str]:
    """Return one applicable result or None if these tests do not suffice."""
    if min(a[0], b[0]) == 1:
        return 'Matching against a star forest'
    if min(len(a), len(b)) == 1:
        return 'A star against a star forest'
    if min(len(a), len(b)) == 2:
        return 'Two components on one side (You)'
    if a[1] == b[1] == 1:
        return 'At most one larger star on each side'
    if max(a[0], b[0]) <= 2:
        return 'Components K2 and P3'
    if min(a[-1], b[-1]) >= 2:
        return 'Theorem 1.4(1)'

    for red, blue in ((a, b), (b, a)):
        s, t = len(red), len(blue)
        u, v = red.count(1), blue.count(1)
        if u <= v and sum(blue) - t >= threshold(s, t):
            return 'Theorem 1.4(2)'
        if u == 0 and v > 0 and sum(red) - 2 * s >= threshold(t, s):
            return 'Theorem 1.4(3)'
        if (u == v and u in (1, 2)) or (u == 0 and v == 1 and s <= t):
            return 'Corollary on small multiplicities'
        if (
            red.count(3) >= 1
            and red.count(2) == 3
            and red.count(1) == 1
            and red[0] == 3
            and blue[0] == 2
            and blue.count(1) == 2
        ):
            return 'Subcubic exact family'

    if sum(a) - len(a) < threshold(len(b), len(a)) and sum(b) - len(b) < threshold(len(a), len(b)):
        return None
    for group in groups:
        maximum = max(x + y for x, y in group)
        if not any(x + y == maximum and (x % 2 or y % 2) for x, y in group):
            return None
    return 'Explicit one-matching criterion'


def main() -> int:
    profiles = [
        (size, profile)
        for size in range(1, LIMIT + 1)
        for profile in partitions(size, size)
    ]
    totals: Counter = Counter()
    covered: Counter = Counter()
    uncovered = []
    for (size_a, a), (size_b, b) in combinations_with_replacement(profiles, 2):
        # A monotone path through the (i,j) grid visits every row and column.
        # The sum on that path is at least e(A) + e(B) - 1, and is at most L.
        if size_a + size_b - 1 > LIMIT:
            continue
        groups = diagonals(a, b)
        value = sum(max(x + y - 1 for x, y in group) for group in groups)
        if value > LIMIT:
            continue
        totals[value] += 1
        if coverage(a, b, groups) is None:
            uncovered.append((a, b, value))
        else:
            covered[value] += 1

    print('L    pairs   covered by the listed criteria')
    for value in range(1, LIMIT + 1):
        print(f'{value:2d} {totals[value]:8d} {covered[value]:9d}')
    print(f'Pairs with L <= 12: {sum(totals[l] for l in range(1, 13))}')
    print(f'Pairs with L <= 15: {sum(totals[l] for l in range(1, 16))}')
    for a, b, value in uncovered:
        maxima = tuple(max(x + y - 1 for x, y in group) for group in diagonals(a, b))
        print(f'Outside the listed criteria: {a} versus {b}, L={value}, maxima={maxima}')

    if uncovered != [ADDITIONAL_PAIR]:
        print('FAILURE: the hypotheses leave an unexpected list of pairs.')
        return 1
    if sum(totals[l] for l in range(1, 13)) != 578 or sum(totals[l] for l in range(1, 16)) != 1477:
        print('FAILURE: the number of target pairs differs from the reference count.')
        return 1

    a, b, value = ADDITIONAL_PAIR
    s, t = len(a), len(b)
    u, v = a.count(1), b.count(1)
    shortened = tuple(size - 1 for size in b if size >= 2)
    first_weight = sum(b) - t
    second_weight = sum(shortened) - len(shortened)
    needed = 2 * (s + t - 1) - min(u, v)
    obtained = (s + t - 1) + (s + len(shortened) - 1)
    if not (
        first_weight >= threshold(s, t)
        and second_weight >= threshold(s, len(shortened))
        and obtained >= needed
        and sum(totals.values()) == 1992
    ):
        print('FAILURE: the additional proof check differs from the reference calculation.')
        return 1
    print(f'Additional pair at L={value}: the proof obtains {obtained} matching edges, and needs {needed}.')
    print(f'All {sum(totals.values())} pairs with L <= {LIMIT} are covered by the cited results and the additional proof.')
    return 0


if __name__ == '__main__':
    raise SystemExit(main())
