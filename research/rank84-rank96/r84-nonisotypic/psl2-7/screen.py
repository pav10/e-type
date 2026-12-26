"""Necessary tests for reducible rational characters at rank 84.

Input is the pure character-table data emitted by export.g. An entry surviving
this program is only a character, possibly subject to further Schur-index,
integrality and geometric obstructions.
"""

import argparse
from collections import Counter
from itertools import product
import json
from pathlib import Path


RANK = 84
FIXED = {
    2: {0, 36, 38, 39, 40, 41, 42, 43, 44, 45, 46, 48},
    3: {0} | set(range(22, 49, 2)),
    7: {0, 12},
    11: {4},
    43: {0},
}


def parse_groups(path):
    pending = ""
    for line in path.read_text().splitlines():
        if line.startswith("MISSING"):
            print(line)
        if line.startswith("@@"):
            assert not pending
            pending = line[2:]
        elif pending:
            pending += line
        else:
            continue
        if pending.count("[") == pending.count("]"):
            yield json.loads(pending)
            pending = ""
    assert not pending


def dimension_sums(dims, constraints):
    """Enumerate multiplicities with suffix reachability for each fixed rank."""
    count = len(dims)
    weights = [(v, sum(1 << d for d in allowed)) for v, allowed in constraints]
    weights.append(((0,) * count, 1))
    tables = []
    for values, allowed in weights:
        reachable = [[0] * (RANK + 1) for _ in range(count + 1)]
        reachable[count][0] = 1
        for i in reversed(range(count)):
            for d in range(RANK + 1):
                possible = reachable[i + 1][d]
                if d >= dims[i]:
                    possible |= reachable[i][d - dims[i]] << values[i]
                reachable[i][d] = possible
        tables.append(reachable)

    def walk(index, degree, totals, chosen):
        if any(not (table[index][degree] & (allowed >> total))
               for table, (_, allowed), total in zip(tables, weights, totals)):
            return
        if index == count:
            assert degree == 0
            yield tuple(chosen)
            return
        for m in range(degree // dims[index] + 1):
            yield from walk(index + 1, degree - m * dims[index],
                            [total + m * w[index] for total, (w, _) in zip(totals, weights)],
                            chosen + [m])

    yield from walk(0, RANK, [0] * len(weights), [])


def partitions(frobenius, dual):
    unseen = set(range(len(frobenius)))
    while unseen:
        part = [min(unseen)]
        for k in part:
            for perm in (frobenius, dual):
                if perm[k] - 1 not in part:
                    part.append(perm[k] - 1)
        unseen.difference_update(part)
        yield part


def brauer_types(orders, full_fixed, multiplicities, brauer):
    regular_orders, frob, dual, signs, fixed = brauer
    dims = [row[0] for row in fixed]
    assert sum(d * m for d, m in zip(dims, multiplicities)) == RANK
    regular_indices = [j for j, order in enumerate(orders) if order % 3 != 0]
    assert regular_orders == [orders[j] for j in regular_indices]
    requirements = []
    for j, k in enumerate(regular_indices):
        order = orders[k]
        dimension = full_fixed.get(k)
        if order in (7, 11) or (order == 2 and dimension in (36, 48)):
            requirements.append((j, dimension // 2))
    parts = list(partitions(frob, dual))
    part_sizes = [sum(dims[i] for i in part) for part in parts]
    all_m = [multiplicities[part[0]] for part in parts]
    steps = [2 if any(signs[i] == -1 for i in part) else 1 for part in parts]
    for part, m, step in zip(parts, all_m, steps):
        assert all(multiplicities[i] == m for i in part)
        if m % step:
            return False, []
    fixed_parts = [[sum(fixed[i][j] for i in part) for part in parts]
                   for j, _ in requirements]
    has_dimension = False
    surviving = []
    for choice in product(*(range(0, m + 1, step) for m, step in zip(all_m, steps))):
        if sum(d * y for d, y in zip(part_sizes, choice)) != 42:
            continue
        has_dimension = True
        if any(sum(c * f for c, f in zip(choice, values)) != required
               for values, (_, required) in zip(fixed_parts, requirements)):
            continue
        vector = [0] * len(dims)
        for part, amount in zip(parts, choice):
            for i in part:
                vector[i] = amount
        surviving.append(vector)
    return has_dimension, surviving


def screen(group):
    name, table, group_order, orders, sizes, rows, brauer = group
    assert sum(sizes) == group_order and sizes[0] == 1 and orders[0] == 1
    assert group_order % 5 and group_order % 343
    rows = sorted((row for row in rows if row[2][0] <= 84),
                  key=lambda row: (-row[2][0], row[0][0]))
    dims = [row[2][0] for row in rows]
    constraints = set()
    prime_classes = [i for i, o in enumerate(orders) if o in FIXED]
    fixed_by_factor = {}
    for i in prime_classes:
        order = orders[i]
        ranks = [divmod(d + (order - 1) * row[2][i], order)
                 for d, row in zip(dims, rows)]
        assert all(r == 0 for _, r in ranks)
        contributions = tuple(f for f, _ in ranks)
        allowed = FIXED[order]
        if order == 2 and sizes[i] > 1:
            allowed = allowed - {0}
        constraints.add((contributions, tuple(sorted(allowed))))
        fixed_by_factor[i] = contributions
    counters = Counter()
    survivors = []
    for mult in dimension_sums(dims, sorted(constraints)):
        if sum(m != 0 for m in mult) < 2:
            continue
        trace = [sum(m * row[2][i] for m, row in zip(mult, rows))
                 for i in range(len(orders))]
        if RANK in trace[1:]:
            continue
        counters["ordinary"] += 1
        components = [[row[0], m * row[1]] for m, row in zip(mult, rows) if m]
        fixed_total = {i: sum(m * f for m, f in zip(mult, contributions))
                       for i, contributions in fixed_by_factor.items()}
        brauer_types_list = None
        if brauer:
            multiplicities = [sum(m * row[3][j] for m, row in zip(mult, rows))
                              for j in range(len(brauer[2]))]
            has_dimension, brauer_types_list = brauer_types(
                orders, fixed_total, multiplicities, brauer)
            if not has_dimension:
                counters["fails_brauer_dimension"] += 1
                continue
            if not brauer_types_list:
                counters["fails_brauer_fixed_ranks"] += 1
                continue
        counters["survives"] += 1
        survivors.append(dict(components=components, fixed=fixed_total,
                              quotients=brauer_types_list))
    print(name, table, "order", group_order, "Brauer table", bool(brauer), dict(counters))
    return dict(name=name, table=table, order=group_order, counts=dict(counters),
                columns=orders, survivors=survivors, brauer_available=bool(brauer))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("tables", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    data = [screen(group) for group in parse_groups(args.tables)]
    args.output.write_text(json.dumps(data, separators=(",", ":")) + "\n")
