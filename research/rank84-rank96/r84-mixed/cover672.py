"""Verify the Brauer table input to the order-672 obstruction."""

from pathlib import Path

from screen import parse_groups, partitions


def verify():
    data = Path(__file__).with_name("core-tables.log")
    _, name, order, orders, sizes, _, brauer = next(
        group for group in parse_groups(data) if group[1] == "2.L3(2).2")
    assert name == "2.L3(2).2" and order == 672
    centers = [j for j, (o, s) in enumerate(zip(orders, sizes)) if o == 2 and s == 1]
    assert len(centers) == 1
    index = [i for i, o in enumerate(orders) if o % 3 != 0].index(centers[0])
    _, frobenius, dual, signs, fixed = brauer
    negative = {i for i, ranks in enumerate(fixed) if ranks[index] == 0}
    assert all(ranks[index] == ranks[0] for i, ranks in enumerate(fixed) if i not in negative)
    types = []
    for part in partitions(frobenius, dual):
        if not negative.intersection(part):
            continue
        assert set(part) <= negative and all(signs[i] == -1 and dual[i] == i + 1 for i in part)
        types.append(sorted(fixed[i][0] for i in part))
    assert sorted(types) == [[6, 6, 6, 6], [8]]

    increments = [2 * sum(part) for part in types]
    assert sorted(increments) == [16, 48]
    half_dimensions = {j * 16 for j in range(3)}
    allowed_total = {84, 36, 48} | set(range(38, 47))
    possible = {a + b for a in half_dimensions for b in half_dimensions} & allowed_total
    assert possible == {48}
    assert 42 - 18 not in half_dimensions
    print(name, "negative Brauer orbit degrees:", types)
    print("Faithful action excluded by the two orthogonal 42-dimensional factors.")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    verify()
