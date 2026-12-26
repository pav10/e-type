"""Check that all twelve extension characters restrict to excluded base cases."""

from collections import Counter

from verify8 import base, ext, restrict


# mixed-k0.md and k2.md prove the obstructions for these five vectors.
excluded = {
    (0, 3, 3, 0, 0),
    (0, 6, 2, 0, 0),
    (0, 2, 0, 2, 2),
    (2, 1, 1, 0, 2),
    (2, 4, 0, 0, 2),
}
assert excluded == {m for m in base if sum(n != 0 for n in m) > 1}
counts = Counter(map(restrict, ext))
assert counts == {(0, 2, 0, 2, 2): 4, (2, 1, 1, 0, 2): 2, (2, 4, 0, 0, 2): 6}
assert set(counts) <= excluded
for target, count in sorted(counts.items()):
    print(count, "extension cases restrict to", target)
print("All twelve extension cases are excluded by restriction.")
