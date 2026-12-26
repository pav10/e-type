"""Optional cross-check of the saved witnesses in the full rank-84 Grams."""

import json
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parent


def verify_172():
    sys.path.insert(0, str(ROOT / "conductor172"))
    import generate172 as model

    model.gens = list(model.generators())
    basis = model.E
    for k in range(max(model.REPS) + 1):
        if k:
            basis = model.step(basis)
        if k not in model.REPS:
            continue
        ideal_basis = (model.E - model.X)**-10 * basis
        form = model.gram(ideal_basis, model.A)
        assert form.qfsign() == [84, 0] and form.denominator() == 1
        assert form.matdet() == 3**42 and all(form[i, i] % 2 == 0 for i in range(84))
        assert (3 * form**-1).denominator() == 1
        left, right = json.loads((ROOT / "conductor172" / f"w172-{k}.json").read_text())
        vector = basis**-1 * model.p.Col(left + right) / model.PRIME**k
        norm = model.p.Vec(vector) * form * vector
        assert vector.denominator() == 1 and norm == {0: 12, 1: 14, 3: 14, 7: 12}[k]
        print("172", k, "rank-84 witness", int(norm), flush=True)


def verify_129():
    sys.path.insert(0, str(ROOT / "conductor129"))
    from model129 import matrix, model, p

    half = 42
    multiply_sqrt_minus_three = matrix([
        [(1 if i < half else 2) if j == i % half else
         (-2 if i < half else -1) if j == i % half + half else 0
         for j in range(2 * half)]
        for i in range(2 * half)
    ])
    assert multiply_sqrt_minus_three**2 == -3 * p.matid(84)
    entries = json.loads((ROOT / "conductor129" / "cert129.json").read_text())["witnesses"]
    for entry in entries:
        a, b = entry["a"], entry["b"]
        basis, form = model(a, b)
        action = basis**-1 * multiply_sqrt_minus_three * basis
        assert action.denominator() == 1
        assert action.mattranspose() * form * action == 3 * form
        isometry = action * form**-1
        assert isometry.denominator() == 1 and abs(isometry.matdet()) == 1
        assert isometry.mattranspose() * form * isometry == 3 * form**-1
        vector = basis**-1 * p.Col(entry["numerator"])
        norm = p.Vec(vector) * form * vector
        assert vector.denominator() == 1 and norm == entry["norm"] < 16
        print("129", a, b, "rank-84 witness", int(norm), flush=True)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    verify_172()
    verify_129()
