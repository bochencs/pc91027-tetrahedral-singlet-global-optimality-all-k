"""Check conditional-pair coefficients independently on the whole site space."""
from fractions import Fraction
from itertools import product
from pathlib import Path
import gzip
import json
import runpy

source = Path(__file__).resolve().parent
with gzip.open(source / "certificate.json.gz", "rt") as stream:
    data = json.load(stream)
assert data["scale"] == 10**20
assert {tuple(key) for key, *_ in data["blocks"]} == {
    (k, t, sign) for k in range(3) for t, sign in ((0, 1), (1, 1), (2, 1), (2, -1))
}
assert len(data["blocks"]) == 12
for (rank, t, sign), rows, lift, packed in data["blocks"]:
    assert all(type(x) is int for x in packed)
    assert all(type(x) is int for row in lift for x in row)
    for graph, marks in rows:
        assert len(marks) == rank
        assert all(len(edge) == 2 for edge in graph)
        assert all(type(x) is int and x >= 0 for edge in graph + [marks] for x in edge)
for weight, graph, left, right in data["rank"]:
    assert len(left) == len(right) == 4 and type(weight) is int
    assert all(type(x) is int and x >= 0 for edge in graph + [left, right] for x in edge)
for weight, a, b, graph in data["stat"]:
    assert type(weight) is int
    assert all(type(x) is int and x >= 0 for edge in graph + [[a, b]] for x in edge)
print("Integer data and label ranges checked.")
n = 12
pair_rules = runpy.run_path(str(source / "check.py"))["pair_rules"]
for sign in (-1, 1):
    from_rules = {}
    for left, right, coeff in pair_rules(2, sign):
        indices = left + right
        count = max(indices) + 1
        mass = coeff / n**count
        for labels in product(range(n), repeat=count):
            key = tuple(labels[i] for i in indices)
            from_rules[key] = from_rules.get(key, 0) + mass

    for a, b in product(range(n), repeat=2):
        # Project the matrix unit onto exchange parity and subtract a row potential.
        row = [Fraction(0)] * n
        if a != b:
            row[a] = Fraction(1, 2)
            row[b] = Fraction(sign, 2)
        if sign == 1:
            potential_sum = sum(row) / (2 * (n - 1))
            potentials = [(r - potential_sum) / (n - 2) for r in row]
        else:
            potentials = [r / n for r in row]
        for i, j in product(range(n), repeat=2):
            value = 0
            if i != j:
                raw = int((i, j) == (a, b)) + sign * int((j, i) == (a, b))
                value = Fraction(raw, 2) - potentials[i] - sign * potentials[j]
            actual = from_rules.get((a, b, i, j), 0) * n * (n - 1)
            assert actual == value, (a, b, i, j, actual, value)
    print("Projection sign", sign, "checked all", n**4, "coefficients.")
