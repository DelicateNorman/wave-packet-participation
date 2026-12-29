from copy import deepcopy
from pathlib import Path
import json
from verify import verify


def test():
    clean = json.loads(Path("values.json").read_text())
    n = 0

    def reject(bad):
        nonlocal n
        try:
            verify(bad)
        except ValueError:
            n += 1
        else:
            raise AssertionError("accepted invalid input")

    for k, rows in clean.items():
        for j, (a, b) in enumerate(rows):
            for bad in (
                [b, a],
                [a, a],
                [a, "NaN"],
                [True, b],
                ["0.200000000000", "0.200000000001"],
                ["0.000001000000", "0.900000000000"],
                [b, f"{float(b) + 1e-11:.12f}"],
            ):
                v = deepcopy(clean)
                v[k][j] = bad
                reject(v)
    for bad in (
        None,
        [],
        {},
        dict(clean, invalid=[]),
        dict(clean, endpoint=clean["trial"]),
    ):
        reject(bad)
    print("Rejected invalid inputs", n)


if __name__ == "__main__":
    test()
