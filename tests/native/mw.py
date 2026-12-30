import ast
from fractions import Fraction
import sys
import gzip
import json
from pathlib import Path
import subprocess

ROOT = Path(__file__).resolve().parents[2]
BINARY = ROOT / "build/native/census-native"


def test_published_bases():
    keys = {4194954, 4260000, 4260002}
    rows = {}
    for path in sorted((ROOT / "data/f2").glob("mw-[0-9][0-9].jsonl.gz")):
        with gzip.open(path, "rt", encoding="ascii") as source:
            for line in source:
                row = json.loads(line)
                if row["key"] in keys:
                    rows[row["key"]] = row
                if len(rows) == len(keys):
                    break
        if len(rows) == len(keys):
            break
    assert rows.keys() == keys
    request = "".join(f"2 {key} {9 if key == 4260002 else 1}\n" for key in sorted(keys))
    run = subprocess.run([BINARY, "mw"], input=request, capture_output=True, text=True)
    assert run.returncode == 0, run.stderr
    results = [json.loads(line) for line in run.stdout.splitlines()]
    assert len(results) == len(keys)
    for result in results:
        row = rows[result["key"]]
        assert all(point in result["sections"] for point in row["basis"]), result
        assert len(result["basis"]) == len(row["basis"]), result
        assert result["determinant"] == {4194954: "18", 4260000: "6", 4260002: "22"}[result["key"]], result
        assert result["certified"], result
    for request in ("2 4194954 20\n", "3 951893735796 7\n", "2 0 1\n"):
        run = subprocess.run([BINARY, "mw"], input=request, capture_output=True, text=True)
        assert run.returncode != 0, request


def test_independent_sections(reference):
    for line in Path(reference).read_text().splitlines():
        if not line:
            continue
        q, key, bound, encoded, heights, entries = line.split("|")
        points = [tuple(map(str, p)) for p in ast.literal_eval(encoded)]
        values = [Fraction(h) for h in heights.split(",")]
        pairing = [Fraction(h) for h in entries.split(",")]
        run = subprocess.run([BINARY, "mw"], input=f"{q} {key} {bound}\n", capture_output=True, text=True)
        assert run.returncode == 0, run.stderr
        result = json.loads(run.stdout)
        actual = [tuple(p) for p in result["sections"]]
        assert len(actual) == len(set(actual)) and set(actual) == set(points), result
        indices = [points.index(tuple(p)) for p in result["basis"]]
        for i, index in enumerate(indices):
            assert Fraction(result["gram"][i][i]) == values[index]
            for j, other in enumerate(indices):
                assert Fraction(result["gram"][i][j]) == pairing[index*len(points)+other]


if __name__ == "__main__":
    test_published_bases()
    if len(sys.argv) > 1:
        test_independent_sections(sys.argv[1])
