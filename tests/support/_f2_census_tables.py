import ast
import csv
import gzip
import json
import runpy
from fractions import Fraction
from itertools import zip_longest
from math import isqrt, prod
from pathlib import Path


DATA = Path(__file__).resolve().parents[2] / "data"


def mw_rows():
    for path in sorted((DATA / "f2").glob("mw-[0-9][0-9].jsonl.gz")):
        assert path.stat().st_size < 45000000, path.name
        with gzip.open(path, "rt", encoding="ascii") as source:
            yield from map(json.loads, source)


def unique_rows(filename, column, polynomial, count):
    keys = {}
    polynomials = set()
    with gzip.open(DATA / "f2" / filename, "rt", encoding="ascii", newline="") as source:
        for row in csv.DictReader(source):
            key = row[column]
            assert key not in keys, (filename, "duplicate", key)
            keys[key] = row
            assert row[polynomial] not in polynomials, (filename, "duplicate polynomial", key)
            polynomials.add(row[polynomial])
    assert len(keys) == count, (filename, len(keys), count)
    return keys


def check_readme_basis_count(certified):
    readme = DATA / "README.md"
    code = readme.read_text(encoding="ascii").split("<<'PY' | magma -bn\n", 1)[1].split("\nPY\n", 1)[0]
    assertion = next(node for node in ast.parse(code).body if isinstance(node, ast.Assert))
    exec(compile(ast.Module(body=[assertion], type_ignores=[]), str(readme), "exec"),
         {"count": certified, "key": None})


def test_f2_census_tables():
    l_rows = unique_rows("l-polynomials.csv.gz", "L_function_id", "L_function", 180275)
    l_keys = set(l_rows)
    open_rows = {}
    p2_rows = unique_rows("p2-polynomials.csv.gz", "P2_id", "P2", 145988)
    keys = set()
    certified = 0
    exclusions = 0
    open_splits = 0
    with (gzip.open(DATA / "f2/fibrations.csv.gz", "rt", encoding="ascii", newline="") as source,
          gzip.open(DATA / "f2/arithmetic.csv.gz", "rt", encoding="ascii", newline="") as arithmetic):
        for row, values, mw in zip_longest(csv.DictReader(source), csv.DictReader(arithmetic), mw_rows()):
            assert row is not None and values is not None and mw is not None, "table row count"
            assert row["key"] == values["key"], "arithmetic key order"
            assert int(row["key"]) == mw["key"], "Mordell-Weil key order"
            assert mw["basis_status"] in ("certified", "open"), mw["key"]
            if mw["basis_status"] == "certified":
                assert "kind" not in mw, mw["key"]
                certified += 1
                n = len(mw["basis"])
                assert len(mw["gram_upper"]) == n*(n+1)//2, mw["key"]
                assert values["regulator"] and mw["certification_method"], mw["key"]
                if n == 0:
                    assert mw["search_bound"] is None, mw["key"]
            else:
                assert mw["basis"] is mw["gram_upper"] is mw["certification_method"] is None, mw["key"]
                open_rows[mw["key"]] = (values, int(l_rows[row["L_function_id"]]["analytic_rank"]),
                                        int(p2_rows[row["P2_id"]]["br_disc"]))
            if "kind" in mw:
                assert mw["kind"] == "decided-by-exclusion-generator-open", mw["key"]
                assert mw["basis_status"] == "open" and values["sha_order"], mw["key"]
                assert values["split_method"] in (
                    "rank-one-exclusion-generator-open-v1",
                    "ordinary-conic-exclusion-generator-open-v1",
                ), mw["key"]
                exclusions += 1
            product = Fraction(values["sha_reg"])
            candidates = [int(n) for n in values["sha_candidates"].split()]
            assert product > 0 and candidates, row["key"]
            assert candidates == sorted(set(candidates)), row["key"]
            assert all(n > 0 and isqrt(n)**2 == n for n in candidates), row["key"]
            assert bool(values["sha_order"]) == bool(values["regulator"]) == bool(values["split_method"]), row["key"]
            assert bool(values["sha_order"]) == (len(candidates) == 1), row["key"]
            open_splits += not values["sha_order"]
            if values["sha_order"]:
                order = int(values["sha_order"])
                assert candidates == [order], row["key"]
                assert order * Fraction(values["regulator"]) == product, row["key"]
            dimensions = [int(d) for d in values["sha2_dimensions"].split()]
            assert values["sha2_status"] in ("", "exact", "not_applicable"), row["key"]
            assert (values["sha2_status"] == "exact") == bool(dimensions), row["key"]
            assert (values["sha2_status"] == "not_applicable") == (row["a1"] == "0"), row["key"]
            if row["key"] == "1073743535":
                assert tuple(values[n] for n in ("split_method", "sha2_status", "sha2_dimensions",
                                                "selmer_f", "selmer_v", "pairing_defect")) == (
                    "sha2_bound", "exact", "0", "2", "0", ""), row["key"]
            if values["sha2_status"] == "exact":
                assert len(dimensions) == 1, row["key"]
            if dimensions:
                assert dimensions == sorted(set(dimensions)), row["key"]
                assert all(d >= 0 and d % 2 == 0 for d in dimensions), row["key"]
                assert all(any(n % 2 == 1 if d == 0 else n % (2**d) == 0
                               for d in dimensions) for n in candidates), row["key"]
            key = int(row["key"])
            assert key not in keys, ("duplicate fibration", key)
            keys.add(key)
            assert row["L_function_id"] in l_keys, (key, "unresolved L_function_id")
            assert row["P2_id"] in p2_rows, (key, "unresolved P2_id")
    companions = runpy.run_path(str(Path(__file__).with_name("_f2_companion_tables.py")))
    identities = {}
    companions["test_mw_lattices"](open_rows, identities)
    companions["test_sha_candidates"](open_rows, identities)
    assert len(keys) == 1397598, len(keys)
    assert certified == 1372241, certified
    check_readme_basis_count(certified)
    assert exclusions == 893, exclusions
    assert open_splits == 0, open_splits
    with gzip.open(DATA / "f2/quasi-elliptic.jsonl.gz", "rt", encoding="ascii") as source:
        quasi = [json.loads(line) for line in source]
    assert len(quasi) == len({r["key"] for r in quasi}) == 680
    assert [r["key"] for r in quasi] == sorted(r["key"] for r in quasi)
    for row in quasi:
        assert row["key"] not in keys and str(row["P2_ref"]) in p2_rows, row["key"]
        p2 = p2_rows[str(row["P2_ref"])]
        assert row["rational_sections"] == prod(row["rational_section_group"]), row["key"]
        points = row["rational_points"]
        assert len(points) == len({tuple(point) for point in points}) == row["rational_sections"], row["key"]
        assert [] in points and all(not point or len(point) == 4 for point in points), row["key"]
        assert all(code.isdecimal() for point in points for code in point), row["key"]
        assert all(int(point[1]) and int(point[3]) for point in points if point), row["key"]
        assert row["geometric_ns_discriminant"] == -2**(2*row["artin_invariant"]), row["key"]
        assert row["brauer_order"] * abs(row["rational_ns_discriminant"]) == int(p2["br_disc"]), row["key"]
        assert p2["rho_geom"] == "22" and row["fibres"], row["key"]


if __name__ == "__main__":
    test_f2_census_tables()
