import csv
import gzip
from pathlib import Path


DATA = Path(__file__).resolve().parents[2] / "data"


def unique_keys(filename, column, polynomial, count):
    keys = set()
    polynomials = set()
    with gzip.open(DATA / "f2" / filename, "rt", encoding="ascii", newline="") as source:
        for row in csv.DictReader(source):
            key = row[column]
            assert key not in keys, (filename, "duplicate", key)
            keys.add(key)
            assert row[polynomial] not in polynomials, (filename, "duplicate polynomial", key)
            polynomials.add(row[polynomial])
    assert len(keys) == count, (filename, len(keys), count)
    return keys


def test_f2_census_tables():
    l_keys = unique_keys("l-polynomials.csv.gz", "L_function_id", "L_function", 180275)
    p2_keys = unique_keys("p2-polynomials.csv.gz", "P2_id", "P2", 145986)
    keys = set()
    with gzip.open(DATA / "f2/fibrations.csv.gz", "rt", encoding="ascii", newline="") as source:
        for row in csv.DictReader(source):
            key = int(row["key"])
            assert key not in keys, ("duplicate fibration", key)
            keys.add(key)
            assert row["L_function_id"] in l_keys, (key, "unresolved L_function_id")
            assert row["P2_id"] in p2_keys, (key, "unresolved P2_id")
    assert len(keys) == 1397598, len(keys)


if __name__ == "__main__":
    test_f2_census_tables()
