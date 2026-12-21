"""Join the original metric rows to their stable manuscript identifiers."""
import argparse
import csv
from pathlib import Path

ROOT = Path(__file__).resolve().parent


def read(name):
    with (ROOT / name).open(encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f))


def build():
    index = read("row_index.csv")
    values = read("ablations.csv")
    if len(index) != 227 or len(values) != 227:
        raise ValueError("Expected 227 metric rows in each source")
    merged = []
    for n, (row, scores) in enumerate(zip(index, values), 1):
        if row["row_label"] != f"R{n}" or row["edition"] != scores["BraTS"]:
            raise ValueError(f"Check the row or edition at R{n}")
        for col in ("source", "table", "reference", "variant", "metric"):
            if row[col] != scores[col]:
                raise ValueError(f"Mismatch in {col} at R{n}")
        merged.append({**row, **{k: v for k, v in scores.items() if k != "BraTS"}})
    if len({r["comparison"] for r in merged}) != 223:
        raise ValueError("Unexpected comparison count")
    return merged


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    data = build()
    if args.check:
        if data != read("extraction.csv"):
            raise ValueError("The archived crosswalk differs from the input rows")
    else:
        with (ROOT / "extraction.csv").open("w", encoding="utf-8", newline="") as f:
            writer = csv.DictWriter(f, fieldnames=data[0], lineterminator="\n")
            writer.writeheader()
            writer.writerows(data)
    print("227 metric rows, 223 comparisons, 50 initial reports")
