"""Count compounds with a paired interval above zero in two independent studies."""
from collections import defaultdict
from pathlib import Path
import csv

def main():
    studies = defaultdict(lambda: defaultdict(set))
    gains = defaultdict(lambda: defaultdict(set))
    path = Path(__file__).parent / "data" / "S3a.csv"
    with path.open(encoding="utf-8-sig", newline="") as stream:
        for row in csv.DictReader(stream):
            if row["training"] != "solid" or row["eligible"].lower() != "true":
                continue
            method, compound, study = row["method"], row["cid"], row["study"]
            studies[method][compound].add(study)
            if float(row["delta_lo"]) > 0:
                gains[method][compound].add(study)
    for method in sorted(studies):
        eligible = [cid for cid, cohorts in studies[method].items() if len(cohorts) >= 2]
        count = sum(len(gains[method][cid]) >= 2 for cid in eligible)
        print(f"{method}: {count}/{len(eligible)} compounds")

if __name__ == "__main__":
    main()
