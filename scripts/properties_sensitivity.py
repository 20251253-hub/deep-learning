"""Count hypothetical ADMET flag exclusions; original screening tables remain unchanged."""
import csv
from pathlib import Path


EXP = Path(__file__).resolve().parents[1] / "experiment"


def flag(value):
    return {"1": True, "0": False, "true": True, "false": False}[value.strip().lower()]


def counts(cohort, source, *, eligible_only):
    with (EXP / source).open(encoding="utf-8-sig", newline="") as handle:
        rows = list(csv.DictReader(handle))
    if eligible_only:
        rows = [r for r in rows if flag(r["property_pass"])]
    assert len(rows) == len({r["id"] for r in rows})
    herg, low_hia = set(), set()
    for row in rows:
        assert flag(row["property_pass"])
        h, a = float(row["hERG"]), float(row["HIA_Hou"])
        assert 0 <= h <= 1 and 0 <= a <= 1
        assert (h >= 0.5) == flag(row["herg_risk_flag"])
        assert (a < 0.5) == flag(row["low_absorption_flag"])
        if h >= 0.5:
            herg.add(row["id"])
        if a < 0.5:
            low_hia.add(row["id"])
    scenarios = [
        ("reference", "No additional flag restriction", set()),
        ("hERG", "hERG >= 0.5", herg),
        ("low_HIA", "HIA_Hou < 0.5", low_hia),
        ("either_flag", "hERG >= 0.5 OR HIA_Hou < 0.5", herg | low_hia),
        ("both_flags", "hERG >= 0.5 AND HIA_Hou < 0.5", herg & low_hia),
    ]
    assert len(herg | low_hia) == len(herg) + len(low_hia) - len(herg & low_hia)
    return [(cohort, source, len(rows), name, criterion, len(excluded), len(rows) - len(excluded))
            for name, criterion, excluded in scenarios]


def main():
    results = counts("primary_property_eligible", "properties/decisions.csv", eligible_only=True)
    for cohort, source, eligible_only in [
        ("primary_pilot", "selection/pilot.csv", False),
        ("primary_finalists", "selection/finalists.csv", False),
        ("expansion_property_eligible", "expansion/predictions.csv", True),
        ("expansion_proposed_batch", "expansion/proposed_batch.csv", False),
    ]:
        if (EXP / source).is_file():
            results.extend(counts(cohort, source, eligible_only=eligible_only))
    dest = EXP / "properties/admet_sensitivity.csv"
    temp = dest.with_suffix(".tmp")
    with temp.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle)
        writer.writerow(["cohort", "source_under_experiment", "denominator", "scenario",
                         "hypothetical_exclude_if", "n_flagged", "n_remaining"])
        writer.writerows(results)
    temp.replace(dest)


if __name__ == "__main__":
    main()
