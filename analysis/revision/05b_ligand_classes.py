"""Distances of the template-derived ligands from the protein, by ligand class
(Supplementary Note SN4.5 and the Discussion).

Reads ligand_placement.tsv written by 05_ligand_placement.py and writes
ligand_placement_byclass.json to the same folder (HANSEN_OUT). Each ligand copy is
classed as
  - a metal or monatomic ion: a single heavy atom, or a component in METAL;
  - a small inorganic ion: a component in INORGANIC;
  - an organic ligand: everything else.
The host chain is the chain the ligand occupies; host distances are the closest
heavy-atom distance from the ligand to that chain. Construction (co-folded or
superposed) is the database label, as in Supplementary Table S2.

Requires Python 3.10 or later (standard library only).
"""
import csv, json, os, statistics

OUT = os.environ.get("HANSEN_OUT", "revision-analysis")
METAL = {"MG", "ZN", "CL", "IOD", "CU", "CU1", "MN", "NA", "K", "CA", "CD", "FE", "FE2", "CO",
         "CS", "LA", "AU", "HG", "SM", "NI", "BR", "UNX"}
INORGANIC = {"SO4", "PO4", "FES", "SF4", "BCT", "CO3", "NO3", "SO3", "PER", "PEO", "POP",
             "SBO", "VN3"}
CLASSES = ("organic ligand", "metal or monatomic ion", "small inorganic ion")


def kind(row):
    if row["n_atoms"] == "1" or row["ligand"] in METAL:
        return "metal or monatomic ion"
    return "small inorganic ion" if row["ligand"] in INORGANIC else "organic ligand"


def num(x):
    try:
        return float(x)
    except (TypeError, ValueError):
        return None


def pct(values, cut):
    return round(100.0 * sum(v < cut for v in values) / len(values), 1) if values else None


def med(values):
    return round(statistics.median(values), 2) if values else None


def main():
    rows = list(csv.DictReader(open(os.path.join(OUT, "ligand_placement.tsv")), delimiter="\t"))
    result = {}
    for k in CLASSES:
        rs = [r for r in rows if kind(r) == k]
        host = [(num(r["min_distance_host_chain"]), r["construction"]) for r in rs
                if r["host_chain"] not in ("", "None") and num(r["min_distance_host_chain"]) is not None]
        h = [d for d, _ in host]
        anyd = [num(r["min_distance"]) for r in rs if num(r["min_distance"]) is not None]
        by = {}
        for c in ("cofolded", "superposed"):
            v = [d for d, cc in host if cc == c]
            by[c] = {"n": len(v), "median": med(v), "pct_below_2_2": pct(v, 2.2)}
        result[k] = {
            "n": len(rs), "n_host": len(h), "host_median": med(h),
            "host_pct_below_2_2": pct(h, 2.2), "host_pct_below_3_0": pct(h, 3.0),
            "host_n_below_2_2": sum(d < 2.2 for d in h),
            "any_median": med(anyd), "any_pct_below_2_2": pct(anyd, 2.2),
            "by_construction": by,
        }
    with open(os.path.join(OUT, "ligand_placement_byclass.json"), "w") as fh:
        json.dump(result, fh, indent=2)
    for k, v in result.items():
        print("%-24s n %5d  host %5d  median %.2f  <2.2 Å %.1f%%  <3.0 Å %.1f%%" % (
            k, v["n"], v["n_host"], v["host_median"], v["host_pct_below_2_2"], v["host_pct_below_3_0"]))


if __name__ == "__main__":
    main()
