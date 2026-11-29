"""Agreement among the four predictors (Fig. S10, Table S34).

The published flag uses the highest pairwise TM-score among the four predictors, which is
an optimistic summary. Here every pairwise TM-score is recomputed for each protein so that
the best, median and lowest pairwise agreement can be reported, and a conservative flag
based on the lowest pairwise value can be compared with the published one.

Requires Python 3.10 or later with numpy. Paths are set with HANSEN_ROOT, HANSEN_DB and
HANSEN_OUT (see README.md).
"""
import os, sys, json, sqlite3, itertools, collections
import numpy as np

ROOT = os.environ.get("HANSEN_ROOT", "/data/new-hansen")  # folder that holds static/ (the extracted data archive)
DB = os.environ.get("HANSEN_DB", os.path.join(ROOT, "protein_characteristics.db"))
STATIC = os.path.join(ROOT, "static")
OUT = os.environ.get("HANSEN_OUT", "revision-analysis")
os.makedirs(OUT, exist_ok=True)

MAX_SEEDS = 24
MAX_ITER = 12

AA3 = {"ALA", "ARG", "ASN", "ASP", "CYS", "GLN", "GLU", "GLY", "HIS", "ILE", "LEU", "LYS",
       "MET", "PHE", "PRO", "SER", "THR", "TRP", "TYR", "VAL", "MSE"}


def ca_coords(path):
    """residue index -> Calpha coordinate, first chain, model 1."""
    out = {}
    first = None
    with open(path, "r", errors="replace") as fh:
        lines = fh.readlines()
    i, n = 0, len(lines)
    while i < n:
        if lines[i].startswith("loop_"):
            j = i + 1
            cols = []
            while j < n and lines[j].lstrip().startswith("_atom_site."):
                cols.append(lines[j].strip()); j += 1
            if cols:
                idx = {c: k for k, c in enumerate(cols)}
                if "_atom_site.label_atom_id" in idx:
                    ia = idx["_atom_site.label_atom_id"]
                    ic = idx["_atom_site.label_comp_id"]
                    isq = idx["_atom_site.label_seq_id"]
                    ich = idx["_atom_site.label_asym_id"]
                    ix, iy, iz = (idx["_atom_site.Cartn_x"], idx["_atom_site.Cartn_y"],
                                  idx["_atom_site.Cartn_z"])
                    imod = idx.get("_atom_site.pdbx_PDB_model_num")
                    while j < n and not lines[j].startswith("#") and not lines[j].startswith("_"):
                        f = lines[j].split()
                        if len(f) < len(cols):
                            j += 1; continue
                        if imod is not None and f[imod] not in (".", "?", "1"):
                            j += 1; continue
                        if f[ia].strip('"') != "CA" or f[ic] not in AA3:
                            j += 1; continue
                        if first is None:
                            first = f[ich]
                        if f[ich] != first:
                            j += 1; continue
                        try:
                            k = int(f[isq]); out[k] = (float(f[ix]), float(f[iy]), float(f[iz]))
                        except ValueError:
                            pass
                        j += 1
            i = j
        else:
            i += 1
    return out


def kabsch_apply(P, Q, X):
    pc, qc = P.mean(0), Q.mean(0)
    H = (P - pc).T @ (Q - qc)
    U, S, Vt = np.linalg.svd(H)
    d = np.sign(np.linalg.det(Vt.T @ U.T))
    R = Vt.T @ np.diag([1.0, 1.0, d]) @ U.T
    return (R @ (X - pc).T).T + qc


def tm_score(A, B):
    """TM-score of A onto B (both N x 3, one-to-one correspondence), normalised by N."""
    L = len(A)
    if L < 4:
        return float("nan")
    d0 = 1.24 * (L - 15) ** (1.0 / 3.0) - 1.8 if L > 15 else 0.5
    d0 = max(d0, 0.5)
    best = 0.0
    seeds = []
    ln = L
    while ln >= 4 and len(seeds) < MAX_SEEDS:
        step = max(1, ln)                      # non-overlapping windows
        for s in range(0, max(1, L - ln + 1), step):
            seeds.append((s, min(L, s + ln)))
            if len(seeds) >= MAX_SEEDS:
                break
        if ln <= 4:
            break
        ln = max(4, ln // 2)
    for s, e in seeds:
        sel = np.arange(s, e)
        for _ in range(MAX_ITER):
            if len(sel) < 4:
                break
            Am = kabsch_apply(A[sel], B[sel], A)
            d = np.sqrt(((Am - B) ** 2).sum(1))
            tm = float((1.0 / (1.0 + (d / d0) ** 2)).sum() / L)
            if tm > best:
                best = tm
            cut = d0 + 1.0
            new = np.where(d < cut)[0]
            k = 0
            while len(new) < 4 and k < 10:
                cut += 0.5
                new = np.where(d < cut)[0]
                k += 1
            if len(new) == len(sel) and np.array_equal(new, sel):
                break
            sel = new
    return best


def main():
    con = sqlite3.connect("file:%s?mode=ro" % DB, uri=True)
    models = collections.defaultdict(dict)
    for ml, mk, path in con.execute(
            "select ml_id, method_key, path from protein_structure_models where assembly_type='monomer'"):
        models[ml][mk] = os.path.join(STATIC, path)
    tiers = {ml: (t, c) for ml, t, c in con.execute(
        "select ml_id, priority_tier, proteomelm_leprae_class from hansen_essentiality_predictions")}

    rows = []
    pairrows = []
    mls = sorted(models)
    for nth, ml in enumerate(mls):
        coords = {}
        for mk, p in models[ml].items():
            if not os.path.exists(p):
                continue
            c = ca_coords(p)
            if len(c) >= 10:
                coords[mk] = c
        if len(coords) < 2:
            continue
        tms = {}
        for a, b in itertools.combinations(sorted(coords), 2):
            common = sorted(set(coords[a]) & set(coords[b]))
            if len(common) < 10:
                continue
            A = np.array([coords[a][k] for k in common])
            B = np.array([coords[b][k] for k in common])
            t = max(tm_score(A, B), tm_score(B, A))
            tms[(a, b)] = t
            pairrows.append(dict(ml_id=ml, method_a=a, method_b=b, n_residues=len(common),
                                 tm=round(t, 4)))
        if not tms:
            continue
        v = np.array(list(tms.values()))
        t, c = tiers.get(ml, ("not ranked", ""))
        rows.append(dict(ml_id=ml, n_methods=len(coords), n_pairs=len(v),
                         tm_best=round(float(v.max()), 4),
                         tm_median=round(float(np.median(v)), 4),
                         tm_min=round(float(v.min()), 4),
                         priority_tier=t, essentiality_class=c))
        if (nth + 1) % 100 == 0:
            print("...", nth + 1, "/", len(mls), file=sys.stderr, flush=True)

    with open(os.path.join(OUT, "agreement_per_protein.tsv"), "w") as fh:
        hdr = ["ml_id", "n_methods", "n_pairs", "tm_best", "tm_median", "tm_min",
               "priority_tier", "essentiality_class"]
        fh.write("\t".join(hdr) + "\n")
        for r in rows:
            fh.write("\t".join(str(r[h]) for h in hdr) + "\n")
    with open(os.path.join(OUT, "agreement_pairs.tsv"), "w") as fh:
        hdr = ["ml_id", "method_a", "method_b", "n_residues", "tm"]
        fh.write("\t".join(hdr) + "\n")
        for r in pairrows:
            fh.write("\t".join(str(r[h]) for h in hdr) + "\n")

    best = np.array([r["tm_best"] for r in rows])
    med = np.array([r["tm_median"] for r in rows])
    mn = np.array([r["tm_min"] for r in rows])
    summ = dict(n_proteins=len(rows), n_pairs=len(pairrows),
                best=dict(median=round(float(np.median(best)), 4),
                          frac_ge_0_5=round(float((best >= 0.5).mean()), 4),
                          n_below_0_5=int((best < 0.5).sum())),
                median_pair=dict(median=round(float(np.median(med)), 4),
                                 frac_ge_0_5=round(float((med >= 0.5).mean()), 4),
                                 n_below_0_5=int((med < 0.5).sum())),
                lowest_pair=dict(median=round(float(np.median(mn)), 4),
                                 frac_ge_0_5=round(float((mn >= 0.5).mean()), 4),
                                 n_below_0_5=int((mn < 0.5).sum())),
                n_flag_changes_best_to_lowest=int(((best >= 0.5) & (mn < 0.5)).sum()))
    bymethod = collections.defaultdict(list)
    for r in pairrows:
        bymethod[(r["method_a"], r["method_b"])].append(r["tm"])
    summ["mean_tm_by_method_pair"] = {("%s vs %s" % k): dict(
        n=len(v), mean=round(float(np.mean(v)), 4), median=round(float(np.median(v)), 4))
        for k, v in sorted(bymethod.items())}
    bytier = collections.defaultdict(list)
    for r in rows:
        bytier[r["priority_tier"]].append(r["tm_min"])
    summ["lowest_pair_by_tier"] = {k: dict(n=len(v), median=round(float(np.median(v)), 4),
                                           frac_ge_0_5=round(float((np.array(v) >= 0.5).mean()), 4))
                                   for k, v in bytier.items()}
    json.dump(summ, open(os.path.join(OUT, "agreement_summary.json"), "w"), indent=2)
    print(json.dumps(summ, indent=2))


if __name__ == "__main__":
    main()
