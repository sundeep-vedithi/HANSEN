"""Proportion and nature of poorly predicted regions across the M. leprae proteome
(Supplementary Note SN5, Fig. 8, Tables S31 and S32).

For every protein, read per-residue Calpha pLDDT from each method's monomer model,
quantify the low-confidence fraction, locate contiguous low-confidence segments and
classify each protein. Cross-tabulate against essentiality class and priority tier.

Requires Python 3.10 or later with numpy. Paths are set with HANSEN_ROOT, HANSEN_DB and
HANSEN_OUT (see README.md).
"""
import os, re, sqlite3, json, sys
import numpy as np

ROOT = os.environ.get("HANSEN_ROOT", "/data/new-hansen")  # folder that holds static/ (the extracted data archive)
DB = os.environ.get("HANSEN_DB", os.path.join(ROOT, "protein_characteristics.db"))
STATIC = os.path.join(ROOT, "static")
OUT = os.environ.get("HANSEN_OUT", "revision-analysis")
os.makedirs(OUT, exist_ok=True)

LOW = 70.0          # below this = not confident (standard AlphaFold band)
VERYLOW = 50.0      # below this = very low confidence
MINSEG = 20         # minimum length of a contiguous low-confidence segment to report
TERMINAL_WINDOW = 30  # a segment starting/ending within this of a terminus counts as terminal


def ca_plddt(path):
    """Return per-residue Calpha pLDDT in sequence order for model 1, chain A-equivalent."""
    vals = []
    seen = set()
    with open(path, "r", errors="replace") as fh:
        lines = fh.readlines()
    # locate the atom_site loop and its column order
    i = 0
    n = len(lines)
    while i < n:
        if lines[i].startswith("loop_"):
            j = i + 1
            cols = []
            while j < n and lines[j].lstrip().startswith("_atom_site."):
                cols.append(lines[j].strip())
                j += 1
            if cols:
                idx = {c: k for k, c in enumerate(cols)}
                need = ["_atom_site.label_atom_id", "_atom_site.B_iso_or_equiv",
                        "_atom_site.label_seq_id", "_atom_site.label_asym_id"]
                if all(x in idx for x in need):
                    ia = idx["_atom_site.label_atom_id"]
                    ib = idx["_atom_site.B_iso_or_equiv"]
                    isq = idx["_atom_site.label_seq_id"]
                    ich = idx["_atom_site.label_asym_id"]
                    imod = idx.get("_atom_site.pdbx_PDB_model_num")
                    first_chain = None
                    while j < n and not lines[j].startswith("#"):
                        f = lines[j].split()
                        if len(f) <= max(ia, ib, isq, ich):
                            j += 1
                            continue
                        if imod is not None and len(f) > imod and f[imod] not in ("1", "."):
                            j += 1
                            continue
                        if f[ia].strip('"') != "CA":
                            j += 1
                            continue
                        ch = f[ich]
                        if first_chain is None:
                            first_chain = ch
                        if ch != first_chain:
                            j += 1
                            continue
                        try:
                            seq = int(f[isq]); b = float(f[ib])
                        except ValueError:
                            j += 1
                            continue
                        if seq not in seen:
                            seen.add(seq)
                            vals.append((seq, b))
                        j += 1
                    break
            i = j
        else:
            i += 1
    vals.sort()
    return np.array([v for _, v in vals], dtype=float)


def segments(mask):
    """Yield (start, end) inclusive 0-based index pairs of True runs."""
    out = []
    s = None
    for k, v in enumerate(mask):
        if v and s is None:
            s = k
        elif not v and s is not None:
            out.append((s, k - 1)); s = None
    if s is not None:
        out.append((s, len(mask) - 1))
    return out


def classify(p):
    """Classify a protein from its per-residue pLDDT array."""
    L = len(p)
    low = p < LOW
    frac_low = float(low.mean())
    frac_verylow = float((p < VERYLOW).mean())
    segs = [(a, b) for a, b in segments(low) if b - a + 1 >= MINSEG]
    long_segs = []
    for a, b in segs:
        ln = b - a + 1
        n_term = a <= TERMINAL_WINDOW
        c_term = (L - 1 - b) <= TERMINAL_WINDOW
        if n_term and c_term and ln > 0.8 * L:
            kind = "whole chain"
        elif n_term or c_term:
            kind = "terminal"
        else:
            kind = "internal"
        long_segs.append({"start": a + 1, "end": b + 1, "length": ln, "kind": kind})
    kinds = {s["kind"] for s in long_segs}
    if frac_low >= 0.50:
        cls = "extensively low confidence"
    elif "internal" in kinds:
        cls = "internal low-confidence segment"
    elif kinds:
        cls = "terminal low-confidence segment only"
    elif frac_low > 0.10:
        cls = "scattered low confidence"
    else:
        cls = "confident throughout"
    longest_internal = max([s["length"] for s in long_segs if s["kind"] == "internal"], default=0)
    longest_terminal = max([s["length"] for s in long_segs if s["kind"] in ("terminal", "whole chain")], default=0)
    return dict(length=L, mean_plddt=float(p.mean()), frac_low=frac_low, frac_verylow=frac_verylow,
                n_long_segments=len(long_segs), longest_internal=longest_internal,
                longest_terminal=longest_terminal, classification=cls, segments=long_segs)


def main():
    con = sqlite3.connect("file:%s?mode=ro" % DB, uri=True)
    models = {}
    for ml, mk, path in con.execute(
            "select ml_id, method_key, path from protein_structure_models where assembly_type='monomer'"):
        models.setdefault(ml, {})[mk] = os.path.join(STATIC, path)

    ess = {}
    for ml, cls, prob, tier, tps in con.execute(
            "select ml_id, proteomelm_leprae_class, proteomelm_leprae_probability, priority_tier, target_priority_score "
            "from hansen_essentiality_predictions"):
        ess[ml] = (cls, prob, tier, tps)

    names = {}
    for ml, gene, prot in con.execute(
            "select ml_id, gene_names, protein_names from hansen_essentiality_predictions"):
        names[ml] = (gene or "", prot or "")

    rows = []
    perseg = []
    methods = ["af3", "chai", "boltz", "boltz2"]
    done = 0
    for ml in sorted(models):
        rec = {"ml_id": ml}
        gene, prot = names.get(ml, ("", ""))
        rec["gene"] = gene.split()[0] if gene else ""
        rec["protein"] = prot
        c, prob, tier, tps = ess.get(ml, ("", None, "", None))
        rec["essentiality_class"] = c or "not ranked"
        rec["essentiality_probability"] = prob
        rec["priority_tier"] = tier or "not ranked"
        rec["target_priority_score"] = tps
        per_method = {}
        for mk in methods:
            p = models[ml].get(mk)
            if not p or not os.path.exists(p):
                continue
            try:
                arr = ca_plddt(p)
            except Exception:
                continue
            if arr.size < 20:
                continue
            per_method[mk] = classify(arr)
        if not per_method:
            continue
        ref = per_method.get("af3") or per_method[sorted(per_method)[0]]
        refmk = "af3" if "af3" in per_method else sorted(per_method)[0]
        rec["reference_method"] = refmk
        for k in ("length", "mean_plddt", "frac_low", "frac_verylow", "n_long_segments",
                  "longest_internal", "longest_terminal", "classification"):
            rec[k] = ref[k]
        # agreement: fraction of methods that also call it low confidence
        rec["n_methods"] = len(per_method)
        rec["methods_agree_low"] = sum(1 for v in per_method.values() if v["frac_low"] >= 0.5)
        rec["methods_agree_internal"] = sum(1 for v in per_method.values() if v["longest_internal"] >= MINSEG)
        rec["mean_plddt_all_methods"] = float(np.mean([v["mean_plddt"] for v in per_method.values()]))
        rec["frac_low_all_methods"] = float(np.mean([v["frac_low"] for v in per_method.values()]))
        rows.append(rec)
        for s in ref["segments"]:
            perseg.append({"ml_id": ml, "gene": rec["gene"], "method": refmk, **s,
                           "chain_length": ref["length"],
                           "priority_tier": rec["priority_tier"],
                           "essentiality_class": rec["essentiality_class"]})
        done += 1
        if done % 200 == 0:
            print("...", done, file=sys.stderr, flush=True)

    hdr = ["ml_id", "gene", "protein", "reference_method", "n_methods", "length", "mean_plddt",
           "mean_plddt_all_methods", "frac_low", "frac_low_all_methods", "frac_verylow",
           "n_long_segments", "longest_internal", "longest_terminal", "classification",
           "methods_agree_low", "methods_agree_internal",
           "essentiality_class", "essentiality_probability", "priority_tier", "target_priority_score"]
    with open(os.path.join(OUT, "lowconf_per_protein.tsv"), "w") as fh:
        fh.write("\t".join(hdr) + "\n")
        for r in rows:
            fh.write("\t".join("" if r.get(h) is None else str(r.get(h, "")) for h in hdr) + "\n")
    with open(os.path.join(OUT, "lowconf_segments.tsv"), "w") as fh:
        sh = ["ml_id", "gene", "method", "start", "end", "length", "kind", "chain_length",
              "priority_tier", "essentiality_class"]
        fh.write("\t".join(sh) + "\n")
        for r in perseg:
            fh.write("\t".join(str(r.get(h, "")) for h in sh) + "\n")

    # summary
    import collections
    summ = {"n_proteins": len(rows)}
    cl = collections.Counter(r["classification"] for r in rows)
    summ["classification_counts"] = dict(cl)
    fl = np.array([r["frac_low"] for r in rows])
    summ["frac_low_median"] = float(np.median(fl))
    summ["frac_low_mean"] = float(fl.mean())
    for thr in (0.1, 0.25, 0.5, 0.75):
        summ["n_proteins_frac_low_above_%g" % thr] = int((fl > thr).sum())
    summ["n_with_internal_segment"] = int(sum(1 for r in rows if r["longest_internal"] >= MINSEG))
    summ["n_with_terminal_segment"] = int(sum(1 for r in rows if r["longest_terminal"] >= MINSEG))
    # cross-tabulations
    def xtab(key, field):
        t = collections.defaultdict(collections.Counter)
        for r in rows:
            t[r[key]][r[field]] += 1
        return {k: dict(v) for k, v in t.items()}
    summ["classification_by_tier"] = xtab("priority_tier", "classification")
    summ["classification_by_essentiality"] = xtab("essentiality_class", "classification")
    # mean low fraction per tier / class
    def grp(key):
        d = collections.defaultdict(list)
        for r in rows:
            d[r[key]].append(r["frac_low"])
        return {k: {"n": len(v), "mean_frac_low": float(np.mean(v)), "median_frac_low": float(np.median(v))}
                for k, v in d.items()}
    summ["frac_low_by_tier"] = grp("priority_tier")
    summ["frac_low_by_essentiality"] = grp("essentiality_class")
    with open(os.path.join(OUT, "lowconf_summary.json"), "w") as fh:
        json.dump(summ, fh, indent=2)
    print(json.dumps(summ, indent=2))


if __name__ == "__main__":
    main()
