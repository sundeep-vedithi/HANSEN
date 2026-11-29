"""Target Priority Score: re-expression without the constant binding-site term,
recovery benchmark, paired bootstrap against the annotation-only ranking, an
annotation-depth control, and sensitivity of the ranking to the chosen weights.

Requires Python 3.10 or later with numpy and scipy. The input is the prioritisation table as
submitted (data/target_prioritisation_submitted.tsv), whose five-component score the script
re-expresses. HANSEN_TPS_TABLE and HANSEN_OUT override the input and output paths.
"""
import csv, json, math, os, sys
import numpy as np
from scipy.stats import hypergeom, spearmanr

rng = np.random.default_rng(20261129)
OUT_DIR = os.environ.get("HANSEN_OUT", "revision-analysis")
os.makedirs(OUT_DIR, exist_ok=True)
OUT = os.path.join(OUT_DIR, "tps_results.json")
TABLE = os.environ.get("HANSEN_TPS_TABLE", os.path.join(os.path.dirname(os.path.abspath(__file__)), "data", "target_prioritisation_submitted.tsv"))

VALIDATED = ["gyrB", "rpoB", "qcrB", "thyX", "embC", "kasA", "thyA", "embA", "lspA",
             "mraY", "ddl", "folP1", "alr", "inhA", "glcB", "panD", "prcB", "embB",
             "gyrA", "pafA", "rpsL", "aceA", "mmpL3", "atpE"]
VALIDATED_ML = ["ML0005", "ML1891", "ML0879", "ML1514", "ML0106", "ML1655", "ML1519",
                "ML0105", "ML1199", "ML0911", "ML1678", "ML0224", "ML0375", "ML1806",
                "ML2069", "ML0231", "ML1322", "ML0104", "ML0006", "ML1328", "ML1880",
                "ML1985", "ML2620", "ML1140"]

# published weights
W = dict(essentiality=0.35, binding=0.25, annotation=0.20, quality=0.10, tractability=0.10)
# tractability internals
T_BIND, T_SIZE, T_ENZ = 0.45, 0.30, 0.25


def load():
    rows = list(csv.DictReader(open(TABLE), delimiter="\t"))
    d = {}
    for r in rows:
        ml = r["ml_id"]
        g = lambda k: float(r[k]) if r.get(k) not in (None, "", "None") else float("nan")
        d[ml] = dict(ml=ml, gene=(r["gene_names"] or "").split()[0] if r["gene_names"] else "",
                     score=g("target_priority_score"), tier=r["priority_tier"],
                     E=g("proteomelm_context_score"), B=g("binding_site_score"),
                     A=g("annotation_score"), Q=g("model_quality_score"),
                     T=g("tractability_score"), rank=int(r["rank"]),
                     ec=(r.get("ec_number") or "").strip(),
                     length=r.get("sequence_length", ""))
    return d


def auroc(y, s):
    """Rank-based AUROC with tie handling."""
    y = np.asarray(y, dtype=bool); s = np.asarray(s, dtype=float)
    n1, n0 = int(y.sum()), int((~y).sum())
    if n1 == 0 or n0 == 0:
        return float("nan")
    order = np.argsort(s, kind="mergesort")
    rs = np.empty(len(s), dtype=float)
    sorted_s = s[order]
    i = 0
    r = np.empty(len(s))
    while i < len(s):
        j = i
        while j + 1 < len(s) and sorted_s[j + 1] == sorted_s[i]:
            j += 1
        r[i:j + 1] = (i + j) / 2.0 + 1.0
        i = j + 1
    rs[order] = r
    return (rs[y].sum() - n1 * (n1 + 1) / 2.0) / (n1 * n0)


def auprc(y, s):
    y = np.asarray(y, dtype=bool); s = np.asarray(s, dtype=float)
    order = np.argsort(-s, kind="mergesort")
    y = y[order]
    tp = np.cumsum(y)
    prec = tp / np.arange(1, len(y) + 1)
    rec = tp / max(1, y.sum())
    ap = 0.0
    prev = 0.0
    for p, rr in zip(prec, rec):
        ap += p * (rr - prev)
        prev = rr
    return float(ap)


def main():
    d = load()
    mls = sorted(d)
    n = len(mls)
    E = np.array([d[m]["E"] for m in mls])
    B = np.array([d[m]["B"] for m in mls])
    A = np.array([d[m]["A"] for m in mls])
    Q = np.array([d[m]["Q"] for m in mls])
    T = np.array([d[m]["T"] for m in mls])
    pub = np.array([d[m]["score"] for m in mls])
    y = np.array([m in set(VALIDATED_ML) for m in mls])

    res = {"n_proteins": n, "n_validated_present": int(y.sum())}

    # 1. reproduce the published score from its components
    recon = 100 * (W["essentiality"] * E + W["binding"] * B + W["annotation"] * A +
                   W["quality"] * Q + W["tractability"] * T)
    res["reconstruction_max_abs_difference"] = float(np.nanmax(np.abs(recon - pub)))
    res["binding_site_term"] = dict(n_equal_one=int((B == 1.0).sum()),
                                    min=float(np.nanmin(B)), max=float(np.nanmax(B)),
                                    n_distinct=int(len(np.unique(B[~np.isnan(B)]))))

    # 2. recover the size and enzymatic parts of tractability, given binding is constant
    #    T = 0.45*B + 0.30*size + 0.25*enzymatic  ->  variable part = T - 0.45
    Tvar = T - T_BIND * B                      # = 0.30*size + 0.25*enzymatic, range 0 to 0.55
    res["tractability_variable_part"] = dict(min=float(np.nanmin(Tvar)), max=float(np.nanmax(Tvar)),
                                             n_distinct=int(len(np.unique(np.round(Tvar, 6)))))
    Tprime = Tvar / (T_SIZE + T_ENZ)           # rescaled to 0-1

    # 3. four-component re-expression: drop the constant, renormalise the remainder
    const = 100 * (W["binding"] * 1.0 + W["tractability"] * T_BIND * 1.0)   # 29.5
    wsum = W["essentiality"] + W["annotation"] + W["quality"] + W["tractability"] * (T_SIZE + T_ENZ)
    w_new = {"essentiality": W["essentiality"] / wsum,
             "annotation": W["annotation"] / wsum,
             "model quality": W["quality"] / wsum,
             "tractability": W["tractability"] * (T_SIZE + T_ENZ) / wsum}
    new = 100 * (w_new["essentiality"] * E + w_new["annotation"] * A +
                 w_new["model quality"] * Q + w_new["tractability"] * Tprime)
    res["constant_offset_on_published_scale"] = const
    res["published_weight_sum_of_varying_part"] = wsum
    res["four_component_weights"] = {k: round(v, 4) for k, v in w_new.items()}
    res["four_component_weights_percent"] = {k: round(100 * v, 1) for k, v in w_new.items()}
    # linear relation: new = (published - const) / wsum
    lin = (pub - const) / wsum
    res["linear_transform_max_abs_difference"] = float(np.nanmax(np.abs(new - lin)))
    rho, _ = spearmanr(pub, new)
    res["spearman_published_vs_four_component"] = float(rho)
    op = np.argsort(-pub, kind="mergesort")
    on = np.argsort(-new, kind="mergesort")
    res["rank_order_identical"] = bool(np.array_equal(op, on))
    res["n_proteins_changing_rank"] = int((np.argsort(np.argsort(-pub, kind="mergesort")) !=
                                           np.argsort(np.argsort(-new, kind="mergesort"))).sum())

    # 4. tier cut-points that preserve membership exactly, with a round value where the gap allows
    old_cuts = [67.0, 61.0, 50.0]
    tiers = {}
    srt = np.sort(new)[::-1]
    for oc in old_cuts:
        exact = (oc - const) / wsum
        n_above = int((pub >= oc).sum())
        below = srt[n_above] if n_above < len(srt) else -math.inf   # highest score below the cut
        above = srt[n_above - 1]                                     # lowest score at or above
        # a round value inside the gap keeps exactly the same proteins
        cand = None
        for dp in (0, 1, 2):
            v = math.floor(below * 10 ** dp + 1) / 10 ** dp if dp else math.floor(below) + 1
            if below < v <= above:
                cand = round(v, dp); break
        tiers["%g" % oc] = dict(exact_equivalent=round(float(exact), 4),
                                n_at_or_above=n_above,
                                gap_low=round(float(below), 4), gap_high=round(float(above), 4),
                                rounded_cut_preserving_membership=cand)
    res["tier_cut_points"] = tiers
    newcuts = [tiers["%g" % c]["rounded_cut_preserving_membership"] for c in old_cuts]
    if all(c is not None for c in newcuts):
        counts = [int((new >= newcuts[0]).sum()),
                  int(((new >= newcuts[1]) & (new < newcuts[0])).sum()),
                  int(((new >= newcuts[2]) & (new < newcuts[1])).sum()),
                  int((new < newcuts[2]).sum())]
        res["tier_counts_with_rounded_cuts"] = dict(zip(
            ["high priority", "strong candidate", "moderate candidate", "exploratory"], counts))
        old_counts = [int((pub >= 67).sum()), int(((pub >= 61) & (pub < 67)).sum()),
                      int(((pub >= 50) & (pub < 61)).sum()), int((pub < 50).sum())]
        res["tier_counts_published"] = dict(zip(
            ["high priority", "strong candidate", "moderate candidate", "exploratory"], old_counts))
        res["tier_membership_identical"] = bool(counts == old_counts)

    # 5. recovery benchmark on the published (= new) ranking
    def recovery(score):
        a = auroc(y, score)
        p = auprc(y, score)
        out = dict(auroc=round(float(a), 4), auprc=round(float(p), 4),
                   auprc_baseline=round(float(y.mean()), 4))
        order = np.argsort(-score, kind="mergesort")
        yy = y[order]
        depths = {}
        for k in (50, 100, 200, 400, 806):
            hit = int(yy[:k].sum())
            exp = k * y.sum() / float(n)
            pv = hypergeom.sf(hit - 1, n, int(y.sum()), k)
            depths[str(k)] = dict(recovered=hit, of=int(y.sum()),
                                  percent=round(100.0 * hit / y.sum(), 1),
                                  random_percent=round(100.0 * k / n, 1),
                                  fold=round(hit / exp, 2) if exp else None,
                                  p=float(pv))
        out["depths"] = depths
        return out

    res["recovery_published"] = recovery(pub)
    res["recovery_four_component"] = recovery(new)

    # 6. component ablation, with a paired bootstrap on the composite minus annotation gap
    comps = {"composite (four component)": new, "essentiality alone": E,
             "annotation alone": A, "model quality alone": Q,
             "tractability alone": Tprime}
    res["ablation_auroc"] = {k: round(float(auroc(y, v)), 4) for k, v in comps.items()}

    nb = 10000
    idx_pos = np.where(y)[0]
    idx_neg = np.where(~y)[0]
    diffs = []
    aurocs_comp = []
    for _ in range(nb):
        bp = rng.choice(idx_pos, len(idx_pos), replace=True)
        bn = rng.choice(idx_neg, len(idx_neg), replace=True)
        bi = np.concatenate([bp, bn])
        yy = y[bi]
        a1 = auroc(yy, new[bi]); a2 = auroc(yy, A[bi])
        if not (math.isnan(a1) or math.isnan(a2)):
            diffs.append(a1 - a2); aurocs_comp.append(a1)
    diffs = np.array(diffs); aurocs_comp = np.array(aurocs_comp)
    res["auroc_composite_bootstrap_ci"] = [round(float(np.percentile(aurocs_comp, 2.5)), 4),
                                           round(float(np.percentile(aurocs_comp, 97.5)), 4)]
    res["composite_minus_annotation"] = dict(
        point=round(float(auroc(y, new) - auroc(y, A)), 4),
        ci=[round(float(np.percentile(diffs, 2.5)), 4), round(float(np.percentile(diffs, 97.5)), 4)],
        p_two_sided=round(float(2 * min((diffs <= 0).mean(), (diffs >= 0).mean())), 4),
        n_bootstrap=int(len(diffs)))

    # 7. annotation-depth control: are validated targets simply better annotated?
    res["annotation_depth"] = dict(
        mean_annotation_validated=round(float(A[y].mean()), 4),
        mean_annotation_other=round(float(A[~y].mean()), 4),
        n_with_ec_validated=int(sum(1 for m in mls if d[m]["ec"] and m in set(VALIDATED_ML))),
        n_with_ec_total=int(sum(1 for m in mls if d[m]["ec"])))
    has_ec = np.array([bool(d[m]["ec"]) for m in mls])
    if has_ec.sum() > 0 and y[has_ec].sum() > 1:
        res["annotation_depth"]["auroc_within_ec_annotated_subset"] = dict(
            n=int(has_ec.sum()), n_validated=int(y[has_ec].sum()),
            composite=round(float(auroc(y[has_ec], new[has_ec])), 4),
            annotation_only=round(float(auroc(y[has_ec], A[has_ec])), 4),
            essentiality_only=round(float(auroc(y[has_ec], E[has_ec])), 4))
    # residual ranking: remove the linear effect of annotation from the composite
    Afit = np.vstack([np.ones(n), A]).T
    beta, *_ = np.linalg.lstsq(Afit, new, rcond=None)
    resid = new - Afit @ beta
    res["annotation_depth"]["auroc_composite_residual_of_annotation"] = round(float(auroc(y, resid)), 4)

    # 8. sensitivity of the ranking to the chosen weights
    base = np.array([w_new["essentiality"], w_new["annotation"],
                     w_new["model quality"], w_new["tractability"]])
    M = np.vstack([E, A, Q, Tprime])
    top50_base = set(np.argsort(-new, kind="mergesort")[:50])
    jac, aur, sp = [], [], []
    nsim = 2000
    for _ in range(nsim):
        w = rng.dirichlet(base * 50)       # concentrated around the chosen weights
        s = 100 * (w @ M)
        aur.append(auroc(y, s))
        t50 = set(np.argsort(-s, kind="mergesort")[:50])
        jac.append(len(t50 & top50_base) / float(len(t50 | top50_base)))
        sp.append(spearmanr(s, new).statistic)
    res["weight_sensitivity"] = dict(
        n_simulations=nsim, concentration="Dirichlet, concentration 50 times the chosen weights",
        auroc_median=round(float(np.median(aur)), 4),
        auroc_2_5=round(float(np.percentile(aur, 2.5)), 4),
        auroc_97_5=round(float(np.percentile(aur, 97.5)), 4),
        spearman_median=round(float(np.median(sp)), 4),
        spearman_2_5=round(float(np.percentile(sp, 2.5)), 4),
        top50_jaccard_median=round(float(np.median(jac)), 3),
        top50_jaccard_2_5=round(float(np.percentile(jac, 2.5)), 3))
    # equal weights as an extreme comparison
    eq = 100 * (np.array([0.25, 0.25, 0.25, 0.25]) @ M)
    res["weight_sensitivity"]["equal_weights"] = dict(
        auroc=round(float(auroc(y, eq)), 4),
        spearman_with_chosen=round(float(spearmanr(eq, new).statistic), 4),
        top50_jaccard=round(len(set(np.argsort(-eq, kind="mergesort")[:50]) & top50_base) /
                            float(len(set(np.argsort(-eq, kind="mergesort")[:50]) | top50_base)), 3))

    # 9. per-target table on the new scale
    newrank = np.argsort(np.argsort(-new, kind="mergesort")) + 1
    tbl = []
    for i, m in enumerate(mls):
        if m in set(VALIDATED_ML):
            tbl.append(dict(ml=m, gene=d[m]["gene"], published_score=round(float(pub[i]), 2),
                            new_score=round(float(new[i]), 2), rank=int(newrank[i]),
                            tier=d[m]["tier"]))
    tbl.sort(key=lambda r: r["rank"])
    res["validated_targets"] = tbl

    json.dump(res, open(OUT, "w"), indent=2)
    print(json.dumps({k: v for k, v in res.items() if k != "validated_targets"}, indent=2))
    print("\nvalidated targets on the four-component scale:")
    for r in tbl:
        print("  rank %4d  %-7s %-8s published %6.2f  new %6.2f  %s"
              % (r["rank"], r["gene"], r["ml"], r["published_score"], r["new_score"], r["tier"]))


if __name__ == "__main__":
    main()
