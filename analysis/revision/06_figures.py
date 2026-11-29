"""New figures for the revision, in the house style of the submitted figures:
grey panel background, white horizontal gridlines, navy/teal/amber palette, Arial,
600 dpi TIFF at 178 mm width."""
import csv, json, os, collections
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager

for p in ("/System/Library/Fonts/Supplemental/Arial.ttf",
          "/System/Library/Fonts/Supplemental/Arial Bold.ttf"):
    if os.path.exists(p):
        font_manager.fontManager.addfont(p)
plt.rcParams.update({
    "font.family": "Arial" if any("Arial" == f.name for f in font_manager.fontManager.ttflist)
                   else "DejaVu Sans",
    "font.size": 9, "axes.titlesize": 10, "axes.titleweight": "bold",
    "axes.labelsize": 9, "xtick.labelsize": 8.5, "ytick.labelsize": 8.5,
    "axes.facecolor": "#BFBFBF", "axes.edgecolor": "black", "axes.linewidth": 0.8,
    "grid.color": "white", "grid.linewidth": 1.0, "savefig.facecolor": "white",
})
NAVY, TEAL, AMBER, RUST = "#1B3A5B", "#1F6F6C", "#E09F3E", "#B44C39"
MM = 1 / 25.4
IN = os.environ.get("HANSEN_OUT", "revision-analysis")      # outputs of scripts 01, 02 and 04
OUTDIR = os.environ.get("HANSEN_FIG_OUT", "figures")
os.makedirs(OUTDIR, exist_ok=True)


def style(ax, ygrid=True):
    ax.set_axisbelow(True)
    if ygrid:
        ax.yaxis.grid(True)
        ax.xaxis.grid(False)
    for s in ax.spines.values():
        s.set_visible(True)


def panel_letter(ax, letter, dx=-0.20, dy=1.16):
    ax.text(dx, dy, letter, transform=ax.transAxes, fontsize=13, fontweight="bold",
            va="top", ha="left")


def save(fig, name):
    path = os.path.join(OUTDIR, name)
    fig.savefig(path, dpi=600, format="tiff", pil_kwargs={"compression": "tiff_lzw"},
                bbox_inches="tight", facecolor="white")
    plt.close(fig)
    print("wrote", path)


TIERS = ["High-priority", "Strong candidate", "Moderate candidate", "Exploratory"]
TIER_SHORT = ["High\npriority", "Strong\ncandidate", "Moderate\ncandidate", "Exploratory"]
CLASSES = ["confident throughout", "terminal low-confidence segment only",
           "scattered low confidence", "internal low-confidence segment",
           "extensively low confidence"]
CLASS_SHORT = ["Confident\nthroughout", "Terminal\nonly", "Scattered",
               "Internal\nsegment", "Extensive"]


def fig8():
    rows = list(csv.DictReader(open(os.path.join(IN, "lowconf_per_protein.tsv")), delimiter="\t"))
    summ = json.load(open(os.path.join(IN, "lowconf_summary.json")))
    frac = np.array([float(r["frac_low"]) for r in rows])
    fig, axes = plt.subplots(2, 2, figsize=(178 * MM, 150 * MM))

    ax = axes[0, 0]
    ax.hist(frac, bins=np.linspace(0, 1, 41), color=TEAL, edgecolor="black", linewidth=0.4)
    ax.axvline(np.median(frac), color=RUST, linewidth=1.6, linestyle="--")
    ax.text(np.median(frac) + 0.03, ax.get_ylim()[1] * 0.86,
            "median %.3f" % np.median(frac), color=RUST, fontsize=8.5, fontweight="bold")
    ax.set_xlabel("Proportion of residues with pLDDT below 70")
    ax.set_ylabel("Number of proteins")
    ax.set_title("Low-confidence residues per protein")
    style(ax); panel_letter(ax, "a")

    ax = axes[0, 1]
    counts = [summ["classification_counts"].get(c, 0) for c in CLASSES]
    cols = [TEAL, NAVY, AMBER, "#4E7FA8", RUST]
    b = ax.bar(range(len(counts)), counts, color=cols, edgecolor="black", linewidth=0.5)
    ax.bar_label(b, fontsize=8, fontweight="bold", padding=2)
    ax.set_xticks(range(len(counts)))
    ax.set_xticklabels(CLASS_SHORT, fontsize=7.5)
    ax.tick_params(axis="x", pad=2)
    ax.set_ylabel("Number of proteins")
    ax.set_ylim(0, max(counts) * 1.18)
    ax.set_title("Confidence class")
    style(ax); panel_letter(ax, "b")

    ax = axes[1, 0]
    med = [summ["frac_low_by_tier"][t]["median_frac_low"] for t in TIERS]
    nn = [summ["frac_low_by_tier"][t]["n"] for t in TIERS]
    b = ax.bar(range(4), med, color=[NAVY, TEAL, AMBER, RUST], edgecolor="black", linewidth=0.5)
    ax.bar_label(b, labels=["%.3f" % v for v in med], fontsize=8, fontweight="bold", padding=2)
    ax.set_xticks(range(4))
    ax.set_xticklabels(["%s\n(n = %d)" % (s, n) for s, n in zip(TIER_SHORT, nn)], fontsize=7.5)
    ax.set_ylabel("Median proportion below pLDDT 70")
    ax.set_ylim(0, max(med) * 1.22)
    ax.set_title("Low confidence by priority tier")
    style(ax); panel_letter(ax, "c")

    ax = axes[1, 1]
    xt = summ["classification_by_tier"]
    bottom = np.zeros(4)
    for c, col in zip(CLASSES, cols):
        vals = np.array([100.0 * xt[t].get(c, 0) / sum(xt[t].values()) for t in TIERS])
        ax.bar(range(4), vals, bottom=bottom, color=col, edgecolor="black", linewidth=0.4,
               label=c[0].upper() + c[1:])
        bottom += vals
    ax.set_xticks(range(4))
    ax.set_xticklabels(TIER_SHORT, fontsize=7.5)
    ax.set_ylabel("Percentage of tier")
    ax.set_ylim(0, 100)
    ax.set_title("Confidence class by priority tier")
    style(ax); panel_letter(ax, "d")
    ax.legend(fontsize=6.4, loc="upper center", bbox_to_anchor=(0.5, -0.17), ncol=2,
              frameon=False)

    fig.subplots_adjust(hspace=0.42, wspace=0.3)
    save(fig, "Figure8.tif")


def figS9():
    d = json.load(open(os.path.join(IN, "pocket_validation_summary.json")))
    rows = list(csv.DictReader(open(os.path.join(IN, "pocket_validation.tsv")), delimiter="\t"))
    fig, axes = plt.subplots(1, 3, figsize=(178 * MM, 72 * MM))

    ax = axes[0]
    tools = ["fpocket", "p2rank", "consensus"]
    labels = ["fpocket", "P2Rank", "Consensus"]
    ks = [1, 3, 5]
    w = 0.26
    s = d["biological ligands"]
    for i, (k, col) in enumerate(zip(ks, [NAVY, TEAL, AMBER])):
        vals = [100 * s["%s_top%d_DCC<=4A" % (t, k)]["rate"] for t in tools]
        ax.bar(np.arange(3) + (i - 1) * w, vals, w, color=col, edgecolor="black",
               linewidth=0.5, label="Top %d" % k)
    ax.set_xticks(range(3))
    ax.set_xticklabels(labels, fontsize=7.5, rotation=20, ha="right")
    ax.set_ylabel("Sites recovered (%)")
    ax.set_title("Biological ligand sites (n = %d)" % s["n_sites"], fontsize=8.8)
    ax.legend(fontsize=7, frameon=False)
    ax.set_ylim(0, 60)
    style(ax); panel_letter(ax, "a")

    ax = axes[1]
    subsets = ["biological ligands, single chain site", "biological ligands, interface site",
               "metals and inorganic cofactors"]
    names = ["Within one\nchain", "Between\nchains", "Metal ion\nonly"]
    for i, (k, col) in enumerate(zip([1, 3], [NAVY, TEAL])):
        vals = [100 * d[s2]["consensus_top%d_DCC<=4A" % k]["rate"] for s2 in subsets]
        ax.bar(np.arange(3) + (i - 0.5) * 0.34, vals, 0.34, color=col, edgecolor="black",
               linewidth=0.5, label="Top %d" % k)
    vals = [100 * d[s2]["consensus_any_rank_DCC<=4A"]["rate"] for s2 in subsets]
    ax.plot(np.arange(3), vals, "o-", color=RUST, markersize=5, linewidth=1.5, label="Any rank")
    ax.set_xticks(range(3))
    ax.set_xticklabels(["%s\n(n = %d)" % (n, d[s2]["n_sites"]) for n, s2 in zip(names, subsets)],
                       fontsize=7.5)
    ax.set_ylabel("Sites recovered (%)")
    ax.set_title("Consensus pockets by site type", fontsize=8.8)
    ax.legend(fontsize=7, frameon=False)
    ax.set_ylim(0, 80)
    style(ax); panel_letter(ax, "b")

    ax = axes[2]
    for name, col, lab in ((("biological ligands, single chain site"), NAVY, "Within one chain"),
                           (("biological ligands, interface site"), TEAL, "Between chains")):
        sel = [r for r in rows if r["ligand_kind"] == "biological ligand" and
               ((int(r["template_chains_contacting"]) <= 1) if "single" in name
                else (int(r["template_chains_contacting"]) > 1))]
        v = np.sort(np.array([float(r["consensus_best_dcc"]) for r in sel
                              if r["consensus_best_dcc"] not in ("", "None")]))
        if len(v):
            ax.plot(v, 100 * np.arange(1, len(v) + 1) / len(v), color=col, linewidth=1.8,
                    label=lab)
    ax.axvline(4.0, color=RUST, linestyle="--", linewidth=1.2)
    ax.text(4.3, 12, "4 Å", color=RUST, fontsize=8, fontweight="bold")
    ax.set_xlim(0, 30)
    ax.set_xlabel("Distance to nearest pocket centre (Å)")
    ax.set_ylabel("Sites (cumulative %)")
    ax.set_title("Closest predicted pocket", fontsize=8.8)
    ax.legend(fontsize=7, frameon=False, loc="lower right")
    style(ax); panel_letter(ax, "c")

    fig.subplots_adjust(wspace=0.46)
    save(fig, "FigureS9.tif")


def figS10():
    rows = list(csv.DictReader(open(os.path.join(IN, "agreement_per_protein.tsv")), delimiter="\t"))
    summ = json.load(open(os.path.join(IN, "agreement_summary.json")))
    fig, axes = plt.subplots(1, 2, figsize=(178 * MM, 70 * MM))

    ax = axes[0]
    bins = np.linspace(0, 1, 41)
    for key, col, lab in (("tm_best", NAVY, "Highest pair"),
                          ("tm_median", TEAL, "Median pair"),
                          ("tm_min", AMBER, "Lowest pair")):
        v = np.array([float(r[key]) for r in rows])
        ax.hist(v, bins=bins, histtype="step", linewidth=1.8, color=col, label=lab)
    ax.axvline(0.5, color=RUST, linestyle="--", linewidth=1.2)
    ax.set_xlabel("Pairwise TM-score")
    ax.set_ylabel("Number of proteins")
    ax.set_title("Agreement among the four methods")
    ax.legend(fontsize=7.5, frameon=False, loc="upper left")
    style(ax); panel_letter(ax, "a")

    ax = axes[1]
    med = [summ["lowest_pair_by_tier"][t]["median"] for t in TIERS]
    frac = [100 * summ["lowest_pair_by_tier"][t]["frac_ge_0_5"] for t in TIERS]
    nn = [summ["lowest_pair_by_tier"][t]["n"] for t in TIERS]
    b = ax.bar(range(4), med, color=[NAVY, TEAL, AMBER, RUST], edgecolor="black", linewidth=0.5)
    ax.bar_label(b, labels=["%.2f" % v for v in med], fontsize=8, fontweight="bold", padding=2)
    for i, f in enumerate(frac):
        ax.text(i, 0.06, "%.0f%% ≥ 0.5" % f, ha="center", fontsize=7, fontweight="bold",
                color="white")
    ax.set_xticks(range(4))
    ax.set_xticklabels(["%s\n(n = %d)" % (s, n) for s, n in zip(TIER_SHORT, nn)], fontsize=7.5)
    ax.set_ylabel("Median lowest pairwise TM-score")
    ax.set_ylim(0, 1.12)
    ax.set_title("Lowest pairwise agreement by tier")
    style(ax); panel_letter(ax, "b")

    fig.subplots_adjust(wspace=0.3)
    save(fig, "FigureS10.tif")


if __name__ == "__main__":
    fig8()
    figS9()
    figS10()
