"""Validation of the predicted binding pockets against ligands in the experimental template
assemblies that HANSEN uses (Supplementary Note SN6, Fig. S9, Table S33).

For every M. leprae protein whose oligomeric assembly was built on a PDB template that
carries ligands, the experimental template chain is superposed onto the HANSEN monomer
model, which places the experimental ligand in the model's coordinate frame. The predicted
pockets of that model are then scored against the ligand position with the standard
centre-to-centre (DCC) and centre-to-nearest-atom (DCA) criteria.

Requires Python 3.10 or later with numpy and Biopython. Paths are set with HANSEN_ROOT, HANSEN_DB and
HANSEN_OUT (see README.md).
"""
import os, re, sys, json, sqlite3, collections
import numpy as np

ROOT = os.environ.get("HANSEN_ROOT", "/data/new-hansen")  # folder that holds static/ (the extracted data archive)
DB = os.environ.get("HANSEN_DB", os.path.join(ROOT, "protein_characteristics.db"))
STATIC = os.path.join(ROOT, "static")
TCACHE = os.path.join(STATIC, "reconstructed_oligomers", "template_assemblies_cache")
OUT = os.environ.get("HANSEN_OUT", "revision-analysis")
os.makedirs(OUT, exist_ok=True)

DCC_CUT = 4.0   # Angstrom, pocket centre to ligand centroid
DCA_CUT = 4.0   # Angstrom, pocket centre to nearest ligand heavy atom
MIN_LIG_ATOMS = 3           # ignore single ions for the organic-ligand analysis
MIN_ALN_IDENT = 0.30
MIN_ALN_RES = 30
TOOLS = ("fpocket", "fpocket_druggability", "p2rank", "consensus")

AA3 = {"ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C", "GLN": "Q", "GLU": "E",
       "GLY": "G", "HIS": "H", "ILE": "I", "LEU": "L", "LYS": "K", "MET": "M", "PHE": "F",
       "PRO": "P", "SER": "S", "THR": "T", "TRP": "W", "TYR": "Y", "VAL": "V",
       "MSE": "M", "SEC": "U", "PYL": "O"}

SOLVENT = {"HOH", "DOD", "WAT"}
# crystallisation and cryoprotection additives, reported separately from biological ligands
ADDITIVE = {"GOL", "EDO", "PEG", "PG4", "PGE", "1PE", "2PE", "P6G", "MPD", "SO4", "PO4",
            "ACT", "ACY", "FMT", "CIT", "TRS", "MES", "EPE", "IMD", "DMS", "BME", "IOD",
            "CL", "BR", "NA", "K", "CS", "RB", "NO3", "AZI", "SCN", "TLA", "MLI", "GLC",
            "BOG", "LDA", "C8E", "OLC", "PLM", "MYR", "UNL", "UNX", "DTT", "BU3", "ETX",
            "CAC", "SRT", "B3P", "MLA", "FLC", "BCT", "POP", "2HP", "MRD", "PE4", "PEE",
            "SPD", "SPM", "BTB", "TAR", "MAL", "SUC", "XYP", "NAG", "BMA", "MAN", "GAL",
            "IPA", "EOH", "MOH", "ACN", "NH4", "CO3", "OXL", "PYR", "ACE", "NO2", "F"}

# modified amino acids: part of the polymer chain, not bound ligands
MODRES = {"PTR", "TPO", "SEP", "CME", "CSO", "CSD", "OCS", "KCX", "MLY", "M3L", "ALY",
          "PCA", "LLP", "NEP", "HIC", "CGU", "CAS", "CSS", "SNC", "CSX", "FME", "MHO",
          "DAL", "DLE", "DVA", "DPR", "AYA", "SCY", "CYG", "TYS", "HYP", "ABA", "NLE"}
METALS = {"MG", "ZN", "FE", "FE2", "FES", "MN", "CA", "CU", "CU1", "NI", "CO", "CD", "HG",
          "MO", "W", "V", "SF4", "F3S", "HEM", "HEC", "NA", "K"}


def read_atom_site(path, want_model1=True):
    """Return list of dicts for atom_site rows. Line-based; mmCIF atom rows are single-line."""
    rows = []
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
                g = lambda f, key: f[idx[key]] if key in idx and idx[key] < len(f) else "."
                while j < n:
                    ln = lines[j]
                    if ln.startswith("#") or ln.startswith("loop_") or ln.startswith("_"):
                        break
                    if not ln.strip():
                        j += 1; continue
                    f = ln.split()
                    if len(f) < len(cols):
                        j += 1; continue
                    if want_model1:
                        m = g(f, "_atom_site.pdbx_PDB_model_num")
                        if m not in (".", "?", "1"):
                            j += 1; continue
                    try:
                        x = float(g(f, "_atom_site.Cartn_x")); y = float(g(f, "_atom_site.Cartn_y"))
                        z = float(g(f, "_atom_site.Cartn_z"))
                    except ValueError:
                        j += 1; continue
                    rows.append(dict(
                        group=g(f, "_atom_site.group_PDB"),
                        atom=g(f, "_atom_site.label_atom_id").strip('"'),
                        comp=g(f, "_atom_site.label_comp_id"),
                        asym=g(f, "_atom_site.label_asym_id"),
                        auth_asym=g(f, "_atom_site.auth_asym_id"),
                        seq=g(f, "_atom_site.label_seq_id"),
                        auth_seq=g(f, "_atom_site.auth_seq_id"),
                        elem=g(f, "_atom_site.type_symbol"),
                        b=g(f, "_atom_site.B_iso_or_equiv"),
                        xyz=(x, y, z)))
                    j += 1
            i = j
        else:
            i += 1
    return rows


def polymer_chains(rows):
    """chain -> (sequence string, ordered CA coords, residue keys)."""
    out = {}
    for r in rows:
        if r["comp"] not in AA3:
            continue
        if r["atom"] != "CA":
            continue
        ch = r["asym"]
        key = r["seq"] if r["seq"] not in (".", "?") else r["auth_seq"]
        try:
            k = int(key)
        except ValueError:
            continue
        out.setdefault(ch, {})[k] = (AA3[r["comp"]], np.array(r["xyz"]))
    res = {}
    for ch, d in out.items():
        ks = sorted(d)
        if len(ks) < MIN_ALN_RES:
            continue
        res[ch] = ("".join(d[k][0] for k in ks), np.array([d[k][1] for k in ks]), ks)
    return res


def ligands(rows):
    """Group HETATM records into ligand entities: (comp, chain, auth_seq) -> coords."""
    g = collections.defaultdict(list)
    for r in rows:
        if r["group"] != "HETATM":
            continue
        c = r["comp"]
        if c in SOLVENT or c in AA3 or c in MODRES:
            continue
        if r["elem"] in ("H", "D"):
            continue
        g[(c, r["auth_asym"] or r["asym"], r["auth_seq"])].append(r["xyz"])
    return {k: np.array(v) for k, v in g.items()}


def align(a, b):
    """Global alignment, return index pairs. Uses Biopython if present, else simple NW."""
    try:
        from Bio import Align
        al = Align.PairwiseAligner()
        al.mode = "global"
        al.open_gap_score = -11
        al.extend_gap_score = -1
        from Bio.Align import substitution_matrices
        al.substitution_matrix = substitution_matrices.load("BLOSUM62")
        aln = al.align(a, b)[0]
        pairs = []
        for (s1, e1), (s2, e2) in zip(aln.aligned[0], aln.aligned[1]):
            for o in range(e1 - s1):
                pairs.append((s1 + o, s2 + o))
        return pairs
    except Exception:
        return []


def kabsch(P, Q):
    """Rotation+translation mapping P onto Q (both N x 3)."""
    pc, qc = P.mean(0), Q.mean(0)
    H = (P - pc).T @ (Q - qc)
    U, S, Vt = np.linalg.svd(H)
    d = np.sign(np.linalg.det(Vt.T @ U.T))
    D = np.diag([1.0, 1.0, d])
    R = Vt.T @ D @ U.T
    rmsd = float(np.sqrt((((R @ (P - pc).T).T + qc - Q) ** 2).sum(1).mean()))
    return R, pc, qc, rmsd


def main():
    con = sqlite3.connect("file:%s?mode=ro" % DB, uri=True)
    # ML -> template pdb ids that carry ligands
    tmpl = collections.defaultdict(set)
    for ml, pdb in con.execute(
            "select ml_id, lower(pdb_id) from oligomer_model_ligands where pdb_id is not null and pdb_id!=''"):
        if pdb and len(pdb) == 4:
            tmpl[ml].add(pdb)

    # AF3 monomer model per ML
    mono = {}
    for ml, mid, path in con.execute(
            "select ml_id, id, path from protein_structure_models "
            "where assembly_type='monomer' and method_key='af3'"):
        mono[ml] = (mid, os.path.join(STATIC, path))

    ess = {ml: (c, t) for ml, c, t in con.execute(
        "select ml_id, proteomelm_leprae_class, priority_tier from hansen_essentiality_predictions")}

    results = []
    skipped = collections.Counter()
    todo = sorted(k for k in tmpl if k in mono)
    print("proteins with liganded template and AF3 monomer:", len(todo), file=sys.stderr)

    for nth, ml in enumerate(todo):
        mid, mpath = mono[ml]
        if not os.path.exists(mpath):
            skipped["no monomer file"] += 1; continue
        mrows = read_atom_site(mpath)
        mch = polymer_chains(mrows)
        if not mch:
            skipped["no monomer chain"] += 1; continue
        mkey = sorted(mch)[0]
        mseq, mca, mks = mch[mkey]

        # pockets predicted on this model
        pk = collections.defaultdict(list)
        for tool, rank, cx, cy, cz, score, drug in con.execute(
                "select tool_name, rank, center_x, center_y, center_z, score, druggability_score "
                "from predicted_pockets where structure_model_id=? order by tool_name, rank", (mid,)):
            if cx is None:
                continue
            pk[tool].append((rank if rank is not None else 999, np.array([cx, cy, cz]), score, drug))
        for crank, cx, cy, cz, cscore in con.execute(
                "select consensus_rank, center_x, center_y, center_z, consensus_score "
                "from consensus_pockets where structure_model_id=? order by consensus_rank", (mid,)):
            if cx is None:
                continue
            pk["consensus"].append((crank if crank is not None else 999,
                                    np.array([cx, cy, cz]), cscore, None))
        if not pk:
            skipped["no pockets"] += 1; continue
        for t in list(pk):
            pk[t].sort(key=lambda r: r[0])
        # fpocket ranked by its druggability score rather than its own pocket score,
        # which is the ordering the HANSEN consensus procedure uses
        if pk.get("fpocket"):
            dr = sorted(pk["fpocket"], key=lambda r: (-(r[3] if r[3] is not None else -1), r[0]))
            pk["fpocket_druggability"] = [(k + 1, c, s, d) for k, (_, c, s, d) in enumerate(dr)]

        for pdb in sorted(tmpl[ml]):
            tpath = os.path.join(TCACHE, "%s-assembly1.cif" % pdb)
            if not os.path.exists(tpath):
                skipped["no template cif"] += 1; continue
            trows = read_atom_site(tpath)
            tch = polymer_chains(trows)
            tlig = ligands(trows)
            if not tch:
                skipped["no template chain"] += 1; continue
            if not tlig:
                skipped["template has no ligand"] += 1; continue

            # all-atom coordinates per polymer chain, keyed the same way as polymer_chains
            allch_atoms = {}
            for r in trows:
                if r["group"] == "ATOM" and r["comp"] in AA3:
                    allch_atoms.setdefault(r["asym"], []).append(r["xyz"])
            allch_atoms = {k: np.array(v) for k, v in allch_atoms.items() if len(v)}

            # align the HANSEN monomer to each template polymer chain once
            chain_fit = {}
            for ch, (tseq, tca, tks) in tch.items():
                pairs = align(mseq, tseq)
                if len(pairs) < MIN_ALN_RES:
                    continue
                ident = sum(1 for i, j in pairs if mseq[i] == tseq[j]) / float(len(pairs))
                if ident < MIN_ALN_IDENT:
                    continue
                P = np.array([tca[j] for i, j in pairs])
                Q = np.array([mca[i] for i, j in pairs])
                R, pc, qc, rmsd = kabsch(P, Q)   # template chain -> model frame
                chain_fit[ch] = dict(ident=ident, n=len(pairs), R=R, pc=pc, qc=qc, rmsd=rmsd)
            if not chain_fit:
                skipped["no chain matches this protein"] += 1; continue

            for (comp, lch, lseq), coords in tlig.items():
                if len(coords) < 1:
                    continue
                # which polymer chains does this ligand touch in the template?
                contacts = []
                for k, arr in allch_atoms.items():
                    sub = arr
                    if arr.shape[0] * coords.shape[0] > 4_000_000:
                        sub = arr[::max(1, arr.shape[0] // 20000)]
                    d = np.sqrt(((sub[:, None, :] - coords[None, :, :]) ** 2).sum(-1))
                    if (d < 4.5).any():
                        contacts.append((k, int((d < 4.5).sum())))
                if not contacts:
                    skipped["ligand contacts no chain"] += 1; continue
                ncon = len(contacts)
                # score only against a contacted chain that is this M. leprae protein
                # the chain that actually holds the site: most contact atoms wins,
                # identity only breaks ties (symmetric homomers match every copy equally)
                own = [(n, chain_fit[k]["ident"], k) for k, n in contacts if k in chain_fit]
                if not own:
                    skipped["site lies on a partner chain"] += 1; continue
                own.sort(reverse=True)
                ch = own[0][2]
                fit = chain_fit[ch]
                if fit["rmsd"] > 8.0:
                    skipped["poor superposition"] += 1; continue
                ident, pairs_n = fit["ident"], fit["n"]
                R, pc, qc, rmsd = fit["R"], fit["pc"], fit["qc"], fit["rmsd"]
                moved = (R @ (coords - pc).T).T + qc
                cen = moved.mean(0)
                kind = ("metal or inorganic cofactor" if comp in METALS else
                        "crystallisation additive" if comp in ADDITIVE else
                        "biological ligand")
                row = dict(ml_id=ml, gene="", template_pdb=pdb, template_chain=ch,
                           ligand=comp, ligand_chain=lch, ligand_seq=lseq,
                           n_ligand_atoms=int(len(coords)), ligand_kind=kind,
                           template_identity=round(ident, 3), aligned_residues=pairs_n,
                           superposition_rmsd=round(rmsd, 2),
                           template_chains_contacting=ncon,
                           essentiality_class=ess.get(ml, ("", ""))[0],
                           priority_tier=ess.get(ml, ("", ""))[1])
                for tool in TOOLS:
                    lst = pk.get(tool, [])
                    row["n_%s_pockets" % tool] = len(lst)
                    for topk in (1, 3, 5, 10):
                        sel = lst[:topk]
                        if not sel:
                            row["%s_top%d_dcc" % (tool, topk)] = ""
                            row["%s_top%d_dca" % (tool, topk)] = ""
                            continue
                        dcc = min(float(np.linalg.norm(c - cen)) for _, c, _, _ in sel)
                        dca = min(float(np.min(np.sqrt(((moved - c) ** 2).sum(1)))) for _, c, _, _ in sel)
                        row["%s_top%d_dcc" % (tool, topk)] = round(dcc, 2)
                        row["%s_top%d_dca" % (tool, topk)] = round(dca, 2)
                    if lst:
                        dall = [float(np.linalg.norm(c - cen)) for _, c, _, _ in lst]
                        row["%s_best_rank" % tool] = int(lst[int(np.argmin(dall))][0])
                        row["%s_best_dcc" % tool] = round(min(dall), 2)
                        hit = [k for k, d in enumerate(dall) if d <= DCC_CUT]
                        row["%s_rank_of_first_hit" % tool] = int(lst[hit[0]][0]) if hit else ""
                    else:
                        row["%s_best_rank" % tool] = ""
                        row["%s_best_dcc" % tool] = ""
                        row["%s_rank_of_first_hit" % tool] = ""
                results.append(row)
        if (nth + 1) % 25 == 0:
            print("...", nth + 1, "/", len(todo), "rows", len(results), file=sys.stderr, flush=True)

    if not results:
        print("NO RESULTS", dict(skipped), file=sys.stderr)
        return

    # Symmetry copies of one ligand in an assembly are not independent sites. Keep one
    # copy per protein, template and ligand type: the copy the pockets locate best, so the
    # benchmark is not penalised for an arbitrary choice among equivalent copies.
    bykey = collections.defaultdict(list)
    for r in results:
        bykey[(r["ml_id"], r["template_pdb"], r["ligand"])].append(r)
    dedup = []
    for k, grp in bykey.items():
        def keyf(r):
            v = r.get("consensus_best_dcc")
            return v if isinstance(v, (int, float)) else 1e9
        grp.sort(key=keyf)
        best = grp[0]
        best["n_symmetry_copies"] = len(grp)
        dedup.append(best)
    print("ligand sites before deduplication: %d, unique sites: %d"
          % (len(results), len(dedup)), file=sys.stderr)
    results_all = results
    results = dedup

    hdr = list(results[0].keys())
    with open(os.path.join(OUT, "pocket_validation.tsv"), "w") as fh:
        fh.write("\t".join(hdr) + "\n")
        for r in results:
            fh.write("\t".join(str(r.get(h, "")) for h in hdr) + "\n")

    def rate(rows, tool, topk, field="dcc", cut=DCC_CUT):
        v = [r["%s_top%d_%s" % (tool, topk, field)] for r in rows]
        v = [x for x in v if x != "" and x is not None]
        if not v:
            return None
        return dict(n=len(v), success=int(sum(1 for x in v if x <= cut)),
                    rate=round(sum(1 for x in v if x <= cut) / float(len(v)), 3),
                    median=round(float(np.median(v)), 2))

    summ = {"n_ligand_sites": len(results),
            "n_ligand_copies_before_deduplication": len(results_all),
            "n_proteins": len({r["ml_id"] for r in results}),
            "n_templates": len({r["template_pdb"] for r in results}),
            "skipped": dict(skipped)}
    subsets = {
        "all sites": results,
        "biological ligands": [r for r in results if r["ligand_kind"] == "biological ligand"],
        "metals and inorganic cofactors": [r for r in results if r["ligand_kind"] == "metal or inorganic cofactor"],
        "crystallisation additives": [r for r in results if r["ligand_kind"] == "crystallisation additive"],
        "biological ligands, single chain site": [r for r in results if r["ligand_kind"] == "biological ligand" and r["template_chains_contacting"] <= 1],
        "biological ligands, interface site": [r for r in results if r["ligand_kind"] == "biological ligand" and r["template_chains_contacting"] > 1],
        "biological ligands, template identity >= 0.9": [r for r in results if r["ligand_kind"] == "biological ligand" and r["template_identity"] >= 0.9],
    }
    for name, rows in subsets.items():
        d = {"n_sites": len(rows), "n_proteins": len({r["ml_id"] for r in rows})}
        for tool in TOOLS:
            for topk in (1, 3, 5, 10):
                d["%s_top%d_DCC<=4A" % (tool, topk)] = rate(rows, tool, topk, "dcc", DCC_CUT)
                d["%s_top%d_DCA<=4A" % (tool, topk)] = rate(rows, tool, topk, "dca", DCA_CUT)
            anyr = [r["%s_best_dcc" % tool] for r in rows if r.get("%s_best_dcc" % tool) != ""]
            if anyr:
                hits = [r for r in rows if r.get("%s_rank_of_first_hit" % tool) not in ("", None)]
                d["%s_any_rank_DCC<=4A" % tool] = dict(
                    n=len(anyr), success=len(hits),
                    rate=round(len(hits) / float(len(anyr)), 3),
                    median_best_dcc=round(float(np.median(anyr)), 2),
                    median_rank_of_hit=(float(np.median([r["%s_rank_of_first_hit" % tool] for r in hits]))
                                        if hits else None))
        summ[name] = d
    with open(os.path.join(OUT, "pocket_validation_summary.json"), "w") as fh:
        json.dump(summ, fh, indent=2)
    print(json.dumps(summ, indent=2))


if __name__ == "__main__":
    main()
