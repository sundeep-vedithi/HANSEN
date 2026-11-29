"""How close the template-derived ligand placements lie to the protein, and which assemblies
carry interface confidence (Supplementary Note SN4.5).

For every ligand present in a HANSEN oligomeric model, measure the closest heavy-atom
distance to the protein, so the proportion of placements that are too close to be a
physically valid pose can be stated. Also tabulate interface confidence availability by
construction method.

Requires Python 3.10 or later with numpy. Paths are set with HANSEN_ROOT, HANSEN_DB and
HANSEN_OUT (see README.md).
"""
import os, sys, json, sqlite3, collections
import numpy as np

ROOT = os.environ.get("HANSEN_ROOT", "/data/new-hansen")  # folder that holds static/ (the extracted data archive)
DB = os.environ.get("HANSEN_DB", os.path.join(ROOT, "protein_characteristics.db"))
STATIC = os.path.join(ROOT, "static")
OUT = os.environ.get("HANSEN_OUT", "revision-analysis")
os.makedirs(OUT, exist_ok=True)

AA3 = {"ALA", "ARG", "ASN", "ASP", "CYS", "GLN", "GLU", "GLY", "HIS", "ILE", "LEU", "LYS",
       "MET", "PHE", "PRO", "SER", "THR", "TRP", "TYR", "VAL", "MSE"}
SOLVENT = {"HOH", "DOD", "WAT"}
NUCLEIC = {"A", "U", "G", "C", "T", "DA", "DT", "DG", "DC", "DU", "N",
           "PSU", "5MC", "7MG", "2MG", "1MA", "5MU", "4SU", "OMC", "OMG", "H2U", "M2G"}



def read_atoms(path):
    prot, lig = [], collections.defaultdict(list)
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
                if "_atom_site.label_comp_id" in idx:
                    ic, ig = idx["_atom_site.label_comp_id"], idx.get("_atom_site.group_PDB")
                    ie = idx.get("_atom_site.type_symbol")
                    ich = idx.get("_atom_site.label_asym_id")
                    iseq = idx.get("_atom_site.auth_seq_id", idx.get("_atom_site.label_seq_id"))
                    ix, iy, iz = (idx["_atom_site.Cartn_x"], idx["_atom_site.Cartn_y"],
                                  idx["_atom_site.Cartn_z"])
                    imod = idx.get("_atom_site.pdbx_PDB_model_num")
                    while j < n and not lines[j].startswith("#") and not lines[j].startswith("_"):
                        f = lines[j].split()
                        if len(f) < len(cols):
                            j += 1; continue
                        if imod is not None and f[imod] not in (".", "?", "1"):
                            j += 1; continue
                        if ie is not None and f[ie] in ("H", "D"):
                            j += 1; continue
                        try:
                            xyz = (float(f[ix]), float(f[iy]), float(f[iz]))
                        except ValueError:
                            j += 1; continue
                        comp = f[ic]
                        grp = f[ig] if ig is not None else "ATOM"
                        ch_here = f[ich] if ich is not None else "?"
                        if comp in AA3 or comp in NUCLEIC:
                            # polymer: protein contributes the surface, nucleic acid is not a ligand
                            if comp in AA3:
                                prot.append((xyz, ch_here))
                        elif grp == "HETATM" and comp not in SOLVENT:
                            key = (comp, f[ich] if ich is not None else "?",
                                   f[iseq] if iseq is not None else "?")
                            lig[key].append(xyz)
                        j += 1
            i = j
        else:
            i += 1
    coords = np.array([a for a, _ in prot]) if prot else np.zeros((0, 3))
    chains = np.array([c for _, c in prot]) if prot else np.zeros((0,), dtype=object)
    return coords, chains, {k: np.array(v) for k, v in lig.items()}


def main():
    con = sqlite3.connect("file:%s?mode=ro" % DB, uri=True)

    # interface confidence availability
    ic = collections.defaultdict(lambda: collections.Counter())
    for constr, iptm, pae in con.execute(
            "select construction, iptm, interface_pae_contact from oligomer_interface_confidence"):
        k = constr or "unrecorded"
        ic[k]["records"] += 1
        ic[k]["with ipTM"] += 1 if iptm is not None else 0
        ic[k]["with interface PAE"] += 1 if pae is not None else 0
    avail = {k: dict(v) for k, v in ic.items()}
    total = sum(v["records"] for v in avail.values())
    with_iptm = sum(v.get("with ipTM", 0) for v in avail.values())

    # ligand placements in oligomeric models
    paths = {}
    for mid, ml, path, label, constr in con.execute(
            "select m.id, m.ml_id, m.path, m.oligomer_label, c.construction "
            "from protein_structure_models m left join oligomer_interface_confidence c on c.structure_model_id=m.id "
            "where m.assembly_type in ('homomer','heteromer')"):
        paths[mid] = (ml, os.path.join(STATIC, path), label, constr)

    rows = []
    seen_files = set()
    for nth, (mid, (ml, p, label, constr)) in enumerate(sorted(paths.items())):
        if not os.path.exists(p):
            continue
        if p in seen_files:      # several records share one model file
            continue
        seen_files.add(p)
        try:
            prot, pchains, ligs = read_atoms(p)
        except Exception:
            continue
        if prot.shape[0] == 0 or not ligs:
            continue
        for (comp, ch, seq), coords in ligs.items():
            if coords.shape[0] == 0:
                continue
            idx = np.arange(prot.shape[0])
            if prot.shape[0] * coords.shape[0] > 8_000_000:
                idx = idx[::max(1, prot.shape[0] // 40000)]
            sub, subch = prot[idx], pchains[idx]
            d = np.sqrt(((sub[:, None, :] - coords[None, :, :]) ** 2).sum(-1))
            permin = d.min(axis=1)
            # the chain that holds this ligand: most atoms within 4.5 A of it
            near = permin < 4.5
            host = ""
            if near.any():
                vals, cnts = np.unique(subch[near], return_counts=True)
                host = str(vals[int(np.argmax(cnts))])
            own = subch == host if host else np.zeros(len(subch), dtype=bool)
            d_host = float(permin[own].min()) if own.any() else float("nan")
            d_other = float(permin[~own].min()) if (~own).any() else float("nan")
            rows.append(dict(structure_model_id=mid, ml_id=ml, oligomer_label=label or "",
                             construction=constr or "", ligand=comp, chain=ch, seq=seq,
                             n_atoms=int(coords.shape[0]), host_chain=host,
                             min_distance=round(float(d.min()), 2),
                             min_distance_host_chain=round(d_host, 2) if d_host == d_host else "",
                             min_distance_other_chains=round(d_other, 2) if d_other == d_other else "",
                             n_contacts_below_2A=int((d < 2.0).sum()),
                             n_contacts_below_3A=int((d < 3.0).sum())))
        if (nth + 1) % 100 == 0:
            print("...", nth + 1, "/", len(paths), "ligands", len(rows), file=sys.stderr, flush=True)

    hdr = ["structure_model_id", "ml_id", "oligomer_label", "construction", "ligand", "chain",
           "seq", "n_atoms", "host_chain", "min_distance", "min_distance_host_chain",
           "min_distance_other_chains", "n_contacts_below_2A", "n_contacts_below_3A"]
    with open(os.path.join(OUT, "ligand_placement.tsv"), "w") as fh:
        fh.write("\t".join(hdr) + "\n")
        for r in rows:
            fh.write("\t".join(str(r[h]) for h in hdr) + "\n")

    dmin = np.array([r["min_distance"] for r in rows]) if rows else np.zeros(0)
    summ = dict(
        interface_confidence=dict(total_oligomer_records=total, with_iptm=with_iptm,
                                  without_iptm=total - with_iptm, by_construction=avail),
        ligand_placements=dict(
            n_ligand_copies=len(rows),
            n_models=len(seen_files),
            n_proteins=len({r["ml_id"] for r in rows}),
            n_distinct_components=len({r["ligand"] for r in rows}),
            min_distance=dict(
                median=round(float(np.median(dmin)), 2) if len(dmin) else None,
                below_1_2A=int((dmin < 1.2).sum()), below_2A=int((dmin < 2.0).sum()),
                below_2_5A=int((dmin < 2.5).sum()), below_3A=int((dmin < 3.0).sum()),
                between_2_and_4A=int(((dmin >= 2.0) & (dmin < 4.0)).sum()),
                above_4A=int((dmin >= 4.0).sum()),
                percent_below_2A=round(100.0 * (dmin < 2.0).mean(), 1) if len(dmin) else None,
                percent_below_2_5A=round(100.0 * (dmin < 2.5).mean(), 1) if len(dmin) else None)))
    byc = collections.defaultdict(list)
    for r in rows:
        byc[r["construction"] or "unrecorded"].append(r["min_distance"])
    summ["ligand_placements"]["by_construction"] = {
        k: dict(n=len(v), median=round(float(np.median(v)), 2),
                percent_below_2A=round(100.0 * float(np.mean(np.array(v) < 2.0)), 1))
        for k, v in byc.items()}
    top = collections.Counter(r["ligand"] for r in rows).most_common(15)
    summ["ligand_placements"]["most_common_components"] = top
    json.dump(summ, open(os.path.join(OUT, "ligand_placement_summary.json"), "w"), indent=2)
    print(json.dumps(summ, indent=2))


if __name__ == "__main__":
    main()
