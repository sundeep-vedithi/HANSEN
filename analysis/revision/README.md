# Analyses Added at Revision

These scripts reproduce the analyses added to the HANSEN resource article at revision. Each
script reads the HANSEN data archive and writes its results to one output folder. The results
reported in the article are in `expected/`, so a new run can be compared with them file by file.

| Script | What it measures | Article items |
|---|---|---|
| `01_lowconf.py` | Proportion of residues below a pLDDT of 70 in every monomer model, the position and length of low-confidence segments, and their distribution across the priority tiers and essentiality classes | Supplementary Note SN5, Fig. 8, Tables S31 and S32 |
| `02_pocket_validation.py` | Recovery of the ligand sites of the experimental template assemblies by the predicted pockets, after superposing each template chain on the HANSEN monomer | Supplementary Note SN6, Fig. S9, Table S33 |
| `03_tps.py` | The four-component Target Priority Score, the recovery benchmark, the paired bootstrap against annotation alone, the annotation-depth controls and the sensitivity of the ranking to the weights | Methods and Results, Supplementary Note SN3.3, Table S26 |
| `04_agreement.py` | Highest, median and lowest pairwise TM-score among the four predictors for every protein | Fig. S10, Table S34 |
| `05_ligand_placement.py` | Closest heavy-atom distance from each template-derived ligand to the protein, and interface-confidence availability by construction method | Supplementary Note SN4.5 |
| `05b_ligand_classes.py` | The same distances summarised by ligand class (organic ligand, metal or monatomic ion, small inorganic ion) and by construction method | Supplementary Note SN4.5, Discussion |
| `06_figures.py` | Draws Fig. 8, Fig. S9 and Fig. S10 from the outputs of scripts 01, 02 and 04 | Fig. 8, Figs S9 and S10 |

## Inputs

Scripts 01, 02, 04 and 05 read the HANSEN data archive, version 1.0 (DOI to be added). Extract
every `HANSEN_*.tar.gz` archive into one folder, which then holds the site's `static/` tree, and
decompress the database into the same folder.

```bash
mkdir hansen-data && cd hansen-data
for f in ../HANSEN_*.tar.gz; do tar -xzf "$f"; done
gunzip -c ../HANSEN_database_20261129.sqlite.gz > protein_characteristics.db
```

Script 02 also needs the PDB template assemblies, which the archive holds under
`static/reconstructed_oligomers/template_assemblies_cache/`.

Script 03 reads `data/target_prioritisation_submitted.tsv`, the prioritisation table with the
five-component score and all component values as they stood when the article was submitted. The
script re-expresses that score with the constant binding-site term removed and confirms that the
ranking and the tiers are unchanged.

## Running the Scripts

Python 3.10 or later is required, with numpy for every script, Biopython for script 02, scipy for
script 03 and matplotlib for script 06.

```bash
export HANSEN_ROOT=/path/to/hansen-data          # folder that holds static/
export HANSEN_DB=$HANSEN_ROOT/protein_characteristics.db
export HANSEN_OUT=revision-analysis              # results are written here
python 01_lowconf.py
python 02_pocket_validation.py
python 03_tps.py
python 04_agreement.py
python 05_ligand_placement.py
python 05b_ligand_classes.py
HANSEN_FIG_OUT=figures python 06_figures.py
```

The summary files written to `HANSEN_OUT` (`*_summary.json`, `ligand_placement_byclass.json` and
`tps_results.json`) should match the files of the same name in `expected/`.

## Scope

The structure models themselves were generated with the Seq3D workflow, which is reported
separately and is not part of this repository. These scripts analyse the models as distributed in
the data archive. All values are computational predictions intended for hypothesis generation and
must not be used for clinical, diagnostic or therapeutic decisions.
