# Activity Cliff Scanner

A pipeline of three core scripts for detecting, enriching, and visualising **activity cliffs** — structurally similar compound pairs with large potency differences —  in ChEMBL using ECFP4 fingerprints, RDKit, and the ChEMBL 37 SQLite database.

Final output is an helpful dashboard ![dashboard](https://github.com/agiani99/Activity_Cliff_scanner/blob/main/Screenshot.png).



## Table of contents

1. [Scripts overview](#scripts-overview)
2. [Installation](#installation)
3. [Script 1 — `activity_cliff_scanner.py`](#script-1--activity_cliff_scannerpy)
4. [Script 2 — `cliff_enrich.py`](#script-2--cliff_enrichpy)
5. [Script 3 — `cliff_dashboard.py`](#script-3--cliff_dashboardpy)
6. [Recommended workflow](#recommended-workflow)
7. [Output column reference](#output-column-reference)
8. [Scientific notes](#scientific-notes)
9. [Transformation classification (Table 1)](#transformation-classification-table-1)
10. [Reproducing the paper numbers](#reproducing-the-paper-numbers)


## Scripts overview

```
activity_cliff_scanner.py   ──►  all_cliffs.csv
                                      │
                   cliff_enrich.py ◄──┘──► all_cliffs_enriched.csv
                                                      │
                          cliff_dashboard.py ◄────────┘──► dashboard.html
```


## Installation

Requires Python ≥ 3.9. Install all dependencies with:

```bash
pip install "rdkit>=2023.03" pandas numpy requests tqdm
```

**Strongly recommended**: download the ChEMBL 37 SQLite database (~30 GB uncompressed) for fastest, network-free operation:

```
https://ftp.ebi.ac.uk/pub/databases/chembl/ChEMBLdb/latest/
```

**Optional but highly recommended**: download SIFTS flat files for offline protein family classification and PDB structure annotation (see [cliff_enrich.py](#script-2--cliff_enrichpy)):

```bash
# Download to a local .\MAPS\ folder
cd MAPS
curl -O https://ftp.ebi.ac.uk/pub/databases/msd/sifts/flatfiles/csv/uniprot_pdb.csv.gz
curl -O https://ftp.ebi.ac.uk/pub/databases/msd/sifts/flatfiles/csv/pdb_chain_enzyme.csv.gz
curl -O https://ftp.ebi.ac.uk/pub/databases/msd/sifts/flatfiles/csv/pdb_chain_pfam.csv.gz
curl -O https://ftp.ebi.ac.uk/pub/databases/msd/sifts/flatfiles/csv/pdb_chain_uniprot.csv.gz
gzip -d *.gz
```



## Script 1 — `activity_cliff_scanner.py`

Scans ChEMBL assays and writes cliff pairs to CSV with incremental checkpointing.

### Data sources (in order of preference)

| Source             | Flag                 | Speed   | Network  |
| ------------------ | -------------------- | ------- | -------- |
| ChEMBL 37 SQLite   | `--sqlite PATH`    | Fastest | None     |
| Pre-exported CSV   | `--input-csv FILE` | Fast    | None     |
| ChEMBL REST API    | *(default)*        | Slow    | Required |
| Built-in demo data | `--demo`           | Instant | None     |

### Usage

```bash
# Full ChEMBL 37, EGFR only — recommended first run
python activity_cliff_scanner.py \
    --sqlite "C:/path/to/chembl_37_sqlite" \
    --target CHEMBL279 \
    --output EGFR_cliffs.csv

# All targets — full proteome scan (hours)
python activity_cliff_scanner.py \
    --sqlite "C:/path/to/chembl_37_sqlite" \
    --output all_cliffs.csv

# Strictest filter: same-assay XC50 pairs only
python activity_cliff_scanner.py \
    --sqlite "C:/path/to/chembl_37_sqlite" \
    --xc50-only \
    --output all_cliffs_strict.csv

# Middle ground: same assay-type (B↔B or F↔F) — affects pct_fallback cliffs only
python activity_cliff_scanner.py \
    --sqlite "C:/path/to/chembl_37_sqlite" \
    --same-assay-type \
    --output all_cliffs_typed.csv

# Threshold sensitivity: relax similarity to 0.90 (XC50 same-assay pairs only).
# WARNING: very memory-hungry on the full proteome (~27 GB RAM per process in our run).
# Run ONE process at a time and never point two runs at the same --output file.
python activity_cliff_scanner.py \
    --sqlite "C:/path/to/chembl_37_sqlite" \
    --xc50-only --tanimoto 0.90 --resume \
    --output cliffs_tc090_xc50.csv

# Resume an interrupted run
python activity_cliff_scanner.py \
    --sqlite "C:/path/to/chembl_37_sqlite" \
    --resume \
    --output all_cliffs.csv

# Demo (validates pipeline, no data needed)
python activity_cliff_scanner.py --demo
```

### CLI flags

| Flag                        | Default                 | Description                                                                                                                                                                                                                                                                                                                                 |
| --------------------------- | ----------------------- | ------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| `--sqlite PATH`           | —                      | Path to ChEMBL`.db` file or directory                                                                                                                                                                                                                                                                                                     |
| `--input-csv FILE`        | —                      | Pre-exported activity CSV                                                                                                                                                                                                                                                                                                                   |
| `--demo`                  | —                      | Run on built-in example data                                                                                                                                                                                                                                                                                                                |
| `--target CHEMBL_ID`      | all targets             | Restrict to one ChEMBL target (e.g.`CHEMBL279`)                                                                                                                                                                                                                                                                                           |
| `--output FILE`           | `activity_cliffs.csv` | Output CSV path                                                                                                                                                                                                                                                                                                                             |
| `--tanimoto FLOAT`        | `0.95`                | ECFP4 Tanimoto cutoff                                                                                                                                                                                                                                                                                                                       |
| `--delta-pxic50 FLOAT`    | `2.0`                 | Minimum\|ΔpXC50\| in log units                                                                                                                                                                                                                                                                                                             |
| `--no-intermediate-check` | off                     | Skip Criterion 3 (faster, more pairs)                                                                                                                                                                                                                                                                                                       |
| `--xc50-only`             | off                     | Only XC50–XC50 same-assay pairs; disables pct_fallback entirely                                                                                                                                                                                                                                                                            |
| `--same-assay-type`       | off                     | pct_fallback only between matching assay types (B↔B, F↔F). This flag only contraints the `pct_fallback` cliffs.                                                                                                                                                                                                                                                                                 |
| `--max-records INT`       | 0 (unlimited)           | Cap rows fetched from SQLite or API                                                                                                                                                                                                                                                                                                         |
| `--resume`                | off                     | Restart from checkpoint; appends to existing CSV                                                                                                                                                                                                                                                                                            |
| `--cross-assay`           | off                     | Find XC50–XC50 pairs **across assays** on the same target. Uses each molecule's best pXC50 from any assay. Essential for well-characterised targets (e.g. EGFR, CA-II) where IC50s are spread across hundreds of assays from different papers. Without this flag, both compounds must be in the exact same assay — rarely satisfied. |
| `--min-confidence`        | `8`                   | Minimum ChEMBL assay confidence score. Default 8 = direct assay, single protein. Use`--min-confidence 7` when the target is a protein complex or heterodimer (most assays receive score 7 rather than 8).                                                                                                                                 |
| `--relax-quality`         | off                     | Skip the`potential_duplicate = 0` filter. ChEMBL sometimes over-flags replicated multi-lab measurements as duplicates. The `data_validity_comment` outlier filter is still applied.                                                                                                                                                     |
| `--chain-only`            | off                     | **Biomimetics mode**: only consecutive pXC50-sorted pairs per assay. Eliminates star topology. Use with `--delta-pxic50 < 1.5`.                                                                                                                                                                                                     |
| `--best-partner-only`     | off                     | Keep only the highest-SALI inactive partner per active compound per assay. Lighter than`--chain-only`.                                                                                                                                                                                                                                    |
| `--min-pxc50`             | none                    | Exclude compounds weaker than this pXC50 (e.g.`--min-pxc50 5.0` drops IC50 > 10 µM).                                                                                                                                                                                                                                                     |


### Biomimetics vs activity cliffs — pair-reduction modes

At low `--delta-pxic50` (e.g. 0.5) a focused series of N compounds generates up to
N(N−1)/2 pairs — each "active" compound paired with every less-active structural
neighbor (star topology). Three mechanisms control this:

| Mode         | Flag                    | Mechanism                            | Pairs produced |
| ------------ | ----------------------- | ------------------------------------ | -------------- |
| Unrestricted | *(none)*              | All pairwise combinations            | O(N²)         |
| Best-partner | `--best-partner-only` | Keep highest-SALI partner per active | ≤ N           |
| Chain        | `--chain-only`        | Consecutive pXC50 neighbours only    | ≤ N−1        |

**SALI** (Structure-Activity Landscape Index) = `|ΔpXC50| / (1 − Tanimoto)` is added as
a column to every output. Use it to distinguish:

- SALI > 10 → classic activity cliff (large potency jump, very similar structure)
- SALI 1–10 → biomimetic / gradual SAR region (small change gives modest gain)

**Recommended biomimetics run:**

```bash
python activity_cliff_scanner.py \
    --sqlite "C:/path/to/chembl_37_sqlite" \
    --target CHEMBL2608 \
    --tanimoto 0.85 \
    --delta-pxic50 0.5 \
    --chain-only \
    --min-pxc50 5.0 \
    --output CHEMBL2608_biomimetics.csv
```

## Script 2 — `cliff_enrich.py`

Post-hoc enrichment of the scanner output. Adds eight annotation columns (plus optional PDB columns) without re-running the scanner.

### Usage

```bash
# Full enrichment — SIFTS classification + SQLite + PDB annotation (recommended)
python cliff_enrich.py \
    --input all_cliffs.csv \
    --sqlite "C:/path/to/chembl_37_sqlite" \
    --maps-dir ".\MAPS" \
    --output all_cliffs_enriched.csv

# SIFTS offline only — no network, no SQLite (Tanimoto + protein class + PDB counts)
python cliff_enrich.py \
    --input all_cliffs.csv \
    --maps-dir ".\MAPS" \
    --no-compound-pdb \
    --output all_cliffs_enriched.csv

# Tanimoto + assay IDs only (fastest, no classification)
python cliff_enrich.py \
    --input all_cliffs.csv \
    --skip-protein-class --skip-transformations \
    --output all_cliffs_enriched.csv
```

### CLI flags

| Flag                      | Default                  | Description                                                                   |
| ------------------------- | ------------------------ | ----------------------------------------------------------------------------- |
| `--input FILE`          | required                 | Input cliff CSV from scanner                                                  |
| `--output FILE`         | `<input>_enriched.csv` | Output CSV                                                                    |
| `--sqlite PATH`         | —                       | ChEMBL SQLite for inactive assay IDs and protein class fallback               |
| `--maps-dir DIR`        | —                       | Directory with SIFTS flat files (see below)                                   |
| `--sifts FILE`          | —                       | Single SIFTS file for PDB structure counts only (superseded by`--maps-dir`) |
| `--skip-protein-class`  | off                      | Skip all protein class annotation                                             |
| `--skip-uniprot-family` | off                      | Skip UniProt SIMILARITY REST fallback                                         |
| `--no-compound-pdb`     | off                      | Skip per-compound RCSB search (faster; still annotates target PDB counts)     |
| `--skip-transformations` | off                     | Do not add `transformation_type` (the slowest step: one MCS per pair)          |
| `--classify-all`        | off                      | Classify transformations for all rows, not only XC50                          |
| `--transformations-only` | off                     | Only add/overwrite `transformation_type`; skip all other enrichment steps     |
| `--transformation-table PREFIX` | —                | Also write `PREFIX_table.csv` (Table 1) and `PREFIX_pairs.csv` (pairs + MCS features) |



## Script 3 — `cliff_dashboard.py`

Generates a **self-contained HTML dashboard** from the cliff CSV. No server required — open in any browser.

### Usage

```bash
# Top 200 pairs with 3D RMSD (~2 min)
python cliff_dashboard.py \
    --input all_cliffs_enriched.csv \
    --output dashboard.html

# Top 500, skip 3D (faster)
python cliff_dashboard.py \
    --input all_cliffs_enriched.csv \
    --top-n 500 --skip-3d \
    --output dashboard.html

# Single target, all pairs
python cliff_dashboard.py \
    --input all_cliffs_enriched.csv \
    --target CHEMBL279 --top-n 0 \
    --output EGFR_dashboard.html

# XC50-only pairs with 3D RMSD
python cliff_dashboard.py \
    --input all_cliffs_enriched.csv \
    --cliff-type XC50 --top-n 200 \
    --output dashboard_xc50.html
```

### CLI flags

| Flag                   | Default                    | Description                                                      |
| ---------------------- | -------------------------- | ---------------------------------------------------------------- |
| `--input FILE`       | required                   | Cliff CSV (scanner or enricher output)                           |
| `--output FILE`      | `<input>_dashboard.html` | Output HTML                                                      |
| `--top-n INT`        | 200                        | Pairs to render (0 = all; >500 makes large files)                |
| `--min-delta FLOAT`  | 2.0                        | Minimum\|ΔpXC50\|; NaN-delta pct_fallback pairs are always kept |
| `--target CHEMBL_ID` | all                        | Filter to one target                                             |
| `--cliff-type`       | `all`                    | `XC50`, `pct_fallback`, or `all`                           |
| `--skip-3d`          | off                        | Skip ETKDGv3 + MMFF conformer generation and RMSD                |


## Recommended workflow

```bash
# Step 1a: scan — classic activity cliffs (cross-assay, default delta=2.0)
python activity_cliff_scanner.py \
    --sqlite "C:/path/to/chembl_37_sqlite" \
    --cross-assay \
    --same-assay-type \
    --output all_cliffs.csv

# Step 1b: biomimetics / low-delta scan on a specific target
python activity_cliff_scanner.py \
    --sqlite "C:/path/to/chembl_37_sqlite" \
    --target CHEMBL1977 \
    --cross-assay \
    --tanimoto 0.85 --delta-pxic50 0.5 \
    --chain-only --min-pxc50 5.0 \
    --min-confidence 7 \
    --output CHEMBL1977_biomimetics.csv

# Step 2: enrich — SIFTS offline protein class + PDB annotation
python cliff_enrich.py \
    --input all_cliffs.csv \
    --sqlite "C:/path/to/chembl_37_sqlite" \
    --maps-dir ".\MAPS" \
    --no-compound-pdb \
    --output all_cliffs_enriched.csv

# Step 3: dashboard — XC50 pairs, top 200 with 3D RMSD
python cliff_dashboard.py \
    --input all_cliffs_enriched.csv \
    --cliff-type XC50 \
    --top-n 200 \
    --output dashboard_xc50.html
```

---

## Output column reference

### Scanner output (`all_cliffs.csv`)

| Column                          | Type  | Notes                                                                                                     |
| ------------------------------- | ----- | --------------------------------------------------------------------------------------------------------- |
| `active_chembl_id`            | str   | ChEMBL compound ID of the more potent molecule                                                            |
| `active_smiles`               | str   | Canonical SMILES of the**desalted parent** (largest organic fragment, neutralised; no counter-ions) |
| `active_pXC50`                | float | −log₁₀(IC50/EC50/Ki/Kd in M); ChEMBL`pchembl_value` preferred                                        |
| `active_value_nM`             | float | Raw potency in nM                                                                                         |
| `active_std_type`             | str   | IC50, EC50, Ki, Kd, etc.                                                                                  |
| `inactive_chembl_id`          | str   | ChEMBL compound ID of the less potent molecule                                                            |
| `inactive_smiles`             | str   | Canonical SMILES                                                                                          |
| `inactive_pXC50`              | float | Populated for XC50 pairs; NaN for pct_fallback                                                            |
| `inactive_value_nM`           | float | Raw potency in nM; NaN for pct_fallback                                                                   |
| `inactive_std_type`           | str   | Measurement type                                                                                          |
| `inactive_pct_activity`       | float | % inhibition at ~10 µM; pct_fallback only                                                                |
| `delta_pXC50`                 | float | \|active_pXC50 − inactive_pXC50\|; NaN for pct_fallback                                                  |
| `sali`                        | float | Structure-Activity Landscape Index =\|ΔpXC50\| / (1 − Tanimoto). High = true cliff; Low = biomimetic.   |
| `assay_chembl_id`             | str   | ChEMBL assay ID (renamed to`active_assay_chembl_id` by enricher)                                        |
| `target_chembl_id`            | str   | ChEMBL target ID                                                                                          |
| `target_name`                 | str   | Target preferred name                                                                                     |
| `target_organism`             | str   | e.g. Homo sapiens                                                                                         |
| `uniprot_id`                  | str   | UniProt accession(s); pipe-separated for multi-component targets                                          |
| `assay_confidence_score`      | int   | 8 or 9                                                                                                    |
| `active_n_tautomers`          | int   | Number of enumerated tautomers (RDKit, cap 64)                                                            |
| `active_tautomer_important`   | bool  | True if ≥ 2 tautomers                                                                                    |
| `inactive_n_tautomers`        | int   | —                                                                                                        |
| `inactive_tautomer_important` | bool  | —                                                                                                        |
| `active_charge_ph7`           | str   | Ionisable groups at pH 7 with pKa and expected charge                                                     |
| `inactive_charge_ph7`         | str   | —                                                                                                        |
| `cliff_type`                  | str   | `XC50` or `pct_fallback`                                                                              |

### Additional columns after `cliff_enrich.py`

| Column                       | Source                | Notes                                                                                             |
| ---------------------------- | --------------------- | ------------------------------------------------------------------------------------------------- |
| `sali`                     | Scanner               | Structure-Activity Landscape Index =\|ΔpXC50\| / (1−Tanimoto). In output from scanner directly. |
| `tanimoto_ecfp4`           | RDKit (enricher)      | ECFP4 Tanimoto similarity (4 d.p.) — added by cliff_enrich.py                                    |
| `active_assay_chembl_id`   | Renamed               | Assay of the active measurement                                                                   |
| `inactive_assay_chembl_id` | SQLite / same         | Assay of the inactive; differs for pct_fallback                                                   |
| `protein_class_l1`         | SIFTS / SQLite / REST | Enzyme, Membrane receptor, Nuclear receptor, Ion channel, Transporter                             |
| `protein_class_l2`         | SIFTS / SQLite / REST | **Kinase, Protease, GPCR, NHR, Phosphodiesterase, ...**                                     |
| `protein_class_l3`         | SIFTS / SQLite / REST | Serine Protease, Family A GPCR, Cyclic Nucleotide PDE, ...                                        |
| `protein_family`           | SIFTS / REST          | Protein Kinase, Metalloprotease, NHR ligand-binding domain, ...                                   |
| `n_target_pdb_structures`  | SIFTS                 | Count of PDB entries for target UniProt accession                                                 |
| `target_pdb_sample`        | SIFTS                 | Comma-separated list of first 5 PDB IDs                                                           |
| `active_compound_pdb`      | RCSB REST             | PDB ID where exact active compound is co-crystallised with target                                 |
| `active_pdb_resolution_A`  | RCSB REST             | Resolution (Å) of co-crystal structure                                                           |
| `active_pdb_method`        | RCSB REST             | X-RAY DIFFRACTION / ELECTRON MICROSCOPY / SOLUTION NMR                                            |
| `transformation_type`      | MCS rules (enricher)  | One structural-transformation label per pair, from the active compound's perspective; empty for non-XC50 rows unless `--classify-all` |

## External data — `--external-csv`

Analyse proprietary or non-ChEMBL data without any database access.

### Requirements

| Column         | Content                         | Notes                                                  |
| -------------- | ------------------------------- | ------------------------------------------------------ |
| SMILES         | Compound structure              | Required                                               |
| pChEMBL        | −log₁₀(IC50/EC50/Ki/Kd in M) | Required — pChEMBL units, NOT raw nM                  |
| Compound ID    | Molecule name / ID              | Optional — auto-generated (`EXT_00001`…) if absent |
| Target / Assay | Grouping key                    | Optional but strongly recommended (see below)          |

**The activity column must contain pChEMBL values (e.g. 8.3), not raw concentrations in nM.** Raw concentrations should be pre-converted: `pChEMBL = −log₁₀(IC50_M)`.

### Usage

```bash
# Auto-detect columns (tries common synonyms)
python activity_cliff_scanner.py \
    --external-csv my_data.csv \
    --output my_cliffs.csv

# Explicit column names (override auto-detection)
python activity_cliff_scanner.py \
    --external-csv my_data.csv \
    --smiles-col   "SMILES" \
    --activity-col "pChEMBL" \
    --id-col       "MOLECULE NAME" \
    --target-col   "TARGET NAME" \
    --output my_cliffs.csv

# With assay-level grouping (finer-grained than target)
python activity_cliff_scanner.py \
    --external-csv my_data.csv \
    --smiles-col   "SMILES" \
    --activity-col "pIC50" \
    --id-col       "Cpd_ID" \
    --assay-col    "Assay_ID" \
    --target-col   "Gene" \
    --output my_cliffs.csv

# Combine with any scanner flag
python activity_cliff_scanner.py \
    --external-csv my_data.csv \
    --smiles-col   "SMILES" \
    --activity-col "pChEMBL" \
    --id-col       "MOLECULE NAME" \
    --target-col   "TARGET NAME" \
    --tanimoto 0.85 --delta-pxic50 1.5 \
    --xc50-only \
    --output my_cliffs.csv
```

## Reproducing the paper numbers

```bash
# 1. Scan: XC50, same assay, ECFP4 Tc >= 0.95, |dpXC50| >= 2, confidence >= 8 -> 211 pairs / 140 targets
python activity_cliff_scanner.py --sqlite "C:/path/to/chembl_37_sqlite" --xc50-only --output all_cliffs.csv
# 2. Enrich
python cliff_enrich.py --input all_cliffs.csv --sqlite "C:/path/to/chembl_37_sqlite" --maps-dir ".\MAPS" --output all_cliffs_enriched.csv
# 3. Transformation table (Table 1)
python cliff_enrich.py --input all_cliffs_enriched.csv --transformations-only --transformation-table tx_all_cliffs --output all_cliffs_tx.csv
# 4. Dashboard with 3D RMSD
python cliff_dashboard.py --input all_cliffs_enriched.csv --cliff-type XC50 --output dashboard.html
```
