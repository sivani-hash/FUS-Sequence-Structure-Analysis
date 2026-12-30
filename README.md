# Comparative Sequence-to-Structure Analysis of Human FUS: Phase Separation, Conservation, and ALS Genetics

## Project Overview
### Aim
To computationally quantify evolutionary conservation, thermodynamic disorder features, and human ALS6 genetic variants across 221 vertebrate homologs of the human RNA-binding protein **FUS**, and map those sequence patterns onto 3D experimental and AlphaFold structures in PyMOL.

### Data Source
Reference sequences, annotations, homologs, and 3D structures were retrieved from UniProtKB, RCSB PDB, and AlphaFold DB (see [`data/`](data/)):
* **Canonical Reference:** Human FUS (`UniProtKB: P35637`, 526 aa), with 17 domain/bias annotations and 23 documented natural variants (19 linked to ALS6).
* **Homolog Screening Pool:** 18,700 Metazoa reference-proteome entries carrying Pfam `PF00641` (RanBP2-type zinc finger), filtered via `NCBI BLAST+ 2.17.0+` (`1,500` raw hits) down to **221 deduplicated vertebrate FUS orthologs** (`60.0% to 100.0%` sequence identity across 7 taxonomic clades: 138 Mammalia, 40 Actinopterygii, 26 Reptilia, 10 Amphibia, 5 Aves, 1 Sarcopterygii, and 1 Chondrichthyes).
* **3D Structures:** Full-length AlphaFold model [`AF-P35637-F1`](data/structures/AF-P35637-F1.pdb) (526 aa), NMR complex [`6GBM`](data/structures/6GBM.pdb) (FUS RRM bound to stem-loop RNA), and X-ray complex [`4FDD`](data/structures/4FDD.pdb) (2.30 Å resolution, FUS PY-NLS bound to Karyopherin-$\beta 2$).

### Biological Question
How does FUS maintain tightly conserved folded domains for RNA binding while keeping its N-terminal low-complexity domain unfolded for phase separation across 221 vertebrate species, and where do human ALS6 mutations localize across these ordered and disordered 3D structures?

## Key Findings
![FUS Sequence-to-Structure Profile](figures/fus_sequence_to_structure_profile.png)
*Fig 1: Per-residue Shannon entropy across 221 vertebrate FUS homologs (top, with human ALS6 sites marked in red), 21-aa Kyte-Doolittle hydropathy (middle), and disorder-promoting spacer (`G/S/Q/P/E/K`) vs. Tyrosine (`Y`) aromatic sticker composition (bottom).*

| FUS Region (Human Coordinates) | State | Mean Shannon Entropy ($H$) | Invariant Sites (`gap < 10%`) | Hydropathy (KD, $N = 221$) | `G/S/Q/P` Spacers ($N = 221$) | Tyrosine (`Y`) Count ($N = 221$) |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| **N-term Prion-Like LCD** (`1 to 164`) | Disordered | `0.6763` bits | 11 / 164 (`6.7%`) | `-1.411 ± 0.086` | **`71.4% ± 2.5%`** | **`24.0 ± 1.0`** (`7.1 ± 0.6` aa spacing) |
| **RGG1** (`165 to 284`) | Disordered | `0.4832` bits | 4 / 120 (`3.3%`) | `-1.461 ± 0.122` | `64.2% ± 3.8%` | `4.5 ± 0.9` |
| **RRM** (`285 to 371`) | **Folded** | **`0.1318`** bits | 31 / 87 (`35.6%`) | **`-0.385 ± 0.049`** | `22.6% ± 0.9%` | `2.0 ± 0.2` |
| **RGG2 Linker** (`372 to 421`) | Disordered | `0.2811` bits | 12 / 50 (`24.0%`) | `-1.106 ± 0.091` | `69.0% ± 2.6%` | `0.7 ± 0.5` |
| **RanBP2 ZnF** (`422 to 453`) | **Folded** | **`0.1747`** bits | **21 / 32 (`65.6%`)** | `-1.430 ± 0.087` | `22.6% ± 1.5%` | `0.0 ± 0.0` |
| **RGG3** (`454 to 497`) | Disordered | `0.3367` bits | 4 / 44 (`9.1%`) | `-1.396 ± 0.250` | `56.5% ± 3.2%` | `2.0 ± 1.3` |
| **C-term PY-NLS** (`498 to 526`) | Coupled-folding | `0.3217` bits | 0 / 29 (`0.0%`) | `-2.130 ± 0.343` | `40.2% ± 4.6%` | `1.0 ± 0.5` |

![FUS Domain Conservation and Cross-Species Recipe](figures/fus_domain_and_recipe_summary.png)
*Fig 2: Mean Shannon entropy by domain relative to ALS6 variant sites (A) and cross-species (`N = 221`) preservation of `G/S/Q/P` spacer fraction and Tyrosine sticker count (B).*

* **Folded vs. Disordered Conservation:** The folded `RRM` (`0.1318` bits, `0.26%` gaps) and `RanBP2 ZnF` (`0.1747` bits, `0.0%` gaps) average `0.1433` bits overall, whereas disordered regions average `0.5088` bits. The N-terminal prion-like LCD (`0.6763` bits) shows **5.1x higher Shannon entropy** than the `RRM`.
* **Conserved Phase-Separation Recipe:** Although the N-terminal LCD varies in length (`173.0 ± 17.2` aa) and exact residue identity across vertebrates, all 221 species preserve low hydropathy (`KD = -1.411 ± 0.086`, keeping the unfolded state thermodynamically favorable in water), **`71.4% ± 2.5%` `G/S/Q/P` spacers**, and **`24.0 ± 1.0` Tyrosine (`Y`) stickers spaced `7.1 ± 0.6` residues apart**.
* **Methodological Note on BLAST Masking:** Default `blastp` compositional filtering truncates the low-complexity N-terminal region (`1 to 261`). Running `blastp` with `-comp_based_stats 0 -seg no` and filtering at `E <= 1e-50`, query coverage `>= 85%`, identity `>= 60%`, and length `420 to 620` aa cleanly retains all 221 vertebrate FUS orthologs while excluding `TAF15` and `EWSR1` paralogs (`1,002` hits dropped).

### 3D Structural Mapping (`PyMOL`)
| Full-Length AlphaFold (`AF-P35637-F1`) | Folded RRM + Stem-Loop RNA (`6GBM`) | PY-NLS + Karyopherin-$\beta 2$ (`4FDD`) |
| :---: | :---: | :---: |
| ![AlphaFold Full-Length FUS](figures/pymol_fus_alphafold_domains.png) | ![6GBM RRM-RNA Interface](figures/pymol_6gbm_rrm_rna_entropy.png) | ![4FDD PY-NLS Pocket](figures/pymol_4fdd_pynls_als6_entropy.png) |

* **RNA-Binding Core (`6GBM`):** Mapping 221-species Shannon entropy onto `B-factor` values shows that the **29 RRM residues within `4.5 Å` of stem-loop RNA** have a mean entropy of **`0.0720` bits**, compared to `0.2016` bits (`2.8x` higher) across the remaining 73 residues.
* **ALS6 Nuclear-Import Hotspots (`4FDD`):** All 19 UniProt ALS6 mutations fall outside the folded `RRM`/`ZnF` cores yet average **`97.23%` vertebrate identity** (`0.1825` bits). In `4FDD`, **9 out of 9 resolved ALS6 positions** (`507 to 526`, including `P525L`, `R521C/G/H`, `R514G/S`) physically contact Karyopherin-$\beta 2$ within `4.5 Å` (mean `3.25 Å`, `0.1861` bits), whereas variable non-ALS residues (`E516` at `6.10 Å`, `H = 1.080`; `D520` at `6.88 Å`, `H = 0.468`) face outward into solvent.

## Repository Contents
* **Reference Data & Structures:** [`data/reference/`](data/reference/), [`data/structures/`](data/structures/), [`data/structures/mapped/`](data/structures/mapped/)
* **BLAST Hits & MAFFT Alignment:** [`data/blast/fus_homologs_filtered.fasta`](data/blast/fus_homologs_filtered.fasta), [`data/blast/fus_blast_hits.csv`](data/blast/fus_blast_hits.csv), [`data/alignment/fus_homologs_aligned.fasta`](data/alignment/fus_homologs_aligned.fasta)
* **Quantitative Analysis Tables:** [`data/analysis/fus_per_residue_scores.csv`](data/analysis/fus_per_residue_scores.csv), [`data/analysis/fus_domain_summary.csv`](data/analysis/fus_domain_summary.csv), [`data/analysis/fus_variants_scored.csv`](data/analysis/fus_variants_scored.csv), [`data/analysis/fus_3d_contacts.json`](data/analysis/fus_3d_contacts.json)
* **Pipeline Scripts:** [`00_fetch_reference.py`](scripts/00_fetch_reference.py), [`01_blast_fetch.py`](scripts/01_blast_fetch.py), [`02_align_and_score.py`](scripts/02_align_and_score.py), [`03_plot_figures.py`](scripts/03_plot_figures.py), [`04_pymol_map.py`](scripts/04_pymol_map.py), [`render_fus.pml`](scripts/render_fus.pml)
* **Figures:** [`figures/`](figures/)
* **Hands-On Practice Outputs:** [`practice/`](practice/)
* **Resume Metrics Handoff:** [`RESUME_METRICS_HANDOFF.md`](RESUME_METRICS_HANDOFF.md)

## Installation & Reproducibility
```powershell
pip install -r requirements.txt
```
*(External CLI prerequisites: `NCBI BLAST+` in `tools/blast+/bin/`, `MAFFT 7.526` auto-downloaded on Windows by `02_align_and_score.py`, and Schrödinger `PyMOL`.)*

### Workflow Steps
1. Fetch canonical human FUS (`P35637`), annotated domains, natural variants, and 3D PDB/AlphaFold models using [`scripts/00_fetch_reference.py`](scripts/00_fetch_reference.py).
2. Index the 18,700-sequence Metazoa `PF00641` reference database, run local `blastp`, and filter down to 221 deduplicated vertebrate homologs using [`scripts/01_blast_fetch.py`](scripts/01_blast_fetch.py).
3. Perform Multiple Sequence Alignment (MSA) with `MAFFT 7.526` (`1,417` columns) and score Shannon entropy, hydropathy, `G/S/Q/P` spacers, Tyrosine spacing, and ALS6 variant conservation using [`scripts/02_align_and_score.py`](scripts/02_align_and_score.py).
4. Generate the conservation and domain-summary figures using [`scripts/03_plot_figures.py`](scripts/03_plot_figures.py).
5. Compute heavy-atom interface contacts, annotate PDB `B-factor` columns, and render the 3D `PyMOL` scenes using [`scripts/04_pymol_map.py`](scripts/04_pymol_map.py).

```powershell
py scripts/00_fetch_reference.py
py scripts/01_blast_fetch.py
py scripts/02_align_and_score.py
py scripts/03_plot_figures.py
py scripts/04_pymol_map.py
```

## Future Directions & Limitations
* **Phylogenetic Weighting:** Unweighted Shannon entropy treats all 221 vertebrate species equally (`138` mammals vs. `40` bony fishes). Applying phylogenetic sequence weights or clade-balanced subsampling would reduce mammalian sampling bias.
* **Dynamic IDR Sampling:** The AlphaFold model represents a single static conformer rather than a thermodynamic ensemble. Enhanced-sampling Molecular Dynamics (MD) simulations are needed to test how ALS6 variants alter N-terminal droplet compaction or Karyopherin-$\beta 2$ unbinding kinetics.
* **Variant Coverage & Licensing:** Variant analysis covers the 23 curated UniProtKB natural variants rather than the full ClinVar catalog. In `PyMOL`, `6GBM` and `4FDD` renders include the evaluation watermark until an Educational license file is installed prior to running `04_pymol_map.py`.
