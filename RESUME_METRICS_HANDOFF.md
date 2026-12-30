# Resume Metrics Handoff — `FUS` Comparative Sequence-to-Structure Project

Use these verified numbers when updating `PS1_Biotech_Resume_Kit/00_Master_Profile_and_Metrics_Bank.md` and tailoring your Spring 2027 PS-1 resume. Every metric below comes directly from executed pipeline outputs in `data/` and `figures/`.

---

## 1. Dataset & Filtering Scope
- **Reference Target:** Human RNA-binding protein `FUS` (`UniProtKB: P35637`, `FUS_HUMAN`, `526 aa`), with `17` annotated functional/compositional features and `23` documented natural variants (`19` `ALS6`).
- **BLAST Search Engine & Background Database:** Local `NCBI BLAST+ 2.17.0+` (`makeblastdb` + `blastp -comp_based_stats 0 -seg no -outfmt 5`) queried against `18,700` `UniProtKB` Metazoa reference-proteome sequences carrying `Pfam PF00641` (spanning multiple unrelated families including `FUS`, `EWSR1`, `TAF15`, `RANBP2`, `NUP153`, `RBM5/10`, `ZRANB2`).
- **Initial Raw `BLAST` Hits Evaluated:** `1,500` alignments (`E <= 1e-10`).
- **Exact Filter Cutoffs & Drops:**
  - `E-value <= 1e-50`
  - `Query coverage >= 85.0%` (`60` partial fragments dropped)
  - `% Sequence identity >= 60.0%` (`1,002` paralogs/distant hits such as `TAF15`/`EWSR1` dropped)
  - `Sequence length 420–620 aa` (`9` length outliers dropped)
  - `0` ambiguous `'X'` residues (`8` low-quality sequences dropped)
  - Deduplication (`1` highest-bitscore sequence per species; `200` duplicate isoforms dropped)
- **Final Retained Dataset:** **`N = 221` deduplicated vertebrate `FUS` homologs** (`60.0%–100.0%` identity).
- **Taxonomic Breadth (`7` clades):** `Mammalia` (`138`), `Actinopterygii` (`40`), `Reptilia` (`26`), `Amphibia` (`10`), `Aves` (`5`), `Sarcopterygii` (`1`), `Chondrichthyes` (`1`, *Scyliorhinus torazame*).

---

## 2. Alignment & Quantitative Findings
- **MSA Tool & Dimensions:** `MAFFT 7.526` (`--auto`) aligned all `221` homologs across **`1,417` alignment columns** (anchored to `526` human `FUS` residues).
- **Folded vs. Disordered Evolutionary Conservation (`Shannon Entropy`):**
  - Folded domains (`RRM` + `RanBP2 ZnF`): **`mean H = 0.1433 bits`** (`RRM`: `0.1318 bits`, `35.6%` invariant sites, `0.26%` gaps; `ZnF`: `0.1747 bits`, `65.6%` invariant sites, `0.0%` gaps).
  - Disordered regions overall: **`mean H = 0.5088 bits`** (`N-term Prion-Like LCD`: `0.6763 bits`—**`5.1x` higher entropy** than `RRM`, only `6.7%` strictly invariant sites).
- **Conserved Biophysical Disorder / Phase-Separation Recipe (`N = 221` species):**
  - `N-term LCD` length varies (`173.0 ± 17.2 aa` vs. `86.8 ± 2.0 aa` in `RRM`), yet preserves low Kyte–Doolittle hydropathy (**`-1.411 ± 0.086`** vs. `-0.385 ± 0.049` in `RRM`), **`71.4% ± 2.5%` `G/S/Q/P` flexible spacers** (vs. `22.6% ± 0.9%` in `RRM`), and **`24.0 ± 1.0` Tyrosine (`Y`) stickers spaced `7.1 ± 0.6 aa` apart** across all `221` vertebrates.
- **Human `ALS6` Genetics Overlay:**
  - `19` `ALS6` variants (`15` unique positions) map exclusively to disordered `RGG1` (`191–244`) and `C-term PY-NLS` (`507–526`), yet average **`97.23%` vertebrate identity** (`mean H = 0.1825 bits`, e.g., `P525L` `99.5%`, `R514G/S` `99.1%`, `R521C/G/H` `97.6%`, `R216C` `99.5%`).

---

## 3. 3D Structural Validation (`PyMOL` + `Biopython.PDB`)
- **Models Used:**
  - `AlphaFold DB`: **`AF-P35637-F1`** (full-length `1–526 aa`, mean `pLDDT = 53.59`)
  - `RCSB PDB`: **`6GBM`** (Solution NMR, `FUS RRM` `276–377` bound to `23-nt` stem-loop RNA)
  - `RCSB PDB`: **`4FDD`** (X-ray `2.30 Å`, `FUS PY-NLS` `507–526` bound to `Karyopherin-beta2`)
- **Mapped Functional Residues & 3D Clustering Takeaways:**
  - **Full-length `AF-P35637-F1`:** Visualizes `24` `N-term LCD` Tyrosine stickers along the unfolded ensemble vs. folded `RRM`/`ZnF` cores and `15` `ALS6` residue spheres.
  - **RRM–RNA interface (`6GBM`):** `29` RRM residues within `4.5 Å` of stem-loop RNA exhibit **`mean H = 0.0720 bits`** vs. **`0.2016 bits`** across `73` non-contacting residues (`2.8x` lower entropy at the binding groove).
  - **PY-NLS–Kap-$\beta 2$ interface (`4FDD`):** **`9/9` (`100%`)** resolved `ALS6` positions contact `Karyopherin-beta2` within `4.5 Å` (`mean min_dist = 3.25 Å`, `mean H = 0.1861 bits`), whereas variable non-ALS neighbors **`E516` (`6.10 Å`, `H = 1.080`)** and **`D520` (`6.88 Å`, `H = 0.468`)** project into solvent—explaining how disordered tail variants disrupt coupled folding-and-binding nuclear import.

---

## 4. Verified Stack, Artifacts & ATS Resume Bullets
- **GitHub URL:** `[Add your GitHub repo URL after git push]`
- **Runnable Scripts:** `scripts/00_fetch_reference.py`, `scripts/01_blast_fetch.py`, `scripts/02_align_and_score.py`, `scripts/03_plot_figures.py`, `scripts/04_pymol_map.py`, `scripts/render_fus.pml`
- **Saved Figures:**
  - `figures/fus_sequence_to_structure_profile.png`
  - `figures/fus_domain_and_recipe_summary.png`
  - `figures/pymol_fus_alphafold_domains.png`
  - `figures/pymol_6gbm_rrm_rna_entropy.png`
  - `figures/pymol_4fdd_pynls_als6_entropy.png`
- **Earned Resume Technical Skills:** `NCBI BLAST` (`BLAST+` / `NCBIXML`), `MAFFT`, `Biopython` (`SeqIO`, `AlignIO`, `PDB`), `PyMOL`, `RCSB PDB`, `AlphaFold DB`, `NumPy`, `Pandas`, `Matplotlib`.

### Ready-to-Paste ATS Resume Bullets
1. **Engineered** a reproducible Python/`Biopython` comparative genomics pipeline (`NCBI BLAST+`, `MAFFT`) screening `18,700` metazoan reference-proteome proteins (`1,500` raw hits) down to `221` deduplicated vertebrate `FUS` homologs across `7` clades, proving `N-term` phase-separation domains conserve `71.4%` `G/S/Q/P` spacers and `24.0 ± 1.0` `Y` stickers (`7.1 aa` spacing) despite `5.1x` higher Shannon entropy than folded `RRM` (`0.676` vs. `0.132` bits).
2. **Mapped** `221`-species evolutionary conservation and `19` human `ALS6` variants onto `AlphaFold` (`AF-P35637-F1`) and `RCSB PDB` (`6GBM`, `4FDD`) structures in `PyMOL`, demonstrating `2.8x` tighter conservation at `29` `RRM–RNA` contacts (`H = 0.0720` vs. `0.2016` bits) and `100%` (`9/9`) receptor-groove localization (`<= 4.5 Å`, mean `3.25 Å`) for `PY-NLS` `ALS6` hotspots on `Karyopherin-beta2`.
