# Project Rules & Brief — High-Scale Structural Bioinformatics Mini-Project

## 1. Project Goal & Why It Matters for PS-1
Build and publish one reproducible, portfolio-ready **comparative sequence-to-structure bioinformatics pipeline** (`50+` homologs + 3D structural residue mapping) on GitHub.

- **Why this strengthens my PS-1 resume:** My current profile pairs a `9.07` CGPA (Applied Molecular Biology, BITS Pilani Dubai) with two small sequence projects (`5` and `9` sequences) and an upcoming enhanced-sampling Molecular Dynamics (`Brinker`) project starting `Feb 2027`. Completing this project closes two key gaps before Spring 2027 PS-1 applications:
  1. Scales my computational proof from `5–9` manually picked sequences up to an automated **`50+` homolog screen**.
  2. Bridges **1D sequence analysis** to **3D protein structure** ahead of my `Brinker` MD project, while legitimately earning `NCBI BLAST` and structural visualization (`PyMOL` / `PDB` / `AlphaFold`) on my Technical Skills section.

---

## 2. Selected Project Scope — Genetics & Phase-Separation Structure (`FUS`)
Bridges **evolutionary sequence analysis**, **biophysical disorder/phase-separation features**, **human ALS genetics**, and **3D structure (`AlphaFold` + `RCSB PDB` + `PyMOL`)**—aligned with BITS faculty research in transcription-factor phase separation and neurodegeneration while preparing directly for the `Feb 2027` `Brinker` MD project:

- **Target Protein:** Human RNA-binding protein **`FUS`** (contains both an N-terminal intrinsically disordered, phase-separating low-complexity domain and folded C-terminal RNA-binding domains `RRM` + `ZnF`, plus ALS-linked genetic variant sites).
- **Pipeline Scope:**
  - Automated `NCBI BLASTp` screen (`50+` deduplicated animal `FUS` homologs after `E-value`, query coverage, `% identity`, and length filtering).
  - `Clustal Omega` MSA + Python scoring comparing **evolutionary conservation (Shannon entropy)**, **thermodynamic/disorder sequence features** (hydrophobicity, `G/S/Q/P` disorder-promoting composition, `Y` aromatic sticker spacing), and **human ALS genetic variants** across folded vs. disordered regions.
  - 3D structural mapping in `PyMOL` combining full-length **`AlphaFold DB`** coordinates and an experimental **`RCSB PDB`** folded domain structure.

*(Earlier baseline extension options from `SARS-CoV-2-Phylogeny` and `Cheetah-MHC-Genomic-Analysis` were superseded at kickoff in favor of this `FUS` genetics-to-structure scope.)*

---

## 3. Target Technical Skills & Quality Standards
Only tools actually executed and documented in this repo may be added to my resume later:

- **Programmatic Homology Search:** `NCBI BLAST` (`BLASTp` or `BLASTn` via `Biopython.Blast.NCBIWWW` + `NCBIXML` or CLI `blast+`) with explicit `E-value`, query coverage, and `% identity` thresholds.
- **Python Pipeline:** Modular `.py` script(s) using `Biopython` (`SeqIO`, `AlignIO`), `NumPy`/`Pandas`, and `Matplotlib`/`Seaborn` (automated filtering, parsing, conservation/entropy scoring, and publication-clean plots).
- **Multiple Sequence Alignment & Structure:** `Clustal Omega` / `MAFFT` + 3D residue mapping in `PyMOL` using verified `RCSB PDB` and/or `AlphaFold DB` structures (export annotated, high-resolution structural PNG figures).
- **Portfolio-Grade GitHub Repo:** Concise `README.md` built for a non-coding biotech recruiter—biological question up front, pipeline summary, embedded quantitative plot + 3D `PyMOL` figure, exact reproduction instructions, and clear limitations.
- **Strict Integrity & Learning Rules:**
  - Zero fabricated numbers, fake hits, or unverified metrics.
  - Code must be clean, well-commented, and simple enough that I can explain every `BLAST` filter, parser loop, and `PyMOL` selection command from memory in a technical interview.

---

## 4. Final Metrics to Capture for My Resume (Return to `PS1/` Kit)
At completion, summarize these verified outputs in a `RESUME_METRICS_HANDOFF.md` file (and `Current Status` below) so I can update `PS1_Biotech_Resume_Kit/00_Master_Profile_and_Metrics_Bank.md`:

1. **Dataset & Filtering Scope:** Initial raw `BLAST` hits, final deduplicated homolog count retained (`N >= 50`), taxonomic breadth covered, and exact filter cutoffs (`E-value`, `% query coverage`, `% identity`, sequence length range).
2. **Alignment & Quantitative Findings:** Aligned residue/base length, conservation or polymorphism metric (e.g., `% conserved` functional motif, top variable/hypervariable site count, or Shannon entropy peaks), and clear biological takeaway.
3. **3D Structural Validation:** Exact `PDB ID` or `AlphaFold ID` used, specific domain/pocket/loop mapped in `PyMOL`, count of highlighted functional residues, and what the 3D spatial clustering reveals (e.g., surface exposure, cleavage accessibility, or binding-groove localization).
4. **Verified Stack & Artifacts:** Final public GitHub URL, runnable script filenames, saved figure paths (`README` thumbnails), confirmed new skill keywords (`NCBI BLAST`, `PyMOL`, `RCSB PDB` / `AlphaFold`), and 2 ATS-ready resume bullets (`[Action Verb] + [Method/Tool] + [Quantified Scope & Biological Outcome]`).

---

## Current Status
- **Last Updated**: 2026-12-30
- **Stage**: Step 5 complete — project finished end-to-end (`00`–`04` scripts, `2` `Matplotlib` figures, `3` `PyMOL` renders, `README.md`, `requirements.txt`, and `RESUME_METRICS_HANDOFF.md` verified); ready to push to GitHub (excluding `tools/` and raw multi-MB BLAST DB/XML files via `.gitignore`, while keeping `practice/` included).
