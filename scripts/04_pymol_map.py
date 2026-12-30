"""
Step 4B: Map 221-species evolutionary scores onto 3D structures and render in PyMOL.

What this script does:
1. Reads per-residue Shannon entropy (221-vertebrate MSA) and variant annotations.
2. Computes exact 3D heavy-atom contact distances in experimental PDB structures:
   - 6GBM (NMR): FUS RRM (chain B) residues <= 4.5 A from stem-loop RNA (chain A).
   - 4FDD (X-ray 2.3 A): FUS PY-NLS (chain B) residues <= 4.5 A from Kap-beta2 (chain A).
3. Writes entropy-annotated PDB copies under data/structures/mapped/ (storing Shannon
   entropy in the B-factor column for PyMOL `spectrum b` coloring).
4. Generates scripts/render_fus.pml and runs Schrödinger PyMOL CLI (`-cq`) to render
   three 300-dpi PNG figures in figures/ plus an interactive session (.pse).
"""

from __future__ import annotations

import csv
import json
import os
import subprocess
from pathlib import Path
import numpy as np
from Bio.PDB import PDBIO, PDBParser


ROOT_DIR = Path(__file__).resolve().parent.parent
ANALYSIS_DIR = ROOT_DIR / "data" / "analysis"
STRUCT_DIR = ROOT_DIR / "data" / "structures"
MAPPED_DIR = STRUCT_DIR / "mapped"
FIG_DIR = ROOT_DIR / "figures"
PML_PATH = ROOT_DIR / "scripts" / "render_fus.pml"

PER_RES_CSV = ANALYSIS_DIR / "fus_per_residue_scores.csv"
CONTACTS_JSON = ANALYSIS_DIR / "fus_3d_contacts.json"


def find_pymol_exe() -> Path:
    """Locate Schrödinger PyMOL CLI executable on Windows."""
    local_app = Path(os.environ.get("LOCALAPPDATA", ""))
    candidates = [
        local_app / "Schrodinger" / "PyMOL2" / "Scripts" / "pymol.exe",
        Path("C:/Program Files/Schrodinger/PyMOL2/Scripts/pymol.exe"),
    ]
    for path in candidates:
        if path.exists():
            return path
    raise FileNotFoundError(
        "PyMOL CLI executable not found. Install PyMOL from https://pymol.org first."
    )


def load_residue_scores() -> dict[int, dict]:
    """Load per-residue entropy and variant annotations keyed by 1-based position."""
    scores: dict[int, dict] = {}
    with PER_RES_CSV.open("r", encoding="utf-8") as handle:
        for row in csv.DictReader(handle):
            pos = int(row["position"])
            scores[pos] = {
                "entropy": float(row["shannon_entropy_bits"]),
                "match_pct": float(row["human_match_pct"]),
                "variants": row["variants"],
                "als6": row["als6_variant"] == "True",
            }
    return scores


def write_entropy_pdb(
    src_pdb: Path,
    dst_pdb: Path,
    fus_chain_id: str,
    scores: dict[int, dict],
    first_model_only: bool = False,
) -> None:
    """Write a PDB copy with 221-species Shannon entropy stored in the B-factor column."""
    parser = PDBParser(QUIET=True)
    structure = parser.get_structure(src_pdb.stem, str(src_pdb))
    if first_model_only and len(structure) > 1:
        for model_id in [m.id for m in list(structure)[1:]]:
            structure.detach_child(model_id)

    for model in structure:
        for chain in model:
            for residue in chain:
                b_val = 0.0
                if chain.id == fus_chain_id and residue.id[0] == " ":
                    pos = residue.id[1]
                    if pos in scores:
                        b_val = scores[pos]["entropy"]
                for atom in residue:
                    atom.set_bfactor(round(b_val, 4))

    io = PDBIO()
    io.set_structure(structure)
    io.save(str(dst_pdb))


def compute_3d_contacts(scores: dict[int, dict]) -> dict:
    """Quantify RNA-interface (6GBM) and Kap-beta2-interface (4FDD) conservation."""
    parser = PDBParser(QUIET=True)

    # 1. 6GBM: FUS RRM (Chain B) contacts to stem-loop RNA (Chain A)
    m6 = parser.get_structure("6GBM", str(STRUCT_DIR / "6GBM.pdb"))[0]
    rna_atoms = [a for r in m6["A"] for a in r.get_atoms() if a.element != "H"]
    rna_contacts, rna_noncontacts = [], []
    for res in m6["B"]:
        if res.id[0] != " " or res.id[1] not in scores:
            continue
        pos = res.id[1]
        b_atoms = [a for a in res.get_atoms() if a.element != "H"]
        min_d = min(a - b for a in b_atoms for b in rna_atoms)
        ent = scores[pos]["entropy"]
        if min_d <= 4.5:
            rna_contacts.append({"pos": pos, "res": res.get_resname(), "min_dist_A": round(float(min_d), 2), "entropy": ent})
        else:
            rna_noncontacts.append({"pos": pos, "res": res.get_resname(), "min_dist_A": round(float(min_d), 2), "entropy": ent})

    # 2. 4FDD: FUS PY-NLS (Chain B, 507-526) contacts to Karyopherin-beta2 (Chain A)
    m4 = parser.get_structure("4FDD", str(STRUCT_DIR / "4FDD.pdb"))[0]
    kap_atoms = [a for r in m4["A"] if r.id[0] == " " for a in r.get_atoms() if a.element != "H"]
    pynls_rows = []
    for res in m4["B"]:
        if res.id[0] != " ":
            continue
        pos = res.id[1]
        b_atoms = [a for a in res.get_atoms() if a.element != "H"]
        min_d = min(a - b for a in b_atoms for b in kap_atoms)
        info = scores[pos]
        pynls_rows.append(
            {
                "pos": pos,
                "res": res.get_resname(),
                "min_dist_A": round(float(min_d), 2),
                "in_contact_4_5A": bool(min_d <= 4.5),
                "entropy": info["entropy"],
                "match_pct": info["match_pct"],
                "als6": info["als6"],
                "variants": info["variants"],
            }
        )

    als6_in_4fdd = [r for r in pynls_rows if r["als6"]]
    als6_touching = [r for r in als6_in_4fdd if r["in_contact_4_5A"]]
    non_als_exposed = [r for r in pynls_rows if not r["als6"] and not r["in_contact_4_5A"]]

    summary = {
        "6GBM_rrm_rna": {
            "contact_cutoff_A": 4.5,
            "contact_residue_count": len(rna_contacts),
            "contact_mean_entropy_bits": round(float(np.mean([r["entropy"] for r in rna_contacts])), 4),
            "noncontact_residue_count": len(rna_noncontacts),
            "noncontact_mean_entropy_bits": round(float(np.mean([r["entropy"] for r in rna_noncontacts])), 4),
        },
        "4FDD_pynls_kapbeta2": {
            "total_pynls_residues_resolved": len(pynls_rows),
            "als6_positions_resolved": len(als6_in_4fdd),
            "als6_positions_contacting_kapbeta2": len(als6_touching),
            "als6_mean_min_dist_A": round(float(np.mean([r["min_dist_A"] for r in als6_in_4fdd])), 2),
            "als6_mean_entropy_bits": round(float(np.mean([r["entropy"] for r in als6_in_4fdd])), 4),
            "solvent_exposed_non_als_residues": non_als_exposed,
            "per_residue": pynls_rows,
        },
    }
    CONTACTS_JSON.write_text(json.dumps(summary, indent=2), encoding="utf-8")
    return summary


def write_pml_script() -> None:
    """Write a readable, self-contained PyMOL script (.pml) for all 3 structural renders."""
    pml = """# PyMOL rendering script for human FUS sequence-to-structure project
# Run from repo root via: pymol -cq scripts/render_fus.pml
# Or open PyMOL GUI -> File -> Run Script... -> select scripts/render_fus.pml

# Global clean publication-style rendering settings
bg_color white
set ray_opaque_background, 1
set antialias, 2
set ray_shadows, 0
set ambient, 0.45
set direct, 0.65
set specular, 0.15
set cartoon_fancy_helices, 1
set cartoon_smooth_loops, 1
set surface_quality, 1

# ==============================================================================
# Scene 1: Full-length AlphaFold FUS (AF-P35637-F1) — Folded Core vs Disordered Tail
# ==============================================================================
delete all
load data/structures/mapped/AF-P35637-F1_entropy.pdb, fus_af
hide everything, fus_af
show cartoon, fus_af

# Disordered regions as smooth ribbons vs folded RNA-binding core
set cartoon_tube_radius, 0.42, fus_af and (resi 1-284+372-421+454-526)
color tv_orange, fus_af and resi 1-164
color wheat, fus_af and (resi 165-284+372-421+454-497)
color marine, fus_af and resi 285-371
color teal, fus_af and resi 422-453
color magenta, fus_af and resi 498-526

# Highlight the ~24 Tyrosine (Y) aromatic stickers in the N-term LCD
select lcd_tyr_stickers, fus_af and resi 1-164 and resn TYR
show sticks, lcd_tyr_stickers
color gold, lcd_tyr_stickers
set stick_radius, 0.22, lcd_tyr_stickers

# Highlight the 4 conserved Cys ligands in the folded RanBP2 Zinc Finger
select znf_cys, fus_af and resi 422-453 and resn CYS
show sticks, znf_cys
color yelloworange, znf_cys

# Highlight ALS6 mutation sites (CA spheres) in RGG1 & C-term PY-NLS
select als6_hotspots, fus_af and (resi 191+216+225+230+234+244+507+514+515+518+521+522+524+525+526) and name CA
show spheres, als6_hotspots
color firebrick, als6_hotspots
set sphere_scale, 1.35, als6_hotspots

deselect
orient fus_af
zoom fus_af, 5
ray 1600, 1200
png figures/pymol_fus_alphafold_domains.png, dpi=300

# ==============================================================================
# Scene 2: Experimental NMR 6GBM — Folded FUS RRM Bound to Stem-Loop RNA
# B-factor = 221-species Shannon entropy (blue = strictly conserved, red = variable)
# ==============================================================================
delete all
load data/structures/mapped/6GBM_model1_entropy.pdb, rrm_rna
hide everything, rrm_rna

# FUS RRM (chain B): cartoon + translucent surface colored by evolutionary entropy
show cartoon, rrm_rna and chain B
show surface, rrm_rna and chain B
set transparency, 0.68, rrm_rna and chain B
spectrum b, marine_white_firebrick, rrm_rna and chain B, minimum=0.0, maximum=0.9

# Stem-loop RNA ligand (chain A)
show cartoon, rrm_rna and chain A
show sticks, rrm_rna and chain A
set cartoon_nucleic_acid_mode, 4
set cartoon_ring_mode, 3
color brightorange, rrm_rna and chain A
set stick_radius, 0.16, rrm_rna and chain A

deselect
orient rrm_rna
zoom rrm_rna, 4
ray 1600, 1200
png figures/pymol_6gbm_rrm_rna_entropy.png, dpi=300

# ==============================================================================
# Scene 3: Experimental X-ray 4FDD — FUS PY-NLS Docked on Karyopherin-beta2
# B-factor on PY-NLS (chain B) = 221-species Shannon entropy
# ==============================================================================
delete all
load data/structures/mapped/4FDD_entropy.pdb, kap_nls
hide everything, kap_nls

# Karyopherin-beta2 receptor cradle (chain A): clean translucent pale-gray cartoon (fast, zero clipping artifacts)
show cartoon, kap_nls and chain A
color gray80, kap_nls and chain A
set cartoon_transparency, 0.65, kap_nls and chain A

# FUS PY-NLS peptide (chain B, 507-526) colored by Shannon entropy (blue = conserved ALS6 anchors, red = variable E516/E523)
show cartoon, kap_nls and chain B
show sticks, kap_nls and chain B
set stick_radius, 0.25, kap_nls and chain B
spectrum b, marine_white_firebrick, kap_nls and chain B, minimum=0.0, maximum=1.0

# Highlight C-alpha spheres of ALS6 anchor positions inside the cradle
select pynls_als6, kap_nls and chain B and resi 507+514+515+518+521+522+524+525+526 and name CA
show spheres, pynls_als6
set sphere_scale, 0.45, pynls_als6

deselect
orient kap_nls and chain B
zoom kap_nls and chain B, 10
clip slab, 50
ray 1600, 1200
png figures/pymol_4fdd_pynls_als6_entropy.png, dpi=300
save data/structures/mapped/4FDD_scene.pse
"""
    PML_PATH.write_text(pml.strip() + "\n", encoding="utf-8")


def main() -> None:
    MAPPED_DIR.mkdir(parents=True, exist_ok=True)
    FIG_DIR.mkdir(parents=True, exist_ok=True)

    scores = load_residue_scores()
    contacts = compute_3d_contacts(scores)

    write_entropy_pdb(
        STRUCT_DIR / "AF-P35637-F1.pdb",
        MAPPED_DIR / "AF-P35637-F1_entropy.pdb",
        fus_chain_id="A",
        scores=scores,
    )
    write_entropy_pdb(
        STRUCT_DIR / "6GBM.pdb",
        MAPPED_DIR / "6GBM_model1_entropy.pdb",
        fus_chain_id="B",
        scores=scores,
        first_model_only=True,
    )
    write_entropy_pdb(
        STRUCT_DIR / "4FDD.pdb",
        MAPPED_DIR / "4FDD_entropy.pdb",
        fus_chain_id="B",
        scores=scores,
    )

    write_pml_script()
    pymol_exe = find_pymol_exe()
    subprocess.run([str(pymol_exe), "-cq", str(PML_PATH.relative_to(ROOT_DIR))], cwd=str(ROOT_DIR), check=True)

    r6 = contacts["6GBM_rrm_rna"]
    r4 = contacts["4FDD_pynls_kapbeta2"]
    print(
        f"6GBM RRM-RNA interface (<=4.5 A): {r6['contact_residue_count']} contacts "
        f"(mean H={r6['contact_mean_entropy_bits']}) vs {r6['noncontact_residue_count']} non-contacts "
        f"(mean H={r6['noncontact_mean_entropy_bits']})"
    )
    print(
        f"4FDD PY-NLS-KapBeta2 interface: {r4['als6_positions_contacting_kapbeta2']}/{r4['als6_positions_resolved']} "
        f"ALS6 positions within 4.5 A (mean min dist={r4['als6_mean_min_dist_A']} A, mean H={r4['als6_mean_entropy_bits']})"
    )
    print("Rendered PyMOL PNGs in figures/")


if __name__ == "__main__":
    main()
