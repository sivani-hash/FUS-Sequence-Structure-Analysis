# PyMOL rendering script for human FUS sequence-to-structure project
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
