"""
Step 3: Align 221 FUS homologs with MAFFT and quantify conservation vs. disorder recipe.

What this script does:
1. Runs local MAFFT 7.526 (`--auto`) on the 221 deduplicated FUS homologs from Step 2
   (downloading MAFFT automatically if missing from tools/mafft).
2. Anchors alignment columns to canonical human FUS (P35637, residues 1..526).
3. Computes per-residue metrics across all 221 homologs:
   - Shannon entropy (bits; 0 = strictly invariant across vertebrates)
   - Conservation score (1 - H / log2(20))
   - % exact match to human residue and % alignment gaps
   - 21-aa sliding-window hydrophobicity (Kyte-Doolittle), disorder-promoting
     fraction (G/S/Q/P/E/K), and tyrosine (Y) sticker density
4. Compares the cross-species (N=221) biophysical recipe (length variability,
   hydrophobicity, G/S/Q/P spacer fraction, Y sticker count and Y-Y spacing) across
   folded domains (RRM, ZnF) vs. disordered regions (N-term LCD, RGG1/2/3, PY-NLS).
5. Overlays documented human natural variants (ALS6, FTLD, ETM4, VUS) onto the
   evolutionary conservation profile.
"""

from __future__ import annotations

import csv
import ctypes
import json
import math
import subprocess
import zipfile
from collections import Counter
from pathlib import Path
import numpy as np
import requests
from Bio import AlignIO


ROOT_DIR = Path(__file__).resolve().parent.parent
IN_FASTA = ROOT_DIR / "data" / "blast" / "fus_homologs_filtered.fasta"
VARIANTS_CSV = ROOT_DIR / "data" / "reference" / "fus_variants.csv"
ALIGN_DIR = ROOT_DIR / "data" / "alignment"
ANALYSIS_DIR = ROOT_DIR / "data" / "analysis"
MAFFT_BAT = ROOT_DIR / "tools" / "mafft" / "mafft-win" / "mafft.bat"
ALIGNED_FASTA = ALIGN_DIR / "fus_homologs_aligned.fasta"

MAFFT_WIN_URL = "https://mafft.cbrc.jp/alignment/software/mafft-7.526-win64-signed.zip"

# Kyte-Doolittle hydropathy scale (positive = hydrophobic core-forming, negative = hydrophilic)
KYTE_DOOLITTLE = {
    "I": 4.5, "V": 4.2, "L": 3.8, "F": 2.8, "C": 2.5, "M": 1.9, "A": 1.8,
    "G": -0.4, "T": -0.7, "S": -0.8, "W": -0.9, "Y": -1.3, "P": -1.6,
    "H": -3.2, "E": -3.5, "Q": -3.5, "D": -3.5, "N": -3.5, "K": -3.9, "R": -4.5,
}
DISORDER_PROMOTING = set("GSQPEK")
SPACER_RESIDUES = set("GSQP")
MAX_AA_ENTROPY = math.log2(20)  # ~4.3219 bits

# Functional region map anchored on human FUS (P35637, 526 aa)
FUS_REGIONS = [
    ("N-term Prion-Like LCD", 1, 164, False),
    ("RGG1 (Disordered)", 165, 284, False),
    ("RRM (Folded)", 285, 371, True),
    ("RGG2 Linker (Disordered)", 372, 421, False),
    ("RanBP2 ZnF (Folded)", 422, 453, True),
    ("RGG3 (Disordered)", 454, 497, False),
    ("C-term PY-NLS", 498, 526, False),
]


def to_short_path(path: Path) -> str:
    """Convert Windows paths with spaces into 8.3 short paths for batch tools."""
    resolved = str(path.resolve())
    buf = ctypes.create_unicode_buffer(512)
    res = ctypes.windll.kernel32.GetShortPathNameW(resolved, buf, 512)
    return buf.value if res else resolved


def ensure_mafft() -> Path:
    """Download signed Windows MAFFT 7.526 binary if not already present."""
    if not MAFFT_BAT.exists():
        zip_path = ROOT_DIR / "tools" / "mafft-7.526-win64-signed.zip"
        zip_path.parent.mkdir(parents=True, exist_ok=True)
        print("Downloading MAFFT 7.526 Windows binary...")
        resp = requests.get(MAFFT_WIN_URL, stream=True, timeout=180)
        resp.raise_for_status()
        with zip_path.open("wb") as handle:
            for chunk in resp.iter_content(chunk_size=1024 * 256):
                if chunk:
                    handle.write(chunk)
        with zipfile.ZipFile(zip_path, "r") as zf:
            zf.extractall(ROOT_DIR / "tools" / "mafft")
        zip_path.unlink(missing_ok=True)
    return MAFFT_BAT


def run_mafft() -> AlignIO.MultipleSeqAlignment:
    """Run MAFFT --auto on the filtered homolog FASTA and load alignment."""
    ALIGN_DIR.mkdir(parents=True, exist_ok=True)
    bat = ensure_mafft()
    res = subprocess.run(
        [to_short_path(bat), "--auto", "--quiet", to_short_path(IN_FASTA)],
        capture_output=True,
        text=True,
        encoding="utf-8",
        check=True,
    )
    ALIGNED_FASTA.write_text(res.stdout, encoding="utf-8")
    return AlignIO.read(ALIGNED_FASTA, "fasta")


def lookup_region(pos: int) -> tuple[str, bool]:
    """Return (region_name, is_folded) for 1-based human FUS position."""
    for name, start, end, is_folded in FUS_REGIONS:
        if start <= pos <= end:
            return name, is_folded
    return "Unassigned", False


def compute_column_entropy(col_chars: str) -> tuple[float, float, float]:
    """Compute (shannon_entropy_bits, modal_freq, gap_freq) ignoring gaps for entropy."""
    aas = [c for c in col_chars if c != "-"]
    total = len(col_chars)
    if not aas:
        return 0.0, 0.0, 1.0
    counts = Counter(aas)
    n = len(aas)
    entropy = -sum((cnt / n) * math.log2(cnt / n) for cnt in counts.values())
    entropy = max(0.0, entropy)  # avoid -0.0
    modal_freq = counts.most_common(1)[0][1] / n
    gap_freq = (total - n) / total
    return entropy, modal_freq, gap_freq


def sliding_window_values(seq: str, half_win: int = 10) -> tuple[list[float], list[float], list[float]]:
    """Compute centered 21-aa sliding-window KD hydropathy, GSQPEK %, and Y % on human FUS."""
    kd_vals, dis_vals, y_vals = [], [], []
    n = len(seq)
    for i in range(n):
        lo = max(0, i - half_win)
        hi = min(n, i + half_win + 1)
        window = seq[lo:hi]
        kd_vals.append(float(np.mean([KYTE_DOOLITTLE.get(c, 0.0) for c in window])))
        dis_vals.append(sum(1 for c in window if c in DISORDER_PROMOTING) / len(window) * 100.0)
        y_vals.append(window.count("Y") / len(window) * 100.0)
    return kd_vals, dis_vals, y_vals


def load_variants_by_pos() -> dict[int, list[dict]]:
    """Group UniProt natural variants by 1-based human residue coordinate."""
    by_pos: dict[int, list[dict]] = {}
    with VARIANTS_CSV.open("r", encoding="utf-8") as handle:
        for row in csv.DictReader(handle):
            pos = int(row["position"])
            by_pos.setdefault(pos, []).append(row)
    return by_pos


def score_alignment(aln: AlignIO.MultipleSeqAlignment) -> dict:
    """Compute per-residue, per-domain, and per-variant metrics from the MSA."""
    ANALYSIS_DIR.mkdir(parents=True, exist_ok=True)
    human_rec = next(r for r in aln if r.id == "P35637")
    aligned_human = str(human_rec.seq)
    human_seq = aligned_human.replace("-", "")
    col_map = [col_idx for col_idx, aa in enumerate(aligned_human) if aa != "-"]

    kd_win, dis_win, y_win = sliding_window_values(human_seq, half_win=10)
    variants_by_pos = load_variants_by_pos()

    per_residue_rows: list[dict] = []
    for pos, col_idx in enumerate(col_map, start=1):
        col_str = aln[:, col_idx]
        ent, modal_f, gap_f = compute_column_entropy(col_str)
        h_aa = aligned_human[col_idx]
        non_gap = [c for c in col_str if c != "-"]
        human_match = sum(1 for c in non_gap if c == h_aa) / len(non_gap) * 100.0 if non_gap else 0.0
        region_name, is_folded = lookup_region(pos)
        pos_vars = variants_by_pos.get(pos, [])

        per_residue_rows.append(
            {
                "position": pos,
                "human_aa": h_aa,
                "region": region_name,
                "is_folded": is_folded,
                "alignment_col": col_idx + 1,
                "shannon_entropy_bits": round(ent, 4),
                "conservation_score": round(1.0 - ent / MAX_AA_ENTROPY, 4),
                "human_match_pct": round(human_match, 2),
                "modal_freq_pct": round(modal_f * 100.0, 2),
                "gap_pct": round(gap_f * 100.0, 2),
                "kd_window21": round(kd_win[pos - 1], 4),
                "disorder_gsqpek_window21_pct": round(dis_win[pos - 1], 2),
                "tyrosine_window21_pct": round(y_win[pos - 1], 2),
                "variants": ";".join(v["mutation"] for v in pos_vars),
                "als6_variant": any(v["phenotype"] == "ALS6" for v in pos_vars),
            }
        )

    per_res_path = ANALYSIS_DIR / "fus_per_residue_scores.csv"
    with per_res_path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(per_residue_rows[0].keys()))
        writer.writeheader()
        writer.writerows(per_residue_rows)

    # Region-level conservation + cross-species (N=221) biophysical recipe preservation
    domain_rows: list[dict] = []
    for name, start, end, is_folded in FUS_REGIONS:
        sub = [r for r in per_residue_rows if start <= r["position"] <= end]
        c_start = col_map[start - 1]
        c_end = col_map[end - 1]

        # Count sites strictly invariant (H == 0) among well-aligned columns (<10% gaps)
        strictly_conserved = sum(
            1 for r in sub if r["shannon_entropy_bits"] == 0.0 and r["gap_pct"] < 10.0
        )

        # Measure sequence properties in every homolog across this aligned region slice
        lengths, kds, gsqp_pcts, y_pcts, y_counts, y_spacings = [], [], [], [], [], []
        for rec in aln:
            seg = str(rec.seq)[c_start : c_end + 1].replace("-", "")
            if not seg:
                continue
            lengths.append(len(seg))
            kds.append(float(np.mean([KYTE_DOOLITTLE.get(a, 0.0) for a in seg])))
            gsqp_pcts.append(sum(1 for a in seg if a in SPACER_RESIDUES) / len(seg) * 100.0)
            y_pos = [idx for idx, a in enumerate(seg) if a == "Y"]
            y_counts.append(len(y_pos))
            y_pcts.append(len(y_pos) / len(seg) * 100.0)
            if len(y_pos) >= 2:
                y_spacings.append(float(np.mean(np.diff(y_pos))))

        domain_rows.append(
            {
                "region": name,
                "start": start,
                "end": end,
                "human_length_aa": end - start + 1,
                "is_folded": is_folded,
                "mean_entropy_bits": round(float(np.mean([r["shannon_entropy_bits"] for r in sub])), 4),
                "mean_human_match_pct": round(float(np.mean([r["human_match_pct"] for r in sub])), 2),
                "mean_gap_pct": round(float(np.mean([r["gap_pct"] for r in sub])), 2),
                "invariant_sites_count": strictly_conserved,
                "invariant_sites_pct": round(strictly_conserved / len(sub) * 100.0, 1),
                "homolog_len_mean": round(float(np.mean(lengths)), 1),
                "homolog_len_sd": round(float(np.std(lengths)), 1),
                "homolog_kd_mean": round(float(np.mean(kds)), 3),
                "homolog_kd_sd": round(float(np.std(kds)), 3),
                "homolog_gsqp_mean_pct": round(float(np.mean(gsqp_pcts)), 1),
                "homolog_gsqp_sd_pct": round(float(np.std(gsqp_pcts)), 1),
                "homolog_y_count_mean": round(float(np.mean(y_counts)), 1),
                "homolog_y_count_sd": round(float(np.std(y_counts)), 1),
                "homolog_y_pct_mean": round(float(np.mean(y_pcts)), 1),
                "homolog_y_spacing_mean": round(float(np.mean(y_spacings)), 1) if y_spacings else None,
                "homolog_y_spacing_sd": round(float(np.std(y_spacings)), 1) if y_spacings else None,
            }
        )

    dom_path = ANALYSIS_DIR / "fus_domain_summary.csv"
    with dom_path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(domain_rows[0].keys()))
        writer.writeheader()
        writer.writerows(domain_rows)

    # Map every documented human natural variant onto its evolutionary score
    res_lookup = {r["position"]: r for r in per_residue_rows}
    variant_rows: list[dict] = []
    with VARIANTS_CSV.open("r", encoding="utf-8") as handle:
        for row in csv.DictReader(handle):
            pos = int(row["position"])
            r_stat = res_lookup[pos]
            variant_rows.append(
                {
                    "position": pos,
                    "mutation": row["mutation"],
                    "phenotype": row["phenotype"],
                    "region": r_stat["region"],
                    "is_folded": r_stat["is_folded"],
                    "shannon_entropy_bits": r_stat["shannon_entropy_bits"],
                    "conservation_score": r_stat["conservation_score"],
                    "human_match_pct": r_stat["human_match_pct"],
                    "gap_pct": r_stat["gap_pct"],
                    "description": row["description"],
                }
            )

    var_path = ANALYSIS_DIR / "fus_variants_scored.csv"
    with var_path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(variant_rows[0].keys()))
        writer.writeheader()
        writer.writerows(variant_rows)

    als6_rows = [v for v in variant_rows if v["phenotype"] == "ALS6"]
    non_als_rows = [v for v in variant_rows if v["phenotype"] != "ALS6"]
    folded_res = [r for r in per_residue_rows if r["is_folded"]]
    disordered_res = [r for r in per_residue_rows if not r["is_folded"]]

    summary = {
        "aligned_sequences": len(aln),
        "aligned_columns": aln.get_alignment_length(),
        "human_reference_length_aa": len(human_seq),
        "folded_mean_entropy_bits": round(float(np.mean([r["shannon_entropy_bits"] for r in folded_res])), 4),
        "disordered_mean_entropy_bits": round(float(np.mean([r["shannon_entropy_bits"] for r in disordered_res])), 4),
        "als6_variant_count": len(als6_rows),
        "als6_mean_match_pct": round(float(np.mean([v["human_match_pct"] for v in als6_rows])), 2),
        "als6_mean_entropy_bits": round(float(np.mean([v["shannon_entropy_bits"] for v in als6_rows])), 4),
        "non_als_variant_count": len(non_als_rows),
        "domain_summary": domain_rows,
    }
    (ANALYSIS_DIR / "fus_step3_summary.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")
    return summary


def main() -> None:
    aln = run_mafft()
    summary = score_alignment(aln)
    print(f"Aligned {summary['aligned_sequences']} sequences across {summary['aligned_columns']} MSA columns.")
    print(
        f"Mean Shannon entropy — Folded domains: {summary['folded_mean_entropy_bits']} bits vs. "
        f"Disordered regions: {summary['disordered_mean_entropy_bits']} bits"
    )
    print(
        f"ALS6 variants (n={summary['als6_variant_count']}): "
        f"mean vertebrate identity={summary['als6_mean_match_pct']}%, "
        f"mean entropy={summary['als6_mean_entropy_bits']} bits"
    )
    print("\nRegion summary:")
    for d in summary["domain_summary"]:
        print(
            f"  {d['region']:24s} | H={d['mean_entropy_bits']:.3f} | "
            f"invariant={d['invariant_sites_pct']:4.1f}% | "
            f"KD={d['homolog_kd_mean']:+.2f}+/-{d['homolog_kd_sd']:.2f} | "
            f"GSQP={d['homolog_gsqp_mean_pct']:4.1f}% | "
            f"Y_cnt={d['homolog_y_count_mean']:.1f}+/-{d['homolog_y_count_sd']:.1f}"
        )


if __name__ == "__main__":
    main()
