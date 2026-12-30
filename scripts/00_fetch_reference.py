"""
Step 1: Fetch verified reference data and 3D structures for human FUS.

What this script does:
1. Queries the UniProt REST API for reviewed canonical human FUS (P35637).
2. Saves the canonical protein sequence in FASTA format (for Step 2 BLASTp).
3. Parses annotated functional domains, disordered regions, and compositional biases.
4. Extracts documented human genetic variants (including ALS6/FTLD mutations).
5. Downloads verified 3D structures:
   - Full-length AlphaFold DB model (AF-P35637-F1) showing folded + disordered regions.
   - Experimental RCSB PDB 6GBM (NMR structure of folded FUS RRM bound to stem-loop RNA).
   - Experimental RCSB PDB 4FDD (X-ray 2.30 A structure of FUS PY-NLS bound to Kap-beta2).
"""

from __future__ import annotations

import csv
import json
from pathlib import Path
import requests
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord
from Bio import SeqIO


# Paths relative to repository root
ROOT_DIR = Path(__file__).resolve().parent.parent
REF_DIR = ROOT_DIR / "data" / "reference"
STRUCT_DIR = ROOT_DIR / "data" / "structures"

UNIPROT_QUERY_URL = "https://rest.uniprot.org/uniprotkb/search"
ALPHAFOLD_API_URL = "https://alphafold.ebi.ac.uk/api/prediction/{accession}"
RCSB_ENTRY_URL = "https://data.rcsb.org/rest/v1/core/entry/{pdb_id}"
RCSB_PDB_URL = "https://files.rcsb.org/download/{pdb_id}.pdb"

# Experimental PDB structures linked to P35637 that illuminate our two biological stories:
# - 6GBM: Folded FUS RRM domain bound to RNA (tests folded-core conservation & RNA binding)
# - 4FDD: C-terminal PY-NLS peptide bound to Karyopherin-beta2 (tests ALS6 variant cluster)
TARGET_PDB_IDS = ["6GBM", "4FDD"]


def fetch_uniprot_human_fus() -> dict:
    """Query UniProtKB for reviewed canonical human FUS."""
    params = {
        "query": "gene_exact:FUS AND organism_id:9606 AND reviewed:true",
        "format": "json",
    }
    resp = requests.get(UNIPROT_QUERY_URL, params=params, timeout=30)
    resp.raise_for_status()
    results = resp.json().get("results", [])
    if not results:
        raise RuntimeError("No reviewed human FUS entry returned by UniProt.")
    return results[0]


def save_fasta(entry: dict, out_path: Path) -> str:
    """Write canonical human FUS protein sequence to FASTA and return sequence string."""
    accession = entry["primaryAccession"]
    uni_id = entry["uniProtkbId"]
    seq_str = entry["sequence"]["value"]
    protein_name = (
        entry.get("proteinDescription", {})
        .get("recommendedName", {})
        .get("fullName", {})
        .get("value", "RNA-binding protein FUS")
    )

    record = SeqRecord(
        Seq(seq_str),
        id=accession,
        description=f"{uni_id} {protein_name} [Homo sapiens]",
    )
    SeqIO.write(record, out_path, "fasta")
    return seq_str


def parse_and_save_domains(entry: dict, out_path: Path) -> list[dict]:
    """Extract domains, zinc fingers, disordered regions, and compositional biases."""
    target_types = {"Domain", "Zinc finger", "Region", "Compositional bias"}
    rows: list[dict] = []

    for feat in entry.get("features", []):
        ftype = feat.get("type")
        if ftype not in target_types:
            continue
        loc = feat.get("location", {})
        start = loc.get("start", {}).get("value")
        end = loc.get("end", {}).get("value")
        if start is None or end is None:
            continue
        rows.append(
            {
                "feature_type": ftype,
                "start": int(start),
                "end": int(end),
                "length_aa": int(end) - int(start) + 1,
                "description": feat.get("description", ""),
            }
        )

    with out_path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(
            handle, fieldnames=["feature_type", "start", "end", "length_aa", "description"]
        )
        writer.writeheader()
        writer.writerows(rows)

    return rows


def assign_broad_region(pos: int) -> str:
    """Map residue coordinate to a primary FUS functional region (from UniProt annotations)."""
    if 1 <= pos <= 164:
        return "N-term Prion-Like LCD (Disordered)"
    if 165 <= pos <= 284:
        return "RGG1 / Gly-rich (Disordered)"
    if 285 <= pos <= 371:
        return "RRM (Folded)"
    if 372 <= pos <= 421:
        return "RGG2 Linker (Disordered)"
    if 422 <= pos <= 453:
        return "RanBP2-type ZnF (Folded)"
    if 454 <= pos <= 497:
        return "RGG3 (Disordered)"
    return "C-term PY-NLS (Disordered in apo, folds on Kap-beta2)"


def parse_and_save_variants(entry: dict, out_path: Path) -> list[dict]:
    """Extract documented UniProt natural variants and classify disease phenotype."""
    rows: list[dict] = []

    for feat in entry.get("features", []):
        if feat.get("type") != "Natural variant":
            continue
        loc = feat.get("location", {})
        start = loc.get("start", {}).get("value")
        end = loc.get("end", {}).get("value")
        alt = feat.get("alternativeSequence", {})
        orig_aa = alt.get("originalSequence", "")
        alt_aas = ",".join(alt.get("alternativeSequences", []))
        desc = feat.get("description", "")

        # Classify primary disease association mentioned in UniProt annotation
        desc_upper = desc.upper()
        if "ALS6" in desc_upper:
            phenotype = "ALS6"
        elif "FRONTOTEMPORAL" in desc_upper:
            phenotype = "FTLD"
        elif "ETM4" in desc_upper:
            phenotype = "ETM4"
        elif "BREAST CANCER" in desc_upper:
            phenotype = "Somatic cancer"
        else:
            phenotype = "Other / benign / VUS"

        pos = int(start)
        rows.append(
            {
                "position": pos,
                "end": int(end),
                "ref_aa": orig_aa,
                "alt_aa": alt_aas,
                "mutation": f"{orig_aa}{pos}{alt_aas}",
                "region": assign_broad_region(pos),
                "phenotype": phenotype,
                "description": desc,
            }
        )

    with out_path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=[
                "position",
                "end",
                "ref_aa",
                "alt_aa",
                "mutation",
                "region",
                "phenotype",
                "description",
            ],
        )
        writer.writeheader()
        writer.writerows(rows)

    return rows


def download_alphafold_pdb(accession: str, out_dir: Path) -> dict:
    """Query AlphaFold DB API for canonical model and download its PDB file."""
    resp = requests.get(ALPHAFOLD_API_URL.format(accession=accession), timeout=30)
    resp.raise_for_status()
    entries = resp.json()

    # Pick canonical F1 entry (matches AF-<accession>-F1)
    canonical = next(
        (item for item in entries if item.get("entryId") == f"AF-{accession}-F1"),
        entries[0],
    )
    pdb_url = canonical["pdbUrl"]
    pdb_resp = requests.get(pdb_url, timeout=60)
    pdb_resp.raise_for_status()

    out_file = out_dir / f"{canonical['entryId']}.pdb"
    out_file.write_text(pdb_resp.text, encoding="utf-8")

    return {
        "entry_id": canonical["entryId"],
        "pdb_url": pdb_url,
        "global_plddt": canonical.get("globalMetricValue"),
        "local_path": str(out_file.relative_to(ROOT_DIR)),
    }


def download_rcsb_structures(pdb_ids: list[str], out_dir: Path) -> list[dict]:
    """Verify RCSB PDB metadata and download experimental PDB structures."""
    summaries: list[dict] = []

    for pdb_id in pdb_ids:
        meta_resp = requests.get(RCSB_ENTRY_URL.format(pdb_id=pdb_id), timeout=30)
        meta_resp.raise_for_status()
        meta = meta_resp.json()

        pdb_resp = requests.get(RCSB_PDB_URL.format(pdb_id=pdb_id), timeout=60)
        pdb_resp.raise_for_status()

        out_file = out_dir / f"{pdb_id}.pdb"
        out_file.write_text(pdb_resp.text, encoding="utf-8")

        summaries.append(
            {
                "pdb_id": pdb_id,
                "method": meta.get("exptl", [{}])[0].get("method"),
                "resolution_A": meta.get("rcsb_entry_info", {}).get("resolution_combined"),
                "title": meta.get("struct", {}).get("title"),
                "local_path": str(out_file.relative_to(ROOT_DIR)),
            }
        )

    return summaries


def main() -> None:
    REF_DIR.mkdir(parents=True, exist_ok=True)
    STRUCT_DIR.mkdir(parents=True, exist_ok=True)

    entry = fetch_uniprot_human_fus()
    accession = entry["primaryAccession"]

    fasta_path = REF_DIR / f"human_fus_{accession}.fasta"
    domains_path = REF_DIR / "fus_domains.csv"
    variants_path = REF_DIR / "fus_variants.csv"
    meta_path = REF_DIR / "fus_metadata.json"

    seq_str = save_fasta(entry, fasta_path)
    domains = parse_and_save_domains(entry, domains_path)
    variants = parse_and_save_variants(entry, variants_path)
    af_info = download_alphafold_pdb(accession, STRUCT_DIR)
    pdb_infos = download_rcsb_structures(TARGET_PDB_IDS, STRUCT_DIR)

    metadata = {
        "uniprot_accession": accession,
        "uniprot_id": entry["uniProtkbId"],
        "sequence_length_aa": len(seq_str),
        "fasta_path": str(fasta_path.relative_to(ROOT_DIR)),
        "domains_count": len(domains),
        "variants_count": len(variants),
        "alphafold": af_info,
        "rcsb_pdb": pdb_infos,
    }
    meta_path.write_text(json.dumps(metadata, indent=2), encoding="utf-8")

    print(f"Verified human FUS: {accession} ({entry['uniProtkbId']}), {len(seq_str)} aa")
    print(f"Saved FASTA: {fasta_path.relative_to(ROOT_DIR)}")
    print(f"Saved {len(domains)} domain/region features -> {domains_path.relative_to(ROOT_DIR)}")
    print(f"Saved {len(variants)} natural variants -> {variants_path.relative_to(ROOT_DIR)}")
    print(f"Downloaded AlphaFold model: {af_info['entry_id']} (mean pLDDT={af_info['global_plddt']})")
    for p in pdb_infos:
        print(f"Downloaded RCSB PDB: {p['pdb_id']} ({p['method']}, res={p['resolution_A']})")


if __name__ == "__main__":
    main()
