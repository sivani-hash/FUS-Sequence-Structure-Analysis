"""
Step 2: Screen 50+ animal FUS homologs with NCBI BLAST+ and filter cleanly.

What this script does:
1. Ensures a multi-family animal background database exists locally:
   UniProtKB Metazoa reference-proteome entries carrying Pfam PF00641
   (RanBP2-type ZnF, ~18,700 sequences spanning FUS, EWSR1, TAF15, RBM5/10,
   ZRANB2, NUP153, RANBP2, etc.). Using a multi-family database ensures the
   BLAST screen genuinely separates FUS orthologs from paralogs and unrelated
   proteins.
2. Runs local NCBI BLAST+ (`makeblastdb` + `blastp -outfmt 5` XML) using
   `-comp_based_stats 0 -seg no` so BLAST does not mask or penalize FUS's
   low-complexity disordered N-terminal domain (1-261 aa).
3. Parses the BLAST XML with Biopython (`NCBIXML`) and applies explicit filters:
   - E-value <= 1e-50
   - Query coverage >= 85% (ensures hits cover both disordered + folded domains)
   - Sequence identity >= 60% (cleanly separates FUS orthologs from TAF15/EWSR1)
   - Full-length protein 420-620 aa (rejects short fragments / fusion proteins)
   - Zero ambiguous 'X' residues
   - Deduplicate to 1 highest-scoring hit per species
4. Fetches taxonomic lineages from UniProt Taxonomy API and saves:
   - data/blast/fus_homologs_filtered.fasta
   - data/blast/fus_blast_hits.csv
   - data/blast/fus_blast_summary.json
"""

from __future__ import annotations

import csv
import ctypes
import gzip
import json
import re
import shutil
import subprocess
from collections import Counter
from pathlib import Path
import requests
from Bio import SeqIO
from Bio.Blast import NCBIXML


ROOT_DIR = Path(__file__).resolve().parent.parent
REF_FASTA = ROOT_DIR / "data" / "reference" / "human_fus_P35637.fasta"
BLAST_DIR = ROOT_DIR / "data" / "blast"
TOOLS_BIN = ROOT_DIR / "tools" / "blast+" / "bin"

DB_FASTA = BLAST_DIR / "metazoa_pf00641_refprot.fasta"
DB_PREFIX = BLAST_DIR / "metazoa_pf00641_db"
RAW_XML = BLAST_DIR / "fus_blast_raw.xml"
FILTERED_FASTA = BLAST_DIR / "fus_homologs_filtered.fasta"
HITS_CSV = BLAST_DIR / "fus_blast_hits.csv"
SUMMARY_JSON = BLAST_DIR / "fus_blast_summary.json"

# Explicit, reproducible BLAST filter cutoffs
MAX_EVALUE = 1e-50
MIN_QCOV_PCT = 85.0
MIN_PID_PCT = 60.0
MIN_LEN_AA = 420
MAX_LEN_AA = 620
MAX_RAW_HITS = 1500


def to_short_path(path: Path) -> str:
    """Convert Windows paths with spaces to 8.3 short paths for NCBI BLAST+ CLI."""
    resolved = str(path.resolve())
    buf = ctypes.create_unicode_buffer(512)
    res = ctypes.windll.kernel32.GetShortPathNameW(resolved, buf, 512)
    return buf.value if res else resolved


def ensure_background_fasta() -> int:
    """Download multi-family Metazoa PF00641 reference-proteome FASTA if missing."""
    if not DB_FASTA.exists():
        gz_path = BLAST_DIR / "metazoa_pf00641_refprot.fasta.gz"
        print("Downloading UniProt Metazoa PF00641 reference-proteome FASTA...")
        resp = requests.get(
            "https://rest.uniprot.org/uniprotkb/stream",
            params={
                "query": "taxonomy_id:33208 AND xref:pfam-PF00641 AND keyword:KW-1185",
                "format": "fasta",
                "compressed": "true",
            },
            stream=True,
            timeout=180,
        )
        resp.raise_for_status()
        with gz_path.open("wb") as handle:
            for chunk in resp.iter_content(chunk_size=1024 * 256):
                if chunk:
                    handle.write(chunk)
        with gzip.open(gz_path, "rb") as src, DB_FASTA.open("wb") as dst:
            shutil.copyfileobj(src, dst)
        gz_path.unlink(missing_ok=True)

    return sum(1 for line in DB_FASTA.open(encoding="utf-8", errors="ignore") if line.startswith(">"))


def run_local_blastp() -> None:
    """Index the background FASTA with makeblastdb and execute blastp (-outfmt 5)."""
    makeblastdb = TOOLS_BIN / "makeblastdb.exe"
    blastp = TOOLS_BIN / "blastp.exe"
    if not makeblastdb.exists() or not blastp.exists():
        raise FileNotFoundError(f"NCBI BLAST+ binaries not found in {TOOLS_BIN}")

    short_dir = to_short_path(BLAST_DIR)
    short_query = to_short_path(REF_FASTA)

    subprocess.run(
        [
            str(makeblastdb),
            "-in", f"{short_dir}\\{DB_FASTA.name}",
            "-dbtype", "prot",
            "-out", f"{short_dir}\\{DB_PREFIX.name}",
        ],
        cwd=short_dir,
        check=True,
    )
    subprocess.run(
        [
            str(blastp),
            "-query", short_query,
            "-db", f"{short_dir}\\{DB_PREFIX.name}",
            "-evalue", "1e-10",
            "-comp_based_stats", "0",
            "-seg", "no",
            "-max_target_seqs", str(MAX_RAW_HITS),
            "-outfmt", "5",
            "-out", f"{short_dir}\\{RAW_XML.name}",
        ],
        cwd=short_dir,
        check=True,
    )


def fetch_taxonomic_classes(taxids: list[str]) -> dict[str, str]:
    """Query UniProt Taxonomy REST API in batches to map taxids to vertebrate clades."""
    clade_map: dict[str, str] = {}
    unique_ids = sorted(set(taxids))

    # Query 50 taxids per request
    for i in range(0, len(unique_ids), 50):
        batch = unique_ids[i : i + 50]
        query = " OR ".join(f"tax_id:{tid}" for tid in batch)
        resp = requests.get(
            "https://rest.uniprot.org/taxonomy/search",
            params={"query": query, "size": "100", "format": "json"},
            timeout=30,
        )
        resp.raise_for_status()
        for item in resp.json().get("results", []):
            tid = str(item.get("taxonId", ""))
            lineage_names = {n.get("scientificName", "") for n in item.get("lineage", [])}
            lineage_ranks = {n.get("rank"): n.get("scientificName") for n in item.get("lineage", [])}

            if "Mammalia" in lineage_names:
                clade = "Mammalia"
            elif "Aves" in lineage_names:
                clade = "Aves"
            elif "Amphibia" in lineage_names:
                clade = "Amphibia"
            elif "Lepidosauria" in lineage_names or "Testudines" in lineage_names or "Crocodylia" in lineage_names:
                clade = "Reptilia"
            elif "Chondrichthyes" in lineage_names:
                clade = "Chondrichthyes"
            elif "Actinopterygii" in lineage_names or "Actinopteri" in lineage_names:
                clade = "Actinopterygii"
            elif "Sarcopterygii" in lineage_names:
                clade = "Sarcopterygii"
            else:
                clade = lineage_ranks.get("class") or "Other Metazoa"
            clade_map[tid] = clade

    return clade_map


def parse_and_filter_blast() -> tuple[list[dict], dict]:
    """Parse raw BLAST XML, apply quality filters, deduplicate by species, and save outputs."""
    seq_index = {rec.id: rec for rec in SeqIO.parse(DB_FASTA, "fasta")}
    with RAW_XML.open("r", encoding="utf-8") as handle:
        blast_rec = NCBIXML.read(handle)

    drop_counts = Counter()
    candidates_by_species: dict[str, dict] = {}
    raw_hits = len(blast_rec.alignments)

    for aln in blast_rec.alignments:
        best_hsp = aln.hsps[0]
        qcov_pct = (best_hsp.query_end - best_hsp.query_start + 1) / blast_rec.query_length * 100.0
        pid_pct = best_hsp.identities / best_hsp.align_length * 100.0

        seq_id = aln.hit_def.split()[0]
        rec = seq_index[seq_id]
        seq_str = str(rec.seq)

        os_match = re.search(r"OS=([^=]+?)\s+OX=(\d+)", aln.hit_def)
        species = os_match.group(1).strip() if os_match else "Unknown"
        taxid = os_match.group(2) if os_match else ""
        acc_parts = seq_id.split("|")
        accession = acc_parts[1] if len(acc_parts) >= 2 else seq_id

        # Sequential filter checks with explicit reason tracking
        if best_hsp.expect > MAX_EVALUE:
            drop_counts["failed_evalue"] += 1
            continue
        if qcov_pct < MIN_QCOV_PCT:
            drop_counts["failed_query_coverage"] += 1
            continue
        if pid_pct < MIN_PID_PCT:
            drop_counts["failed_percent_identity"] += 1
            continue
        if not (MIN_LEN_AA <= aln.length <= MAX_LEN_AA):
            drop_counts["failed_length_range"] += 1
            continue
        if "X" in seq_str:
            drop_counts["failed_ambiguous_X"] += 1
            continue

        row = {
            "accession": accession,
            "seq_id": seq_id,
            "species": species,
            "taxid": taxid,
            "length_aa": aln.length,
            "evalue": best_hsp.expect,
            "bitscore": round(best_hsp.bits, 2),
            "query_coverage_pct": round(qcov_pct, 2),
            "percent_identity": round(pid_pct, 2),
            "record": rec,
        }

        # Deduplicate: keep highest bit-score hit per unique species
        existing = candidates_by_species.get(species)
        if existing is None:
            candidates_by_species[species] = row
        else:
            drop_counts["duplicate_species_isoform"] += 1
            if row["bitscore"] > existing["bitscore"]:
                candidates_by_species[species] = row

    kept = sorted(candidates_by_species.values(), key=lambda item: (-item["percent_identity"], item["species"]))
    clade_map = fetch_taxonomic_classes([item["taxid"] for item in kept if item["taxid"]])

    # Save filtered full-length FASTA (using clean accession IDs for Clustal/MAFFT)
    fasta_records = []
    csv_rows = []
    clade_counts = Counter()

    for item in kept:
        clade = clade_map.get(item["taxid"], "Unknown")
        clade_counts[clade] += 1
        rec = item["record"]
        rec.id = item["accession"]
        rec.description = f"{item['species']} | {clade} | pid={item['percent_identity']}%"
        fasta_records.append(rec)

        csv_rows.append(
            {
                "accession": item["accession"],
                "species": item["species"],
                "taxid": item["taxid"],
                "clade": clade,
                "length_aa": item["length_aa"],
                "evalue": f"{item['evalue']:.2e}",
                "bitscore": item["bitscore"],
                "query_coverage_pct": item["query_coverage_pct"],
                "percent_identity": item["percent_identity"],
            }
        )

    SeqIO.write(fasta_records, FILTERED_FASTA, "fasta")
    with HITS_CSV.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=[
                "accession",
                "species",
                "taxid",
                "clade",
                "length_aa",
                "evalue",
                "bitscore",
                "query_coverage_pct",
                "percent_identity",
            ],
        )
        writer.writeheader()
        writer.writerows(csv_rows)

    summary = {
        "blast_engine": "NCBI BLAST+ 2.17.0+ (blastp, -comp_based_stats 0 -seg no)",
        "background_db": "UniProtKB Metazoa reference proteomes carrying Pfam PF00641",
        "raw_hits_evaluated": raw_hits,
        "retained_deduplicated_homologs": len(kept),
        "filters": {
            "max_evalue": MAX_EVALUE,
            "min_query_coverage_pct": MIN_QCOV_PCT,
            "min_percent_identity": MIN_PID_PCT,
            "length_range_aa": [MIN_LEN_AA, MAX_LEN_AA],
            "allow_ambiguous_X": False,
            "deduplication": "1 highest-bitscore sequence per species",
        },
        "dropped_counts": dict(drop_counts),
        "clade_breakdown": dict(clade_counts.most_common()),
        "identity_range_pct": [
            min(r["percent_identity"] for r in csv_rows),
            max(r["percent_identity"] for r in csv_rows),
        ],
    }
    SUMMARY_JSON.write_text(json.dumps(summary, indent=2), encoding="utf-8")
    return csv_rows, summary


def main() -> None:
    BLAST_DIR.mkdir(parents=True, exist_ok=True)
    bg_count = ensure_background_fasta()
    print(f"Background database sequences: {bg_count}")
    run_local_blastp()
    _, summary = parse_and_filter_blast()
    print(f"Raw BLAST alignments: {summary['raw_hits_evaluated']}")
    print(f"Retained deduplicated homologs: {summary['retained_deduplicated_homologs']}")
    print("Clade breakdown:", summary["clade_breakdown"])
    print(f"Saved FASTA -> {FILTERED_FASTA.relative_to(ROOT_DIR)}")
    print(f"Saved CSV   -> {HITS_CSV.relative_to(ROOT_DIR)}")


if __name__ == "__main__":
    main()
