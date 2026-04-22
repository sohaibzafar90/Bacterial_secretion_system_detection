#!/usr/bin/env python3
"""
parse_esx_results.py — Parse HMMER and BLASTP ESX scan results.
Produces summary matrices for ESX components across 12 MABC isolates.
"""

from pathlib import Path
from collections import defaultdict
import pandas as pd

ESX_DIR = Path("esx_analysis")
HMMER_DIR = ESX_DIR / "hmmer_results"
BLASTP_DIR = ESX_DIR / "blastp_results"

SUBSPECIES = {
    "ATCC_19977": "abscessus", "FLAC055": "abscessus", "FLAC054": "abscessus",
    "FLAC004": "abscessus", "FLAC045": "abscessus",
    "BD": "bolletii", "GD91": "bolletii", "50594": "bolletii",
    "JCM_15300": "massiliense", "GD68A": "massiliense",
    "GD68B": "massiliense", "T8763": "massiliense",
}

# Map Pfam IDs to readable names
PFAM_NAMES = {
    "PF06013": "WXG100 (ESX substrates)",
    "PF00082": "Peptidase_S8 (MycP-like)",
    "PF01580": "FtsK_SpoIIIE (EccC-like)",
}

PFAM_IDS = ["PF06013", "PF00082", "PF01580"]


def parse_hmmer_tblout(filepath):
    """Parse HMMER --tblout file, return list of hit accessions."""
    hits = []
    if not filepath.exists():
        return hits
    with open(filepath) as f:
        for line in f:
            if line.startswith("#"):
                continue
            parts = line.split()
            if len(parts) >= 5:
                hits.append({
                    "target": parts[0],
                    "evalue": float(parts[4]),
                    "score": float(parts[5]),
                })
    return hits


def build_accession_map(ref_faa_path):
    """Build {accession: gene_category} from ESX reference FASTA headers.

    BLASTP output uses bare accessions (e.g. NP_214796.1) as query IDs,
    so we need this reverse-lookup to categorise hits correctly.
    """
    pattern_map = [
        (["ESXA", "ESAT-6", "ESXB"], "ESX-1 substrates"),
        (["ESXC", "ESXD"], "ESX-2 substrates"),
        (["ESXG", "ESXH"], "ESX-3 substrates"),
        (["ESXU", "ESXT"], "ESX-4 substrates"),
        (["ESXI", "ESXJ", "ESXK", "ESXL", "ESXM", "ESXN", "ESXO", "ESXP"], "ESX-5 substrates"),
        (["ECCA"], "EccA"),
        (["ECCB"], "EccB"),
        (["ECCC"], "EccC"),
        (["ECCD"], "EccD"),
        (["ECCE"], "EccE"),
        (["MYCP", "MYCOSIN"], "MycP"),
        (["ESPG"], "EspG"),
        (["CFP-10"], "ESX-1 substrates"),
    ]
    mapping = {}
    if not ref_faa_path.exists():
        return mapping
    with open(ref_faa_path) as f:
        for line in f:
            if not line.startswith(">"):
                continue
            acc = line[1:].split()[0]
            desc = line.upper()
            cat = "Other ESX"
            for keywords, label in pattern_map:
                if any(k in desc for k in keywords):
                    cat = label
                    break
            mapping[acc] = cat
    return mapping


def parse_blastp_outfmt6(filepath):
    """Parse BLASTP -outfmt 6 output (qseqid sseqid pident length evalue bitscore qcovs)."""
    hits = []
    if not filepath.exists():
        return hits
    with open(filepath) as f:
        for line in f:
            parts = line.strip().split("\t")
            if len(parts) >= 6:
                hits.append({
                    "query": parts[0],
                    "subject": parts[1],
                    "pident": float(parts[2]),
                    "length": int(parts[3]),
                    "evalue": float(parts[4]),
                    "bitscore": float(parts[5]),
                    "qcovs": float(parts[6]) if len(parts) >= 7 else 0,
                })
    return hits


def main():
    # Get isolate list from fasta directory
    fasta_dir = Path("fasta")
    isolates = sorted([f.stem for f in fasta_dir.glob("*.faa")])

    # ── HMMER results ──
    print("  Parsing HMMER results...")
    hmmer_rows = []
    for iso in isolates:
        row = {"Isolate": iso, "Subspecies": SUBSPECIES.get(iso, "")}
        for pfam in PFAM_IDS:
            tbl = HMMER_DIR / f"{iso}_{pfam}.tbl"
            hits = parse_hmmer_tblout(tbl)
            row[PFAM_NAMES[pfam]] = len(hits)
        hmmer_rows.append(row)

    hmmer_df = pd.DataFrame(hmmer_rows)
    hmmer_out = ESX_DIR / "hmmer_esx_summary.tsv"
    hmmer_df.to_csv(hmmer_out, sep="\t", index=False)
    print(f"    HMMER summary -> {hmmer_out}")
    print(hmmer_df.to_string(index=False))

    # ── BLASTP results ──
    print("\n  Parsing BLASTP results...")
    # BLASTP query IDs are bare NCBI accessions (e.g. NP_214796.1), not gene names.
    # Build a lookup from the reference FASTA headers so hits are categorised correctly.
    acc_map = build_accession_map(ESX_DIR / "esx_references.faa")
    blastp_data = defaultdict(lambda: defaultdict(list))

    for iso in isolates:
        tsv = BLASTP_DIR / f"{iso}_blastp.tsv"
        hits = parse_blastp_outfmt6(tsv)
        for h in hits:
            comp = acc_map.get(h["query"], "Other ESX")
            blastp_data[iso][comp].append(h)

    # Build summary
    all_components = set()
    for iso in isolates:
        all_components.update(blastp_data[iso].keys())

    if all_components:
        blastp_rows = []
        for iso in isolates:
            row = {"Isolate": iso, "Subspecies": SUBSPECIES.get(iso, "")}
            for comp in sorted(all_components):
                row[comp] = len(blastp_data[iso].get(comp, []))
            blastp_rows.append(row)

        blastp_df = pd.DataFrame(blastp_rows)
        blastp_out = ESX_DIR / "blastp_esx_summary.tsv"
        blastp_df.to_csv(blastp_out, sep="\t", index=False)
        print(f"    BLASTP summary -> {blastp_out}")
        print(blastp_df.to_string(index=False))
    else:
        print("    No BLASTP hits found (reference extraction may have failed).")
        print("    HMMER results above should still show ESX substrate counts.")

    # ── Combined ESX summary ──
    combined_rows = []
    for iso in isolates:
        row = {"Isolate": iso, "Subspecies": SUBSPECIES.get(iso, "")}
        # HMMER columns
        for pfam in PFAM_IDS:
            tbl = HMMER_DIR / f"{iso}_{pfam}.tbl"
            hits = parse_hmmer_tblout(tbl)
            row[PFAM_NAMES[pfam]] = len(hits)
        # BLASTP columns
        for comp in sorted(all_components):
            row[f"BLAST_{comp}"] = len(blastp_data[iso].get(comp, []))
        combined_rows.append(row)

    combined_df = pd.DataFrame(combined_rows)
    combined_out = ESX_DIR / "esx_combined_summary.tsv"
    combined_df.to_csv(combined_out, sep="\t", index=False)
    print(f"\n    Combined ESX summary -> {combined_out}")


if __name__ == "__main__":
    main()
