#!/usr/bin/env bash
# ESX/T7SS scan — HMMER + BLASTP for 12 MABC isolates
conda activate txsscan

mkdir -p esx_analysis/{hmm_profiles,hmmer_results,blastp_results,figures}

# 1. Download Pfam HMM profiles
# PF06013 = WXG100 (EsxA/B/G/H/U/T substrates)
# PF00082 = Peptidase_S8 (MycP proteases)
# PF01580 = FtsK_SpoIIIE (EccC ATPase domain)
for pfam in PF06013 PF00082 PF01580; do
    wget -q "https://www.ebi.ac.uk/interpro/api/entry/pfam/${pfam}?annotation=hmm" \
        -O "esx_analysis/hmm_profiles/${pfam}.hmm.gz"
    gunzip -f "esx_analysis/hmm_profiles/${pfam}.hmm.gz"
done

# 2. HMMER scan (--cut_ga = Pfam curated gathering threshold, gold standard)
for faa in fasta/*.faa; do
    strain=$(basename "$faa" .faa)
    for pfam in PF06013 PF00082 PF01580; do
        hmmsearch --tblout "esx_analysis/hmmer_results/${strain}_${pfam}.tbl" \
            --cut_ga --noali \
            "esx_analysis/hmm_profiles/${pfam}.hmm" "$faa" > /dev/null 2>&1
    done
done

# 3. Download H37Rv proteome and extract ESX references
datasets download genome accession GCF_000195955.2 --include protein --filename esx_analysis/H37Rv.zip
unzip -o -q esx_analysis/H37Rv.zip -d esx_analysis
mv esx_analysis/ncbi_dataset/data/GCF_000195955.2/protein.faa esx_analysis/H37Rv.faa
rm -rf esx_analysis/ncbi_dataset esx_analysis/H37Rv.zip esx_analysis/README.md

# Extract ESX proteins by gene name (all core T7SS components)
# EccA-E = membrane/ATPase core | MycP = mycosin protease
# EsxA-T = secreted substrates | EspG = chaperone | ESAT-6/CFP-10 = alternate names
# Use Python to correctly handle multi-line FASTA sequences (grep -A1 only captures first
# sequence line, truncating proteins whose sequence wraps across multiple lines).
python3 - <<'EOF'
import re, sys
pattern = re.compile(
    r'eccA|eccB|eccC|eccD|eccE|mycP|espG|esxA|esxB|esxG|esxH|esxU|esxT|esat-6|cfp-10',
    re.IGNORECASE,
)
current_header, current_seq = None, []
with open("esx_analysis/H37Rv.faa") as fh, open("esx_analysis/esx_references.faa", "w") as out:
    for line in fh:
        if line.startswith(">"):
            if current_header and pattern.search(current_header):
                out.write(current_header + "".join(current_seq))
            current_header = line
            current_seq = []
        else:
            current_seq.append(line)
    if current_header and pattern.search(current_header):
        out.write(current_header + "".join(current_seq))
EOF

# 4. BLASTP scan (E-value 1e-10, query coverage ≥70%)
for faa in fasta/*.faa; do
    strain=$(basename "$faa" .faa)
    makeblastdb -in "$faa" -dbtype prot -out "esx_analysis/blastp_results/${strain}_db" > /dev/null 2>&1
    blastp -query esx_analysis/esx_references.faa \
        -db "esx_analysis/blastp_results/${strain}_db" \
        -outfmt "6 qseqid sseqid pident length evalue bitscore qcovs" \
        -evalue 1e-10 -qcov_hsp_perc 70 \
        -out "esx_analysis/blastp_results/${strain}_blastp.tsv" 2>/dev/null
done

# 5. Parse and visualize
python parse_esx_results.py
python plot_esx_systems.py

echo "ESX scan complete"
