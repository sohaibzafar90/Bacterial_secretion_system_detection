#!/usr/bin/env bash

# activate conda
conda activate txsscan

#1. Download protein FASTA files for all 12 MABC isolates
mkdir -p fasta

# batch download all 12 protein FASTA in one command
datasets download genome accession \
    GCF_000069185.1 GCF_001677215.1 GCF_001610675.1 GCF_001606215.1 \
    GCF_001610615.1 GCF_003609715.1 GCF_017183915.1 GCF_000445035.1 \
    GCF_000497265.2 GCF_017190535.1 GCF_017183975.1 GCF_030450105.1 \
    --include protein \
    --filename fasta/mabc_proteins.zip

# extract
unzip -o fasta/mabc_proteins.zip -d fasta

# rename each protein.faa by strain name
mv fasta/ncbi_dataset/data/GCF_000069185.1/protein.faa  fasta/ATCC_19977.faa
mv fasta/ncbi_dataset/data/GCF_001677215.1/protein.faa  fasta/FLAC055.faa
mv fasta/ncbi_dataset/data/GCF_001610675.1/protein.faa  fasta/FLAC054.faa
mv fasta/ncbi_dataset/data/GCF_001606215.1/protein.faa  fasta/FLAC004.faa
mv fasta/ncbi_dataset/data/GCF_001610615.1/protein.faa  fasta/FLAC045.faa
mv fasta/ncbi_dataset/data/GCF_003609715.1/protein.faa  fasta/BD.faa
mv fasta/ncbi_dataset/data/GCF_017183915.1/protein.faa  fasta/GD91.faa
mv fasta/ncbi_dataset/data/GCF_000445035.1/protein.faa  fasta/50594.faa
mv fasta/ncbi_dataset/data/GCF_000497265.2/protein.faa  fasta/JCM_15300.faa
mv fasta/ncbi_dataset/data/GCF_017190535.1/protein.faa  fasta/GD68A.faa
mv fasta/ncbi_dataset/data/GCF_017183975.1/protein.faa  fasta/GD68B.faa
mv fasta/ncbi_dataset/data/GCF_030450105.1/protein.faa  fasta/T8763.faa

#2. Run MacSyFinder on each isolate
mkdir -p results

for faa in fasta/*.faa; do
    strain=$(basename "$faa" .faa)
    echo "=== Processing: $strain ==="

    # TXSScan
    macsyfinder --db-type unordered \
        --sequence-db "$faa" \
        -o "results/${strain}/TXSScan" \
        --models TXSScan all -w 8

    # TFFscan
    macsyfinder --db-type unordered \
        --sequence-db "$faa" \
        -o "results/${strain}/TFFscan" \
        --models TFFscan all -w 8

    # CONJScan
    macsyfinder --db-type unordered \
        --sequence-db "$faa" \
        -o "results/${strain}/CONJScan" \
        --models CONJScan all -w 8

    # CasFinder
    macsyfinder --db-type unordered \
        --sequence-db "$faa" \
        -o "results/${strain}/CasFinder" \
        --models CasFinder all -w 8

done

# 3. Aggregate results
python aggregate_results.py

# 4. Visualize results
python plot_secretion_systems.py

echo "Pipeline complete"