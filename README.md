# MABC Secretion System Profiling Pipeline

A 12-isolate study profiling secretion and defense systems in the
*Mycobacterium abscessus* complex (MABC) using **MacSyFinder** and
**HMMER/BLASTP** for Type VII (ESX) detection.

## Background

The MABC encompasses three clinically important subspecies:

| Subspecies | Isolates in this study |
|---|---|
| *M. abscessus* subsp. *abscessus* | ATCC 19977, FLAC055, FLAC054, FLAC004, FLAC045 |
| *M. abscessus* subsp. *bolletii* | BD, GD91, 50594 |
| *M. abscessus* subsp. *massiliense* | JCM 15300, GD68A, GD68B, T8763 |

Unlike *M. tuberculosis* (which has five ESX systems), MABC encodes only
**ESX-3** and **ESX-4** — both Type VII secretion systems (T7SS):

- **ESX-4** — primary virulence factor; substrates EsxU/EsxT permeabilize the
  phagosomal membrane (Laencina et al., 2018)
- **ESX-3** — essential for iron/zinc homeostasis; secretes EsxG/EsxH
- **ESX-pMA07** — a plasmid-borne ESX system found in some clinical isolates

**Important**: Standard TXSScan models are designed for Gram-negative (diderm)
secretion systems (T1SS–T9SS) and do **not detect** mycobacterial T7SS/ESX.
This pipeline therefore uses a two-phase approach: MacSyFinder first, then
HMMER + BLASTP for ESX-specific detection.

## Directory Structure

```text
02_MABC_TXSscan/
├── installation.sh              # environment setup (one-time)
├── txsscan_analysis.sh          # Phase 1: MacSyFinder scan
├── esx_analysis.sh              # Phase 2: HMMER + BLASTP ESX scan
├── results/                     # MacSyFinder output + figures
└── esx_analysis/                # HMMER + BLASTP output + figures
```

## Usage

### Step 1: Install dependencies

```bash
bash installation.sh
```

Creates the `txsscan` conda environment with MacSyFinder, HMMER, BLAST+,
NCBI datasets CLI, and Python libraries (pandas, seaborn, matplotlib, scipy).

### Step 2: Phase 1 — MacSyFinder scan

```bash
conda activate txsscan
bash txsscan_analysis.sh
```

This downloads 12 protein FASTA files from NCBI, runs MacSyFinder with
4 model packs (TXSScan, TFFscan, CONJScan, CasFinder), aggregates results,
and generates stacked bar charts.

### Step 3: Phase 2 — ESX/T7SS detection

```bash
bash esx_analysis.sh
```

Since TXSScan does not cover mycobacterial T7SS, this phase uses:

- **HMMER** with Pfam profiles: PF06013 (WXG100/ESX substrates), PF00082
  (MycP protease), PF01580 (EccC ATPase)
- **BLASTP** against *M. tuberculosis* H37Rv ESX reference proteins

## Citations

- **MacSyFinder v2**: Néron B et al. (2023) *Peer Community Journal* 3:e28.
  Abby SS et al. (2014) *PLoS ONE* 9(10):e110726.
- **TXSScan**: Abby SS et al. (2016) *Scientific Reports* 6:23080.
- **ESX secretion systems in MABC**:
  - Laencina L et al. (2018) *PNAS* 115(52):E12379–E12387. <https://doi.org/10.1073/pnas.1811003115>
  - Daher W, Le Moigne V, Tasrini Y et al. (2025) Deletion of ESX-3 and ESX-4 secretion systems in *Mycobacterium abscessus* results in highly impaired pathogenicity. *Commun Biol* 8:166. <https://doi.org/10.1038/s42003-025-07572-4>
