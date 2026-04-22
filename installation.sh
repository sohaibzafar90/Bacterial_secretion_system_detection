#!/usr/bin/env bash
set -euo pipefail

# 1. Create conda environment
conda create -n txsscan python=3.11 -y
conda activate txsscan

# 2. Core tools
conda install -c bioconda -c conda-forge macsyfinder hmmer blast -y
conda install -c conda-forge ncbi-datasets-cli -y

# 3. Python dependencies
pip install pandas seaborn matplotlib scipy

# 4. MacSyFinder model packs
macsydata install --user TXSScan
macsydata install --user TFFscan
macsydata install --user CONJScan
macsydata install --user CasFinder

# Activate with: conda activate txsscan