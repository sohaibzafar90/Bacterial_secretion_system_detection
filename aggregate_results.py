#!/usr/bin/env python3
"""
aggregate_results.py — Parse MacSyFinder all_systems.tsv across all isolates.
Produces per-model and combined summary TSV files in results/.
"""

from pathlib import Path
from collections import defaultdict
import pandas as pd

RESULTS_DIR = Path("results")
METADATA_FILE = "mab_metadata.tsv"
MODELS = ["TXSScan", "TFFscan", "CONJScan", "CasFinder"]

# subspecies mapping from metadata
SUBSPECIES = {
    "ATCC_19977": "abscessus", "FLAC055": "abscessus", "FLAC054": "abscessus",
    "FLAC004": "abscessus", "FLAC045": "abscessus",
    "BD": "bolletii", "GD91": "bolletii", "50594": "bolletii",
    "JCM_15300": "massiliense", "GD68A": "massiliense",
    "GD68B": "massiliense", "T8763": "massiliense",
}


def parse_all_systems(filepath):
    """Parse all_systems.tsv -> dict of {system_type: count of unique sys_ids}.

    System type is taken from the last component of model_fqn
    (e.g. 'CONJScan/Chromosome/MOB' -> 'MOB'), which is unambiguous
    regardless of how many underscores appear in the strain name.
    """
    systems: dict[str, set] = defaultdict(set)
    if not filepath.exists() or filepath.stat().st_size == 0:
        return {}
    try:
        df = pd.read_csv(filepath, sep="\t", comment="#")
    except Exception:
        return {}
    if df.empty or "sys_id" not in df.columns or "model_fqn" not in df.columns:
        return {}

    for _, row in df.iterrows():
        sys_type = str(row["model_fqn"]).split("/")[-1]
        systems[sys_type].add(row["sys_id"])

    return {k: len(v) for k, v in systems.items()}


def main():
    # Get list of isolates from results directory
    isolates = sorted([
        d.name for d in RESULTS_DIR.iterdir()
        if d.is_dir() and d.name != "figures"
    ])

    # -- Per-model summaries --
    for model in MODELS:
        model_data = {}
        all_sys = set()
        for iso in isolates:
            best = RESULTS_DIR / iso / model / "all_systems.tsv"
            systems = parse_all_systems(best)
            model_data[iso] = systems
            all_sys.update(systems.keys())

        rows = []
        for iso in isolates:
            row = {"Isolate": iso, "Subspecies": SUBSPECIES.get(iso, "")}
            for s in sorted(all_sys):
                row[s] = model_data[iso].get(s, 0)
            rows.append(row)

        df = pd.DataFrame(rows)
        out = RESULTS_DIR / f"{model}_summary.tsv"
        df.to_csv(out, sep="\t", index=False)
        print(f"  {model}: {len(all_sys)} system types -> {out}")

    # -- Combined summary --
    combined = {}
    all_systems = set()
    for iso in isolates:
        combined[iso] = {}
        for model in MODELS:
            best = RESULTS_DIR / iso / model / "all_systems.tsv"
            systems = parse_all_systems(best)
            combined[iso].update(systems)
            all_systems.update(systems.keys())

    rows = []
    for iso in isolates:
        row = {"Isolate": iso, "Subspecies": SUBSPECIES.get(iso, "")}
        for s in sorted(all_systems):
            row[s] = combined[iso].get(s, 0)
        rows.append(row)

    df = pd.DataFrame(rows)
    out = RESULTS_DIR / "secretion_systems_summary.tsv"
    df.to_csv(out, sep="\t", index=False)
    print(f"  Combined: {len(all_systems)} system types -> {out}")


if __name__ == "__main__":
    main()
