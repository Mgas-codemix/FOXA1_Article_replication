#!/usr/bin/env python3
"""
parse_pancan_splicing.py
Parse TCGA PanCanAtlas splicing data (Kahles et al. 2018) for PRAD samples.
Extracts PSI (percent spliced in) matrix for cassette exons (CE).
"""
import argparse, gzip, os
import pandas as pd
import numpy as np

def parse_args():
    p = argparse.ArgumentParser()
    p.add_argument("--input",      required=True,  help="PanCan splicing TSV (can be .gz)")
    p.add_argument("--event-type", default="CE",   help="Splicing event type (CE=cassette exon)")
    p.add_argument("--outdir",     required=True)
    return p.parse_args()

def main():
    args = parse_args()
    os.makedirs(args.outdir, exist_ok=True)

    print(f"Reading splicing data: {args.input}")
    opener = gzip.open if args.input.endswith(".gz") else open

    with opener(args.input, "rt") as fh:
        df = pd.read_csv(fh, sep="\t", index_col=0)

    print(f"  Raw dimensions: {df.shape}")

    # Filter for cassette exon events
    if args.event_type != "all":
        mask = df.index.str.contains(f":{args.event_type}:")
        df = df[mask]
        print(f"  After CE filter: {df.shape}")

    # Convert to numeric PSI values (range 0-1)
    df = df.apply(pd.to_numeric, errors="coerce")

    # Exon coordinate info is encoded in index: gene:chr:start:end:strand:CE:event_id
    df.index.name = "event_id"

    # Save full PSI matrix
    psi_out = os.path.join(args.outdir, f"PRAD_{args.event_type}_PSI_matrix.tsv.gz")
    df.to_csv(psi_out, sep="\t", compression="gzip")
    print(f"PSI matrix saved: {psi_out}")
    print(f"  Events: {df.shape[0]:,}  Samples: {df.shape[1]:,}")

    # Summary statistics per event
    summary = pd.DataFrame({
        "mean_psi":    df.mean(axis=1),
        "sd_psi":      df.std(axis=1),
        "n_nonNA":     df.notna().sum(axis=1),
        "median_psi":  df.median(axis=1),
    })
    summary.to_csv(os.path.join(args.outdir, f"PRAD_{args.event_type}_PSI_summary.tsv"), sep="\t")
    print("Summary stats saved.")

if __name__ == "__main__":
    main()
