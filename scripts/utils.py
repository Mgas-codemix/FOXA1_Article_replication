#!/usr/bin/env python3
"""
utils.py — shared Python utility functions for the FOXA1 splicing analysis pipeline.
"""

import os
import yaml
import numpy as np
import pandas as pd


# ---------------------------------------------------------------------------
# Config
# ---------------------------------------------------------------------------

def load_config(path="config/config.yaml"):
    """Load project YAML configuration."""
    with open(path) as fh:
        return yaml.safe_load(fh)


# ---------------------------------------------------------------------------
# I/O helpers
# ---------------------------------------------------------------------------

def ensure_dir(path):
    """Create directory (and parents) if it does not exist."""
    os.makedirs(path, exist_ok=True)
    return path


def save_figure(fig, name, cfg=None, dpi=300, close=True):
    """Save a matplotlib figure to results/figures/<name>.pdf."""
    import matplotlib.pyplot as plt

    if cfg is None:
        cfg = load_config()
    outdir = cfg["paths"]["figures"]
    ensure_dir(outdir)
    outfile = os.path.join(outdir, f"{name}.pdf")
    fig.savefig(outfile, dpi=dpi, bbox_inches="tight")
    print(f"Saved: {outfile}")
    if close:
        plt.close(fig)
    return outfile


# ---------------------------------------------------------------------------
# Genomics helpers
# ---------------------------------------------------------------------------

def parse_event_id(event_id):
    """
    Parse a Whippet/PanCan event ID of the form
    GENE:chr:start:end:strand:TYPE or GENE:chr:start:end:strand:TYPE:id.

    Returns a dict with keys: gene, chrom, start, end, strand, event_type.
    """
    parts = event_id.split(":")
    if len(parts) < 6:
        return None
    return {
        "gene":       parts[0],
        "chrom":      parts[1],
        "start":      int(parts[2]),
        "end":        int(parts[3]),
        "strand":     parts[4],
        "event_type": parts[5],
    }


# ---------------------------------------------------------------------------
# Statistics helpers
# ---------------------------------------------------------------------------

def empirical_pval(observed, null_dist):
    """Two-sided empirical p-value from a null distribution (array-like)."""
    null = np.asarray(null_dist)
    return float(np.mean(np.abs(null) >= np.abs(observed)))


def fdr_bh(p_values):
    """Benjamini-Hochberg FDR correction. Returns adjusted p-values."""
    p = np.asarray(p_values, dtype=float)
    n = len(p)
    order = np.argsort(p)
    ranks = np.empty(n, dtype=int)
    ranks[order] = np.arange(1, n + 1)
    adjusted = np.minimum(1.0, p * n / ranks)
    # Enforce monotonicity (cumulative minimum from the largest rank down)
    largest_first = adjusted[order[::-1]]
    cummin_largest_first = np.minimum.accumulate(largest_first)
    restored_order = cummin_largest_first[::-1]
    adjusted = restored_order[np.argsort(order)]
    return adjusted


def signed_log10(x):
    """Signed log10 transformation suitable for volcano plots.

    Adds a small epsilon (1e-300) to prevent log10(0) numerical errors.
    """
    x = np.asarray(x, dtype=float)
    epsilon = 1e-300  # prevent log10(0) / -inf for zero values
    return np.sign(x) * np.log10(np.abs(x) + epsilon)


# ---------------------------------------------------------------------------
# PSI matrix utilities
# ---------------------------------------------------------------------------

def filter_psi_matrix(df, min_samples=10, min_psi=0.0, max_psi=1.0):
    """
    Filter a PSI matrix (events × samples).

    Keeps events where at least `min_samples` non-NaN values exist and
    mean PSI is within [min_psi, max_psi].
    """
    n_valid = df.notna().sum(axis=1)
    mean_psi = df.mean(axis=1)
    mask = (n_valid >= min_samples) & (mean_psi >= min_psi) & (mean_psi <= max_psi)
    return df.loc[mask]
