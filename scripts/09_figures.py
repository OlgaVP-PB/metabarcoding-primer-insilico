#!/usr/bin/env python3
"""Step 11: heatmaps - coverage by phylum (pairs on genomes, forward sites in barcodes) and off-target binding.

usage: python scripts/09_figures.py config.json [min_genome_species_per_phylum=10]
"""
import os
import sys

import matplotlib
import numpy as np
import pandas as pd

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

sys.path.insert(0, os.path.dirname(__file__))
from common import load_config, p, primers_and_pairs  # noqa: E402

cfg = load_config(sys.argv[1])
nmin = int(sys.argv[2]) if len(sys.argv) > 2 else 10
seqs, pairs = primers_and_pairs(cfg)
fwd = sorted({f for f, _, _ in pairs.values()})
T, Fd = p(cfg, "results", "tables"), p(cfg, "results", "figures")
plt.rcParams.update({"font.size": 8, "axes.titlesize": 9, "savefig.dpi": 300, "savefig.bbox": "tight"})


def heat(ax, M, rows, cols, title, cmap="cividis"):
    im = ax.imshow(M, aspect="auto", cmap=cmap, vmin=0, vmax=1)
    ax.set_xticks(range(len(cols)), cols)
    ax.set_yticks(range(len(rows)), rows)
    ax.xaxis.tick_top()
    ax.tick_params(length=0)
    for s in ax.spines.values():
        s.set_visible(False)
    for i in range(M.shape[0]):
        for j in range(M.shape[1]):
            v = M[i, j]
            ax.text(j, i, "n.d." if np.isnan(v) else f"{v * 100:.0f}", ha="center", va="center", fontsize=7,
                    color="0.4" if np.isnan(v) else ("white" if v < 0.55 else "black"))
    ax.set_title(title, loc="left", pad=16)
    return im


cov = pd.read_csv(os.path.join(T, "coverage_by_taxon.csv"))
ph = cov[(cov.level == "phylum") & (cov.genome_species >= nmin)].sort_values("barcode_species", ascending=False)
M1 = ph[[f"{n}_clean" for n in pairs]].values.astype(float)
M2 = ph[[f"{f}_site_clean" for f in fwd]].values.astype(float)
fig, (a1, a2) = plt.subplots(1, 2, figsize=(7, 0.32 * len(ph) + 1.6), gridspec_kw={"width_ratios": [len(pairs), len(fwd)], "wspace": 0.08})
im = heat(a1, M1, [f"{t} ({int(n)})" for t, n in zip(ph.taxon, ph.genome_species)], list(pairs), "Pairs on complete genomes")
heat(a2, M2, [f"{int(n)}" for n in ph.barcode_species], fwd, "Forward site, barcodes")
a2.yaxis.tick_right()
cb = fig.colorbar(im, ax=[a1, a2], orientation="horizontal", fraction=0.04, pad=0.04, aspect=40)
cb.set_label("Species predicted to amplify cleanly (%)")
cb.set_ticks([0, 0.5, 1], labels=["0", "50", "100"])
fig.savefig(os.path.join(Fd, "coverage_by_phylum.png"))
plt.close(fig)

parts = []
for f, lab in [("offtarget_bacteria.csv", "Bacteria"), ("offtarget_nontarget_organelles.csv", None)]:
    path = os.path.join(T, f)
    if os.path.exists(path):
        d = pd.read_csv(path)
        if lab:
            # sum over bacterial groups: one row per pair (units = genomes)
            d = d.groupby("pair", as_index=False)[["tested", "with_any_product"]].sum().assign(group=lab)
        parts.append(d)
if parts:
    d = pd.concat(parts)
    d = d[d.tested >= 10]
    piv = d.pivot_table(index="group", columns="pair", values="with_any_product", aggfunc="sum") / \
        d.pivot_table(index="group", columns="pair", values="tested", aggfunc="max")
    fig, ax = plt.subplots(figsize=(3.6, 0.32 * len(piv) + 1.4))
    im = heat(ax, piv[list(pairs)].values, list(piv.index), list(pairs), "Genomes with a predicted product", cmap="magma")
    cb = fig.colorbar(im, ax=ax, orientation="horizontal", fraction=0.05, pad=0.05)
    cb.set_label("Share of genomes (%)")
    cb.set_ticks([0, 0.5, 1], labels=["0", "50", "100"])
    fig.savefig(os.path.join(Fd, "offtarget.png"))
    plt.close(fig)
print("figures in", Fd)
