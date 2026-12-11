#!/usr/bin/env python3
"""Step 7: taxonomic resolution of each pair's amplicon (exact sequence and OTU clustering with vsearch).

One amplicon per species: from the barcode database where available, else from the complete genome.
Pairs that share a forward primer and insert length give the same region; it is clustered once.

usage: python scripts/07_resolution.py config.json [threads]
writes work/results/tables/resolution_overall.csv and resolution_by_taxon.csv
"""
import os
import re
import subprocess
import sys

import pandas as pd

sys.path.insert(0, os.path.dirname(__file__))
from common import load_config, p, primers_and_pairs, read_fasta  # noqa: E402

cfg = load_config(sys.argv[1])
threads = sys.argv[2] if len(sys.argv) > 2 else "2"
seqs, pairs = primers_and_pairs(cfg)
ident = cfg.get("otu_identity", 0.97)
gen = pd.read_csv(p(cfg, "inter", "pcr_genomes_species.tsv"), sep="\t")

regions = {}
for name, (f, r, rng) in pairs.items():
    regions.setdefault((f, rng), []).append(name)

overall, bytax = [], []
for (f, rng), names in regions.items():
    label = "_".join(names)
    amp = {}
    for h, s in read_fasta(open(p(cfg, "inter", f"amplicons_{names[0]}.fa"))):
        sp, g, fa, o, ph = h.split("|")
        amp[sp] = (s, g, fa, o, ph)
    for _, r in gen.iterrows():  # species with no barcode: take the genome amplicon
        a = r.get(f"{names[0]}_amplicon")
        if r.species not in amp and isinstance(a, str) and len(a) >= rng[0]:
            amp[r.species] = (a, r.genus, r.family, r.order, r.phylum)
    tx = pd.DataFrame([(i, sp, *v) for i, (sp, v) in enumerate(amp.items())],
                      columns=["sid", "species", "seq", "genus", "family", "order", "phylum"])
    tx = tx[tx.seq.str.upper().str.count(r"[^ACGT]") <= 3].copy()
    fa_path = p(cfg, "inter", f"res_{label}.fa")
    with open(fa_path, "w") as w:
        for r in tx.itertuples():
            w.write(f">s{r.sid}\n{r.seq.upper()}\n")
    uc = p(cfg, "inter", f"res_{label}.uc")
    if not os.path.exists(uc):
        subprocess.run(["vsearch", "--cluster_fast", fa_path, "--id", str(ident), "--threads", threads,
                        "--uc", uc, "--qmask", "none", "--quiet"], check=True)
    u = pd.read_csv(uc, sep="\t", header=None, usecols=[0, 8, 9], names=["t", "q", "c"])
    u = u[u.t.isin(["S", "H"])]
    u["otu"] = u.q.where(u.t == "S", u.c)
    u["sid"] = u.q.str[1:].astype(int)
    d = tx.merge(u[["sid", "otu"]], on="sid")
    d["species_exact"] = d.groupby("seq").species.transform("nunique") == 1
    for lvl in ["species", "genus", "family"]:
        n = d[d[lvl].fillna("") != ""].groupby("otu")[lvl].nunique()
        d[f"{lvl}_otu"] = d.otu.map(n) == 1
    cols = ["species_exact", "species_otu", "genus_otu", "family_otu"]
    overall.append({"region": label, "species": len(d), **{c: round(d[c].mean(), 3) for c in cols}})
    for lvl in ["phylum", "order", "family"]:
        g = d[d[lvl].fillna("") != ""].groupby(lvl)
        t = g[cols].mean().round(3)
        t.insert(0, "n", g.size())
        t.insert(0, "level", lvl)
        t.insert(0, "region", label)
        bytax.append(t.reset_index().rename(columns={lvl: "taxon"}))
    print(overall[-1])
pd.DataFrame(overall).to_csv(p(cfg, "results", "tables", "resolution_overall.csv"), index=False)
pd.concat(bytax).to_csv(p(cfg, "results", "tables", "resolution_by_taxon.csv"), index=False)
