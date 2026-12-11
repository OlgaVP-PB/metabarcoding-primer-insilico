#!/usr/bin/env python3
"""Steps 3-4: in silico PCR of every pair on complete genomes, NCBI ranks attached, one record per species.

usage: python scripts/04_pcr_genomes.py config.json
writes work/inter/pcr_genomes.tsv (all records) and work/inter/pcr_genomes_species.tsv (target lineage,
one per species, EBP preferred); adds the genera to work/inter/genera.txt
"""
import os
import sys

import pandas as pd

sys.path.insert(0, os.path.dirname(__file__))
import pcrtools as pt  # noqa: E402
from common import load_config, p, primers_and_pairs, read_fasta  # noqa: E402

cfg = load_config(sys.argv[1])
seqs, pairs = primers_and_pairs(cfg)
kw = dict(max_tot=cfg.get("max_mismatches", 3), k3=cfg.get("three_prime_zone", 4))
rows = []
for h, s in read_fasta(open(p(cfg, "inter", "regions.fa"))):
    acc, org, lin, annotated, src = h.split("|")
    r = {"acc": acc, "org": org, "lin": lin, "src": src}
    for name, (f, rv, rng) in pairs.items():
        fn = pt.pcr if annotated == "1" else pt.pcr_both_strands
        res = fn(s, seqs[f], seqs[rv], rng, **kw)
        for k, v in res.items():
            r[f"{name}_{k}"] = v
    rows.append(r)
df = pd.DataFrame(rows)
df["species"] = df.org.str.split().str[:2].str.join(" ")

# ranks from NCBI taxonomy
T = p(cfg, "ref", "taxdump")
need = set(df.org) | set(df.species)
name2tax = {}
with open(os.path.join(T, "names.dmp")) as fh:
    for line in fh:
        x = line.split("\t|\t")
        if x[3].startswith("scientific name") and x[1] in need:
            name2tax[x[1]] = x[0]
df["taxid"] = df.org.map(name2tax).fillna(df.species.map(name2tax))
ids = set(df.taxid.dropna())
cols = ["taxid", "name", "sp", "genus", "family", "order", "class", "phylum", "kingdom", "domain"]
rl = []
with open(os.path.join(T, "rankedlineage.dmp")) as fh:
    for line in fh:
        if line.split("\t", 1)[0] in ids:
            rl.append(dict(zip(cols, [x.strip() for x in line.rstrip("\n").split("\t|")[:10]])))
df = df.merge(pd.DataFrame(rl)[["taxid", "genus", "family", "order", "class", "phylum", "kingdom", "domain"]],
              on="taxid", how="left")
df.to_csv(p(cfg, "inter", "pcr_genomes.tsv"), sep="\t", index=False)

tgt = df[df.lin.str.contains(cfg["target_lineage"], na=False)].copy()
tgt["prio"] = (tgt.src != "EBP").astype(int)
tgt = tgt.sort_values(["species", "prio"]).drop_duplicates("species")
tgt.to_csv(p(cfg, "inter", "pcr_genomes_species.tsv"), sep="\t", index=False)
with open(p(cfg, "inter", "genera.txt"), "a") as fh:
    fh.write("\n".join(sorted(set(tgt.genus.dropna()) - {""})) + "\n")
print(f"{len(df)} records; {len(tgt)} {cfg['target_lineage']} species ({(tgt.src == 'EBP').sum()} from EBP)")
for name in pairs:
    print(name, tgt[f"{name}_status"].value_counts(normalize=True).round(3).to_dict())
