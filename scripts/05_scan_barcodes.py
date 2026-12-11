#!/usr/bin/env python3
"""Step 5: forward-site scan in the barcode database (one sequence per species) + amplicons for resolution.

Reverse sites are NOT scored here: barcode records usually stop at (or trim off) the reverse primer site.
A forward site is accepted only at the expected distance from an anchor primer (offset measured from the
data on clean pairs), otherwise it is 'not_located'.

usage: python scripts/05_scan_barcodes.py config.json
writes work/inter/barcode_scan.tsv and work/inter/amplicons_<pair-region>.fa
"""
import gzip
import glob
import os
import sys
from collections import Counter

import pandas as pd

sys.path.insert(0, os.path.dirname(__file__))
import pcrtools as pt  # noqa: E402
from common import load_config, p, primers_and_pairs, read_fasta  # noqa: E402

cfg = load_config(sys.argv[1])
seqs, pairs = primers_and_pairs(cfg)
fwd = sorted({f for f, _, _ in pairs.values()})
k3, mx = cfg.get("three_prime_zone", 4), cfg.get("max_mismatches", 3)

# phyla belonging to the target lineage, from NCBI taxonomy
target_phyla = set()
with open(p(cfg, "ref", "taxdump", "rankedlineage.dmp")) as fh:
    for line in fh:
        x = [v.strip() for v in line.rstrip("\n").split("\t|")[:10]]
        if x[8] == cfg["target_lineage"] and x[7]:
            target_phyla.add(x[7])

path = next(iter(glob.glob(p(cfg, "ref", "barcodes", "*.fasta.gz"))))
rows = []
for h, s in read_fasta(gzip.open(path, "rt")):
    s = s.upper()
    acc = h.split(";")[0]
    tax = dict(t.split(":", 1) for t in h.split("tax=")[1].strip().rstrip(";").split(","))
    tax = {k: v.rsplit("_", 1)[0] for k, v in tax.items()}
    r = {"acc": acc, "len": len(s), "phylum": tax.get("p", ""), "class": tax.get("c", ""), "order": tax.get("o", ""),
         "family": tax.get("f", ""), "genus": tax.get("g", ""), "species": tax.get("s", ""), "seq": s}
    for f in fwd:
        b = pt.best_forward_site(s, seqs[f], k3)
        r[f"{f}_pos"], r[f"{f}_tot"], r[f"{f}_3p"] = b if b else (None, None, None)
    rows.append(r)
df = pd.DataFrame(rows)
for c in ["class", "order", "family", "genus"]:  # MIDORI placeholders like 'order_Vannellidae'
    df[c] = df[c].where(~df[c].str.match(r"^(class|order|family|genus)_"), "")
df = df[df.phylum.isin(target_phyla)].copy()

# anchoring: measure the modal offset between primer pairs on clean sites, then accept sites near it
offsets = {}
for a, b in cfg.get("forward_anchor_pairs", []):
    ok = df[(df[f"{a}_tot"] <= 1) & (df[f"{b}_tot"] <= 1)]
    if len(ok):
        offsets[(a, b)] = Counter((ok[f"{a}_pos"] - ok[f"{b}_pos"]).astype(int)).most_common(1)[0][0]
        print(f"offset {a}-{b}: {offsets[(a, b)]} (from {len(ok)} clean pairs)")
tol = cfg.get("anchor_tolerance_bp", 3)


def status(r, f):
    if pd.isna(r[f"{f}_pos"]):
        return "not_located"
    tot, t3 = r[f"{f}_tot"], r[f"{f}_3p"]
    anchored = False
    for (a, b), off in offsets.items():
        other, exp = (b, off) if f == a else (a, -off) if f == b else (None, None)
        if other and not pd.isna(r[f"{other}_pos"]) and r[f"{other}_tot"] <= mx + 1 and abs((r[f"{f}_pos"] - r[f"{other}_pos"]) - exp) <= tol:
            anchored = True
    if anchored or (not offsets and tot <= mx + 1) or tot <= 2:
        return pt.classify(tot, t3, mx)
    return "not_located"


for f in fwd:
    df[f"{f}_site"] = df.apply(lambda r: status(r, f), axis=1)

# amplicons per forward primer region (pairs sharing a forward primer share the amplicon region)
for name, (f, rv, rng) in pairs.items():
    ins = (rng[0] + rng[1]) // 2
    L = len(seqs[f])
    out = p(cfg, "inter", f"amplicons_{name}.fa")
    with open(out, "w") as w:
        for r in df.itertuples():
            pos = getattr(r, f"{f}_pos")
            if getattr(r, f"{f}_site") != "not_located" and pos is not None and pos == pos and pos + L + ins <= r.len:
                w.write(f">{r.species}|{r.genus}|{r.family}|{r.order}|{r.phylum}\n{r.seq[int(pos) + L:int(pos) + L + ins]}\n")
df.drop(columns=["seq"]).to_csv(p(cfg, "inter", "barcode_scan.tsv"), sep="\t", index=False)
with open(p(cfg, "inter", "genera.txt"), "a") as fh:
    fh.write("\n".join(sorted(set(df.genus) - {""})) + "\n")
print(f"{len(df)} {cfg['target_lineage']} species scanned from {os.path.basename(path)}")
for f in fwd:
    s = df[f"{f}_site"]
    print(f, s.value_counts(normalize=True).round(3).to_dict())
