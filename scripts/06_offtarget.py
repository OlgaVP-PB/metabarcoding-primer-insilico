#!/usr/bin/env python3
"""Step 8: off-target binding in bacteria and non-target eukaryotic organelles, with the C scanner.

usage: python scripts/06_offtarget.py config.json
writes work/results/tables/offtarget_bacteria.csv and offtarget_nontarget_organelles.csv
"""
import glob
import gzip
import os
import re
import subprocess
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(__file__))
import pcrtools as pt  # noqa: E402
from common import load_config, p, primers_and_pairs, read_fasta  # noqa: E402
from gbtools import parse_gb  # noqa: E402

cfg = load_config(sys.argv[1])
seqs, pairs = primers_and_pairs(cfg)
here = os.path.dirname(os.path.abspath(__file__))
binary = p(cfg, "inter", "scan")
subprocess.run(["gcc", "-O3", "-march=native", "-o", binary, os.path.join(here, "scan.c")], check=True)
mx, MM = cfg.get("max_mismatches", 3), cfg.get("offtarget_max_mismatches", 5)
lo, hi = cfg.get("offtarget_insert_range", [150, 700])

# forward primers bind as written (3' right); reverse primers as reverse complement (3' left)
args = []
for f in sorted({f for f, _, _ in pairs.values()}):
    args += [f, seqs[f], "R"]
for r in sorted({r for _, r, _ in pairs.values()}):
    args += [r + "rc", pt.rc(seqs[r]), "L"]


def scan(fasta, out):
    if not os.path.exists(out):
        with open(out, "w") as fh:
            subprocess.run([binary, fasta, str(MM)] + args, stdout=fh, check=True)
    s = pd.read_csv(out, sep="\t", header=None, names=["rec", "strand", "primer", "pos", "mm", "m3", "len"])
    s["rec"] = s.rec.astype(str).str.split(".").str[0]
    s["st"] = [pt.classify(a, b, mx) for a, b in zip(s.mm, s.m3)]
    return s[s.st != "fail"]


def products(s, recgroup, recunit=None, tested=None):
    """Per pair and group: units (genomes, or records when recunit is None) with any / clean product.
    Windowed search, never a full join."""
    recunit = recunit or {k: k for k in recgroup}
    unitgroup = {recunit[k]: g for k, g in recgroup.items()}
    rows = []
    tested = tested if tested is not None else pd.Series(unitgroup).value_counts()
    for name, (f, r, _) in pairs.items():
        Lf = len(seqs[f])
        F, R = s[s.primer == f], s[s.primer == r + "rc"]
        Rg = {k: (g.pos.values, (g.st == "clean").values) for k, g in R.groupby(["rec", "strand"])}
        anyr, cleanr = set(), set()
        for key, g in F.groupby(["rec", "strand"]):
            if key not in Rg:
                continue
            rp, rc_ = Rg[key]
            o = np.argsort(rp)
            rp, rc_ = rp[o], rc_[o]
            for pos, fc in zip(g.pos.values, (g.st == "clean").values):
                a, b = np.searchsorted(rp, pos + Lf + lo), np.searchsorted(rp, pos + Lf + hi, side="right")
                if b > a:
                    anyr.add(recunit.get(key[0], key[0]))
                    if fc and rc_[a:b].any():
                        cleanr.add(recunit.get(key[0], key[0]))
        for grp, n in tested.items():
            recs = {u for u, v in unitgroup.items() if v == grp}
            rows.append({"group": grp, "tested": n, "pair": name,
                         "with_clean_product": len(cleanr & recs), "with_any_product": len(anyr & recs)})
    out = pd.DataFrame(rows)
    out["share_any"] = (out.with_any_product / out.tested).round(3)
    return out


# bacteria: one group per genome (map each sequence record to its genome's group)
man = pd.read_csv(p(cfg, "ref", "bact", "bacteria_manifest.tsv"), sep="\t")
org2grp = {" ".join(o.split()[:2]): g for o, g in zip(man.organism, man.group)}
fa = p(cfg, "ref", "bact", "bacteria_sample.fna")
rec2grp, rec2genome = {}, {}
for h, _ in read_fasta(open(fa)):
    acc = h.split()[0].split(".")[0]
    desc = " ".join(h.split()[1:])
    rec2grp[acc] = org2grp.get(" ".join(h.split()[1:3]), "unassigned")
    # one genome = organism + strain; its chromosomes and plasmids count once
    rec2genome[acc] = re.split(r",| chromosome| plasmid| complete| genome", desc)[0].strip()
# denominator from the manifest: genomes downloaded per group
b = products(scan(fa, p(cfg, "inter", "sites_bacteria.tsv")), rec2grp, rec2genome, tested=man.group.value_counts())
b.to_csv(p(cfg, "results", "tables", "offtarget_bacteria.csv"), index=False)
print(b.groupby("pair")[["with_any_product", "with_clean_product"]].sum())

# non-target eukaryotic organelles (+ EBP plastids), grouped by lineage keyword
GROUPS = [("Fungi", "Fungi"), ("Streptophyta", "Land plants"), ("Chlorophyta", "Green algae"), ("Rhodophyta", "Red algae"),
          ("Stramenopiles", "Stramenopiles"), ("Alveolata", "Alveolates"), ("Rhizaria", "Rhizaria"),
          ("Amoebozoa", "Amoebozoa"), ("Haptophyta", "Haptophytes"), ("Cryptophyceae", "Cryptophytes"),
          ("Discoba", "Discoba"), ("Metazoa", "Animals")]
nt = p(cfg, "inter", "nontarget_organelles.fa")
grp = {}
with open(nt, "w") as w:
    files = glob.glob(p(cfg, "ref", "refseq_*.gbff.gz")) + glob.glob(p(cfg, "ref", "ebp", "*.gb"))
    for path in files:
        fh = gzip.open(path, "rt") if path.endswith(".gz") else open(path)
        for rec in parse_gb(fh, cfg["target_gene_regex"]):
            if cfg["target_lineage"] in rec["lin"]:
                continue
            g = next((name for key, name in GROUPS if key in rec["lin"]), "Other eukaryotes")
            grp[rec["acc"].split(".")[0]] = g
            w.write(f">{rec['acc']}\n{rec['seq']}\n")
e = products(scan(nt, p(cfg, "inter", "sites_nontarget.tsv")), grp)
e.to_csv(p(cfg, "results", "tables", "offtarget_nontarget_organelles.csv"), index=False)
print(e.pivot_table(index="group", columns="pair", values="share_any"))
