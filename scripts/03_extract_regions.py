#!/usr/bin/env python3
"""Step 2: cut the target region (+ flanks) from annotated organelle genomes; keep unannotated ones whole.

usage: python scripts/03_extract_regions.py config.json
writes work/inter/regions_<source>.fa (header: acc|organism|lineage|annotated|source)
"""
import glob
import gzip
import os
import sys

sys.path.insert(0, os.path.dirname(__file__))
from common import load_config, p  # noqa: E402
from gbtools import extract, parse_gb  # noqa: E402

cfg = load_config(sys.argv[1])
regex, flank = cfg["target_gene_regex"], cfg.get("flank_bp", 150)
sources = [("RefSeq", f) for f in sorted(glob.glob(p(cfg, "ref", "refseq_*.gbff.gz")))]
sources += [("EBP", p(cfg, "ref", "ebp", "ebp_organelle.gb"))]
with open(p(cfg, "inter", "regions.fa"), "w") as out:
    for src, path in sources:
        if not os.path.exists(path):
            continue
        fh = gzip.open(path, "rt") if path.endswith(".gz") else open(path)
        n = cut = whole = 0
        for rec in parse_gb(fh, regex):
            n += 1
            x = extract(rec, flank)
            if x:
                cut += 1
                out.write(f">{rec['acc']}|{rec['org']}|{rec['lin']}|1|{src}\n{x}\n")
            elif len(rec["seq"]) < 60000:  # unannotated: scanned on both strands later
                whole += 1
                out.write(f">{rec['acc']}|{rec['org']}|{rec['lin']}|0|{src}\n{rec['seq']}\n")
        print(f"{src} {os.path.basename(path)}: {n} records, {cut} cut from annotation, {whole} kept whole")
