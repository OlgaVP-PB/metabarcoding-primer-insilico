#!/usr/bin/env python3
"""WoRMS habitat flags per genus (SOP step 1.6 / 9). Slow (4-8 genera/s): start it early, it resumes.

usage: python scripts/02_worms.py config.json [threads]
Reads genera from work/inter/genera.txt (written by 04_pcr_genomes.py and 05_scan_barcodes.py),
appends one JSON line per genus to work/ref/worms/worms_genera.jsonl.
"""
import json
import os
import sys
import time
import urllib.parse
from concurrent.futures import ThreadPoolExecutor

sys.path.insert(0, os.path.dirname(__file__))
from common import http_get, load_config, p  # noqa: E402

cfg = load_config(sys.argv[1])
threads = int(sys.argv[2]) if len(sys.argv) > 2 else 4
out = p(cfg, "ref", "worms", "worms_genera.jsonl")
done = {json.loads(l)["query"] for l in open(out) if l.strip()} if os.path.exists(out) else set()
genera = [g.strip() for g in open(p(cfg, "inter", "genera.txt")) if g.strip()]
todo = [g for g in dict.fromkeys(genera) if g not in done]
print(f"{len(todo)} genera to look up", flush=True)


def look(batch):
    u = ("https://www.marinespecies.org/rest/AphiaRecordsByMatchNames?" +
         "&".join("scientificnames[]=" + urllib.parse.quote(x) for x in batch) + "&marine_only=false")
    try:
        txt = http_get(u, cfg, timeout=120, tries=4)
        res = json.loads(txt) if txt.strip() else [[] for _ in batch]
    except RuntimeError:
        res = None
    lines = []
    for q, hits in zip(batch, res or [None] * len(batch)):
        h = next((x for x in hits if x.get("status") == "accepted"), hits[0]) if hits else None
        lines.append(json.dumps({"query": q, "ok": res is not None, "AphiaID": h and h.get("AphiaID"),
                                 "phylum": h and h.get("phylum"), "isMarine": h and h.get("isMarine"),
                                 "isBrackish": h and h.get("isBrackish"), "isFreshwater": h and h.get("isFreshwater"),
                                 "isTerrestrial": h and h.get("isTerrestrial")}))
    return lines


with open(out, "a") as fh, ThreadPoolExecutor(threads) as ex:
    for n, lines in enumerate(ex.map(look, [todo[i:i + 50] for i in range(0, len(todo), 50)]), 1):
        fh.write("\n".join(lines) + "\n")
        fh.flush()
        if n % 40 == 0:
            print(f"{n * 50}/{len(todo)}", flush=True)
print("done")
