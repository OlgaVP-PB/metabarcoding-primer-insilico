"""Shared helpers: configuration, paths, polite HTTP with retries."""
import json
import os
import sys
import time
import urllib.parse
import urllib.request

import pandas as pd


def load_config(path):
    with open(path) as fh:
        cfg = json.load(fh)
    base = os.path.dirname(os.path.dirname(os.path.abspath(path)))  # repo root
    cfg["_root"] = base
    cfg["_work"] = os.path.join(base, cfg.get("workdir", "work"))
    for sub in ["ref", "ref/ebp", "ref/barcodes", "ref/bact", "ref/taxdump", "ref/checklist", "ref/worms",
                "inter", "results/tables", "results/figures"]:
        os.makedirs(os.path.join(cfg["_work"], sub), exist_ok=True)
    return cfg


def p(cfg, *parts):
    return os.path.join(cfg["_work"], *parts)


def primers_and_pairs(cfg):
    pr = pd.read_csv(os.path.join(cfg["_root"], cfg["primers"]), sep="\t")
    pa = pd.read_csv(os.path.join(cfg["_root"], cfg["pairs"]), sep="\t")
    seqs = dict(zip(pr["id"], pr["sequence"].str.upper().str.replace("I", "N")))
    tol = cfg.get("insert_tolerance_bp", 30)
    pairs = {r.pair: (r.forward, r.reverse, (int(r.expected_insert_bp) - tol, int(r.expected_insert_bp) + tol))
             for r in pa.itertuples()}
    return seqs, pairs


def http_get(url, cfg, headers=None, timeout=300, tries=5, pause=0.0):
    """GET with back-off. pause > 0 keeps under rate limits (NCBI E-utilities: 0.4 s)."""
    h = {"User-Agent": cfg.get("user_agent", "primer-insilico")}
    h.update(headers or {})
    last = None
    for k in range(tries):
        try:
            if pause:
                time.sleep(pause)
            return urllib.request.urlopen(urllib.request.Request(url, headers=h), timeout=timeout).read()
        except Exception as e:  # noqa: BLE001
            last = e
            print(f"  retry {k + 1}/{tries}: {str(e)[:100]}", file=sys.stderr, flush=True)
            time.sleep(5 * (k + 1))
    raise RuntimeError(f"failed: {url}: {last}")


def enc(d):
    """URL-encode with %20 for spaces (GoaT refuses '+')."""
    return urllib.parse.urlencode(d, quote_via=urllib.parse.quote)


def read_fasta(fh):
    """Multi-line FASTA reader (MIDORI2 wraps at 60 bases)."""
    h, buf = None, []
    for line in fh:
        if line.startswith(">"):
            if h is not None:
                yield h, "".join(buf)
            h, buf = line[1:].rstrip("\n"), []
        else:
            buf.append(line.strip())
    if h is not None:
        yield h, "".join(buf)
