#!/usr/bin/env python3
"""Steps 6 and 9: coverage tables by taxon, focus groups, habitat (WoRMS) and national-checklist overlays.

usage: python scripts/08_summarise.py config.json
writes work/results/tables/{coverage_by_taxon,overall_coverage,coverage_by_habitat,focus_groups}.csv
Focus groups (optional) come from config "focus_groups": [["Copepoda","class"], ["Daphnia","genus"], ...]
"""
import json
import os
import sys

import pandas as pd

sys.path.insert(0, os.path.dirname(__file__))
from common import load_config, p, primers_and_pairs  # noqa: E402

cfg = load_config(sys.argv[1])
seqs, pairs = primers_and_pairs(cfg)
fwd = sorted({f for f, _, _ in pairs.values()})
T = p(cfg, "results", "tables")
gen = pd.read_csv(p(cfg, "inter", "pcr_genomes_species.tsv"), sep="\t", low_memory=False)
bc = pd.read_csv(p(cfg, "inter", "barcode_scan.tsv"), sep="\t", low_memory=False)
for c in ["genus", "family", "order", "class", "phylum"]:
    gen[c] = gen[c].fillna("")
    bc[c] = bc[c].fillna("")


def summary(g_sel, b_sel):
    r = {"genome_species": len(g_sel), "barcode_species": len(b_sel)}
    for name in pairs:
        vc = g_sel[f"{name}_status"].value_counts(normalize=True)
        r[f"{name}_clean"] = round(vc.get("clean", 0), 3)
        r[f"{name}_weak"] = round(vc.get("weak", 0), 3)
        r[f"{name}_fail"] = round(vc.get("fail", 0) + vc.get("no_site", 0), 3)
    for f in fwd:
        s = b_sel[f"{f}_site"]
        s = s[s != "not_located"]
        r[f"{f}_site_clean"] = round((s == "clean").mean(), 3) if len(s) else None
        r[f"{f}_site_located"] = len(s)
    return r


# coverage by taxon
rows = []
for lvl in ["phylum", "class", "order", "family"]:
    for t in sorted((set(gen[lvl]) | set(bc[lvl])) - {""}):
        rows.append({"level": lvl, "taxon": t, **summary(gen[gen[lvl] == t], bc[bc[lvl] == t])})
pd.DataFrame(rows).to_csv(os.path.join(T, "coverage_by_taxon.csv"), index=False)

# national checklist subset
ov = {"All " + cfg["target_lineage"]: summary(gen, bc)}
cl = p(cfg, "ref", "checklist", "checklist_species.tsv")
if os.path.exists(cl):
    sp = set(pd.read_csv(cl, sep="\t").species.dropna())
    ov[cfg["national_checklist_name"]] = summary(gen[gen.species.isin(sp)], bc[bc.species.isin(sp)])
    covered = len(sp & (set(gen.species) | set(bc.species)))
    print(f"{cfg['national_checklist_name']}: {covered} of {len(sp)} checklist species have a reference sequence "
          f"(all kingdoms in the checklist; restrict to {cfg['target_lineage']} before quoting)")
pd.DataFrame(ov).T.to_csv(os.path.join(T, "overall_coverage.csv"))

# habitat from WoRMS, homonyms dropped (WoRMS phylum must equal the NCBI/MIDORI phylum)
wf = p(cfg, "ref", "worms", "worms_genera.jsonl")
if os.path.exists(wf):
    wm = pd.read_json(wf, lines=True).drop_duplicates("query", keep="last")
    wm = wm[wm.AphiaID.notna()]
    gp = pd.concat([gen[["genus", "phylum"]], bc[["genus", "phylum"]]]).drop_duplicates("genus")
    wm = wm.merge(gp, left_on="query", right_on="genus", suffixes=("_worms", ""))
    wm = wm[wm.phylum_worms == wm.phylum]

    def hab(r):
        m, fw, te = (r.isMarine == 1) or (r.isBrackish == 1), r.isFreshwater == 1, r.isTerrestrial == 1
        if m and not fw and not te:
            return "marine/brackish"
        if fw and not m and not te:
            return "freshwater"
        if te and not m and not fw:
            return "terrestrial"
        if (m or fw) and not te:
            return "marine+freshwater"
        if (m or fw) and te:
            return "aquatic+terrestrial"
        return "unknown"
    g2h = dict(zip(wm.genus, wm.apply(hab, axis=1)))
    gen["habitat"] = gen.genus.map(g2h).fillna("not in WoRMS")
    bc["habitat"] = bc.genus.map(g2h).fillna("not in WoRMS")
    H = {h: summary(gen[gen.habitat == h], bc[bc.habitat == h]) for h in sorted(set(gen.habitat) | set(bc.habitat))}
    pd.DataFrame(H).T.to_csv(os.path.join(T, "coverage_by_habitat.csv"))
    print(f"habitat known for {(gen.habitat != 'not in WoRMS').mean():.0%} of genome species, "
          f"{(bc.habitat != 'not in WoRMS').mean():.0%} of barcode species")

# focus groups
fg = cfg.get("focus_groups", [])
if fg:
    F = [{"group": f"{t} ({lvl})", **summary(gen[gen[lvl] == t], bc[bc[lvl] == t])} for t, lvl in fg]
    pd.DataFrame(F).to_csv(os.path.join(T, "focus_groups.csv"), index=False)
print(json.dumps(ov, indent=1))
