#!/usr/bin/env python3
"""Step 1 of the SOP: download all reference sets and write a manifest.

usage: python scripts/01_download.py config/coi_example.json [refseq ebp barcodes bacteria taxdump checklist]
(no step names = all). Every step skips files that already exist, so a rerun resumes.
"""
import csv
import gzip
import hashlib
import io
import json
import os
import re
import subprocess
import sys
import zipfile
from datetime import date

sys.path.insert(0, os.path.dirname(__file__))
from common import enc, http_get, load_config, p  # noqa: E402

EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"
MANIFEST = []


def note(dataset, source, release, path, records, role):
    size = os.path.getsize(path) if os.path.exists(path) else 0
    MANIFEST.append({"dataset": dataset, "source": source, "release_or_query": release, "downloaded": str(date.today()),
                     "file": os.path.basename(path), "bytes": size, "records": records, "role": role})


def curl(url, out):
    if os.path.exists(out) and os.path.getsize(out) > 0:
        return
    subprocess.run(["curl", "-sS", "-L", "--fail", "-A", "primer-insilico", "-o", out, url], check=True)


def refseq(cfg):
    org = cfg.get("organelle", "mitochondrion")
    base = f"https://ftp.ncbi.nlm.nih.gov/refseq/release/{org}/"
    idx = http_get(base, cfg).decode()
    files = sorted(set(re.findall(rf'href="({org}\.\d+\.genomic\.gbff\.gz)"', idx)))
    rel = http_get("https://ftp.ncbi.nlm.nih.gov/refseq/release/RELEASE_NUMBER", cfg).decode().strip()
    for f in files:
        out = p(cfg, "ref", f"refseq_{f}")
        curl(base + f, out)
        n = sum(1 for line in gzip.open(out, "rt") if line.startswith("//"))
        note(f"RefSeq {org}", base + f, f"RefSeq release {rel}", out, n, "both primer sites; non-target organelles")


def ebp(cfg):
    """EBP/DToL/ERGA: project membership from GoaT, organelle records from nuccore."""
    out = p(cfg, "ref", "ebp", "goat_assemblies.tsv")
    if not os.path.exists(out):
        rows = {}
        for bp in cfg["ebp_bioprojects"]:
            u = "https://goat.genomehubs.org/api/v2/search?" + enc({"query": f"tax_tree(Eukaryota) AND bioproject={bp}",
                "result": "assembly", "taxonomy": "ncbi", "size": "50000", "fields": "assembly_level,bioproject"})
            txt = http_get(u, cfg, headers={"Accept": "text/tab-separated-values"}).decode()
            for r in csv.DictReader(io.StringIO(txt), delimiter="\t"):
                rows.setdefault(r["assembly_id"], (r.get("taxon_id", ""), r.get("scientific_name", ""), bp))
        with open(out, "w") as fh:
            fh.write("assembly_id\ttaxon_id\tscientific_name\tbioproject\n")
            for a, (t, n, bp) in rows.items():
                fh.write(f"{a}\t{t}\t{n}\t{bp}\n")
    note("EBP assembly list", "GoaT API", "bioprojects " + ",".join(cfg["ebp_bioprojects"]), out,
         sum(1 for _ in open(out)) - 1, "project membership")
    org = cfg.get("organelle", "mitochondrion")
    queries = {"ebp_organelle": f"genome assembly[Title] AND {org}[Title]"}
    if org == "mitochondrion":
        queries["ebp_plastid"] = "genome assembly[Title] AND (chloroplast[Title] OR plastid[Title] OR apicoplast[Title])"
    for name, term in queries.items():
        out = p(cfg, "ref", "ebp", f"{name}.gb")
        if not os.path.exists(out):
            r = json.loads(http_get(EUTILS + "esearch.fcgi?" + enc({"db": "nuccore", "term": term, "usehistory": "y",
                                                                    "retmode": "json", "retmax": 0}), cfg, pause=0.4))["esearchresult"]
            n = int(r["count"])
            with open(out, "wb") as fh:
                for s in range(0, n, 500):
                    fh.write(http_get(EUTILS + "efetch.fcgi?" + enc({"db": "nuccore", "WebEnv": r["webenv"],
                             "query_key": r["querykey"], "rettype": "gbwithparts", "retmode": "text",
                             "retstart": s, "retmax": 500}), cfg, pause=0.4))
                    print(f"  {name} {min(s + 500, n)}/{n}", flush=True)
        note(name, "NCBI nuccore", term, out, open(out, "rb").read().count(b"\n//"), "voucher-backed genomes")


def barcodes(cfg):
    b = cfg["barcode_db"]
    rec = json.loads(http_get(f"https://zenodo.org/api/records/{b['zenodo_record']}", cfg))
    f = next(x for x in rec["files"] if x["key"] == b["zip_name"])
    z = p(cfg, "ref", "barcodes", b["zip_name"])
    curl(f["links"]["self"], z)  # the exact API link; '?download=1' URLs can return HTML
    md5 = hashlib.md5(open(z, "rb").read()).hexdigest()
    if "md5:" + md5 != f.get("checksum"):
        raise SystemExit(f"checksum mismatch for {z}: {md5} vs {f.get('checksum')}")
    with zipfile.ZipFile(z) as zz:
        member = next(m for m in zz.namelist() if re.search(b["member_regex"], m))
        out = p(cfg, "ref", "barcodes", os.path.basename(member))
        if not os.path.exists(out):
            with open(out, "wb") as w:
                w.write(zz.read(member))
    n = sum(1 for line in gzip.open(out, "rt") if line.startswith(">"))
    note(b["name"], f"Zenodo {b['zenodo_record']} {b['zip_name']} ({f.get('checksum')})", rec["metadata"].get("version", ""),
         out, n, "forward sites; resolution")


def bacteria(cfg):
    man = p(cfg, "ref", "bact", "bacteria_manifest.tsv")
    fa = p(cfg, "ref", "bact", "bacteria_sample.fna")
    if os.path.exists(fa):
        return
    acc = []
    for g, t in cfg["bacteria_groups"].items():
        d = json.loads(http_get(f"https://api.ncbi.nlm.nih.gov/datasets/v2/genome/taxon/{t}/dataset_report?"
                                f"filters.reference_only=true&filters.assembly_level=complete_genome&page_size={cfg['bacteria_per_group']}", cfg))
        acc += [(r["accession"], r["organism"]["organism_name"], g) for r in d.get("reports", [])]
    with open(man, "w") as fh:
        fh.write("accession\torganism\tgroup\n" + "\n".join("\t".join(x) for x in acc) + "\n")
    with open(fa, "wb") as out:
        for i in range(0, len(acc), 25):
            ids = ",".join(x[0] for x in acc[i:i + 25])
            z = zipfile.ZipFile(io.BytesIO(http_get(f"https://api.ncbi.nlm.nih.gov/datasets/v2/genome/accession/{ids}"
                                                    "/download?include_annotation_type=GENOME_FASTA", cfg, timeout=900)))
            for n in z.namelist():
                if n.endswith(".fna"):
                    out.write(z.read(n))
    note("Bacterial reference genomes", "NCBI Datasets", "reference_only, complete_genome", fa, len(acc), "off-target")


def taxdump(cfg):
    d = p(cfg, "ref", "taxdump")
    tgz = os.path.join(d, "new_taxdump.tar.gz")
    curl("https://ftp.ncbi.nlm.nih.gov/pub/taxonomy/new_taxdump/new_taxdump.tar.gz", tgz)
    subprocess.run(["tar", "-xzf", tgz, "-C", d, "rankedlineage.dmp", "names.dmp"], check=True)
    note("NCBI taxonomy", "new_taxdump", str(date.today()), tgz, "", "ranks")


def checklist(cfg):
    """National checklist from GBIF, split by child taxa so no query passes GBIF's 10,000-record paging limit."""
    key = cfg["national_checklist_gbif_dataset"]
    out = p(cfg, "ref", "checklist", "checklist_species.tsv")
    if os.path.exists(out):
        return
    B = f"https://api.gbif.org/v1/species/search?datasetKey={key}&rank=SPECIES&status=ACCEPTED"
    rows = {}

    def count(k):
        return json.loads(http_get(B + f"&highertaxonKey={k}&limit=0", cfg))["count"]

    def pull(k, depth=0):
        c = count(k)
        if c == 0:
            return
        if c <= 9500 or depth > 6:
            for off in range(0, min(c, 10000), 1000):
                for s in json.loads(http_get(B + f"&highertaxonKey={k}&limit=1000&offset={off}", cfg))["results"]:
                    rows[s["key"]] = [s.get(x, "") for x in ["canonicalName", "genus", "family", "order", "class", "phylum", "kingdom"]]
            return
        off = 0
        while True:
            ch = json.loads(http_get(f"https://api.gbif.org/v1/species/{k}/children?limit=1000&offset={off}", cfg))
            for x in ch["results"]:
                pull(x["key"], depth + 1)
            if ch.get("endOfRecords"):
                break
            off += 1000

    for r in json.loads(http_get(f"https://api.gbif.org/v1/species/root/{key}?limit=100", cfg))["results"]:
        pull(r["key"])
    with open(out, "w") as fh:
        fh.write("species\tgenus\tfamily\torder\tclass\tphylum\tkingdom\n")
        for v in rows.values():
            fh.write("\t".join(v) + "\n")
    note(cfg["national_checklist_name"], f"GBIF dataset {key}", "accepted species", out, len(rows), "national subset")


STEPS = {"refseq": refseq, "ebp": ebp, "barcodes": barcodes, "bacteria": bacteria, "taxdump": taxdump, "checklist": checklist}

if __name__ == "__main__":
    cfg = load_config(sys.argv[1])
    for s in (sys.argv[2:] or list(STEPS)):
        print(f"== {s}", flush=True)
        STEPS[s](cfg)
    mf = p(cfg, "ref", "download_manifest.tsv")
    new = not os.path.exists(mf)
    with open(mf, "a", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(MANIFEST[0].keys()) if MANIFEST else ["dataset"], delimiter="\t")
        if new:
            w.writeheader()
        w.writerows(MANIFEST)
    print(f"manifest: {mf}")
