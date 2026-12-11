# metabarcoding-primer-insilico

In silico evaluation of metabarcoding primer pairs: which taxa a pair is predicted to amplify, how finely its amplicon separates species, and which non-targets it also binds.

Developed for the [SciLifeLab Planetary Biology](https://www.scilifelab.se/) eDNA/metabarcoding pilot (December 2026), where it compared four COI primer pairs on about 20,000 animal mitogenomes (including Earth BioGenome Project, DToL and ERGA genomes) and 234,000 MIDORI2 barcodes. The step-by-step method is in [docs/SOP.md](docs/SOP.md).

**These are predictions, not PCR results.** Use them to shortlist primer pairs for gel and mock-community tests.

## What it produces

For each primer pair:

| Output | Content |
| --- | --- |
| `coverage_by_taxon.csv` | share of species predicted clean / weak / fail, phylum to family (complete genomes), plus forward-site results from barcodes |
| `overall_coverage.csv` | the same for all target species and for a national checklist subset (default: Dyntaxa, Sweden) |
| `coverage_by_habitat.csv` | split by WoRMS habitat (marine/brackish, freshwater, terrestrial, mixed) |
| `focus_groups.csv` | named groups and genera you choose |
| `resolution_overall.csv`, `resolution_by_taxon.csv` | species, genus and family resolution of the amplicon (exact sequence and 97% OTU) |
| `offtarget_bacteria.csv`, `offtarget_nontarget_organelles.csv` | predicted products in bacteria and in non-target eukaryotes |
| `figures/coverage_by_phylum.png`, `figures/offtarget.png` | heatmaps |

## Requirements

- Python 3.9+ with numpy, pandas, matplotlib
- [vsearch](https://github.com/torognes/vsearch) 2.x (`conda install -c bioconda vsearch`)
- gcc (for `scripts/scan.c`) and curl
- About 6 GB of disk and 8 GB RAM; two cores are enough
- Internet access for step 1 to: `ftp.ncbi.nlm.nih.gov`, `eutils.ncbi.nlm.nih.gov`, `api.ncbi.nlm.nih.gov`, `zenodo.org`, `goat.genomehubs.org`, `www.marinespecies.org`, `api.gbif.org`. Everything after the downloads runs offline.

## Quick start

```bash
# 1. describe your primers and pairs (5'-3', IUPAC; write inosine as N)
cp config/coi_example.json config/my_run.json      # edit: target gene, lineage, barcode DB, overlays
edit config/primers_coi.tsv config/pairs_coi.tsv   # or point the config at your own tables

# 2. downloads (resumable; ~15 min for COI)
python scripts/01_download.py config/my_run.json

# 3. analysis
python scripts/03_extract_regions.py config/my_run.json
python scripts/04_pcr_genomes.py     config/my_run.json
python scripts/05_scan_barcodes.py   config/my_run.json
python scripts/02_worms.py           config/my_run.json 4     # slow (2-3 h for 50,000 genera); resumable, run in background
python scripts/06_offtarget.py       config/my_run.json
python scripts/07_resolution.py      config/my_run.json 2
python scripts/08_summarise.py       config/my_run.json
python scripts/09_figures.py         config/my_run.json
```

Results go to `work/results/`. `run_all.sh` runs the analysis steps in order.

## The rules in one paragraph

A template base matches a primer base when their IUPAC sets overlap. A primer site is **clean** with at most 3 mismatches and none in the 4 bases at its 3' end, **weak** with at most 4 mismatches and at most 2 in the 3' zone, and **fail** otherwise. A pair's status is the worse of its two sites, and the insert must be within 30 bp of the expected length. Reverse sites are scored only on complete genomes, because barcode records usually stop at the reverse primer. Forward sites in barcodes count only when found at the expected distance from a second forward primer. All thresholds are in the config.

## Adapting to another marker

Change `target_gene_regex`, `target_lineage`, `organelle` and `barcode_db` in the config. See the marker table in [docs/SOP.md](docs/SOP.md) (12S/16S mt, 16S rRNA, 18S, ITS, rbcL/trnL). Only the COI configuration has been run end to end so far.

## Files

```
config/       example config, primer and pair tables (COI pilot)
scripts/      01-09 pipeline steps; pcrtools.py (in silico PCR), gbtools.py (GenBank parser), scan.c (genome scanner)
docs/SOP.md   standard operating procedure, pitfalls, agent brief
examples/     COI pilot summary results
```

## Citation and contact

Olga Vinnere Pettersson, SciLifeLab Planetary Biology. Please cite the data sources you use: NCBI RefSeq, MIDORI2 (Leray et al. 2022), GoaT (Challis et al. 2023), WoRMS, GBIF, and vsearch (Rognes et al. 2016).
