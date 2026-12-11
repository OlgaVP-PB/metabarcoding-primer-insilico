# SOP - In silico evaluation of metabarcoding primer pairs

Dec 11, 2026 · Olga Vinnere Pettersson · Planetary Biology / SciLifeLab. Written from the COI pilot analysis for use by colleagues and their Claude agents.

## Purpose and scope

This SOP describes how to predict, from public sequence data, which taxa a metabarcoding primer pair will amplify, how finely the resulting barcode separates species, and which non-targets it will also pick up. It was written from the Planetary Biology COI pilot (December 2026), which compared four COI pairs on about 20,000 animal mitogenomes and 234,000 barcodes in about 3 hours of cloud compute. It is meant to be handed to a Claude agent (or a bioinformatician) together with a list of primer pairs.

**What the analysis delivers, per primer pair:**

1. **Coverage** - the share of species predicted to amplify cleanly, weakly or not at all, from phylum down to family.
2. **Taxonomic resolution** - the share of species, genera and families that the amplicon separates (exact sequence and 97% OTU).
3. **Off-target binding** - predicted products in bacteria and in non-target eukaryotes.
4. **Context overlays** - coverage split by habitat (marine, brackish, freshwater, terrestrial) and for species recorded in Sweden.
5. **Literature cross-check** - each published claim about the primers tested against the prediction.

**What it does not do:** it does not replace a wet-lab test. Proofreading polymerases can rescue some mismatches, reference databases are biased, and binding potential is not read abundance. Treat the result as a ranked shortlist for gel and mock-community testing.

## Prerequisites

The agent needs internet access to about ten public hosts for the first hour, then runs offline. Set this up before briefing the agent; a blocked host is the most common reason a run stalls.

**Network allowlist** (claude.ai: Settings > Capabilities > Allowed websites; on Team or Enterprise plans an admin does it):

| Host | Used for |
| --- | --- |
| ftp.ncbi.nlm.nih.gov | RefSeq organelle release, NCBI taxonomy dump |
| eutils.ncbi.nlm.nih.gov | EBP/DToL/ERGA organelle records by query |
| api.ncbi.nlm.nih.gov | NCBI Datasets: bacterial reference genomes |
| zenodo.org | MIDORI2 release files (COI and other mito genes) |
| goat.genomehubs.org | GoaT: which assemblies belong to EBP, DToL, ERGA |
| www.marinespecies.org | WoRMS habitat flags per genus |
| api.gbif.org | Dyntaxa (Swedish checklist) and other checklists |
| www.reference-midori.info | MIDORI2 release notes (optional) |

BOLD (v4.boldsystems.org, portal.boldsystems.org) refuses automated requests even when allowlisted; skip it. Most public BOLD barcodes are in GenBank and therefore in MIDORI2.

**Compute.** Two CPU cores and 8 GB RAM were enough. About 6 GB of disk for downloads and intermediates. A cloud workspace is best: the person's own laptop sandbox may have no network.

**Software.** Python 3 with numpy and pandas; biopython (optional); vsearch 2.x (conda); gcc for the small C scanner; matplotlib for figures. Our scripts: `pcrtools.py` (in silico PCR), `gbtools.py` (GenBank parsing), `scan.c` (whole-genome site scanner), all in this repository's `scripts/` folder, with the pipeline steps 01-09 that implement this SOP (see README).

**Inputs to collect before starting:**

- [ ] Each primer 5' to 3', IUPAC degenerate bases allowed. Replace inosine (I) with N, and say so in the report.
- [ ] The pairs to compare and the expected insert length of each (without primers).
- [ ] The target group (for example Metazoa, Fungi, Eukaryota) and the marker region.
- [ ] The reference database that suits the marker (see Adapting to other markers).
- [ ] Literature claims about the primers (papers, reviews) for the cross-check.
- [ ] Where results go: a project folder with `01_reference_data`, `02_primers`, `03_analysis`, `04_results`, `05_reports`, `06_literature`.

## Procedure

The procedure has twelve steps (0-11); only steps 0 and 1 need internet, the rest run offline from saved files. Save every download and intermediate to disk, so a pause or a lost session costs nothing.

### Step 0. Set up and test access

1. Create the project folder and write a README with a status log. Put the primer and pair tables in `02_primers` (columns: id, direction, sequence, origin, note; pair, forward, reverse, expected insert).
2. Test every host in the allowlist with one small request. Record which work. A plain 403 from a host on a plugin's list means that host only accepts that plugin's own requests; add it to your own allowlist.

### Step 1. Download the reference sets

Use two kinds of reference: **complete organelle genomes** test both primer sites, and **barcode databases** test the forward site and resolution across far more species. Barcode records almost never include the reverse primer site, because it was trimmed off after sequencing.

1. **Complete genomes:** the RefSeq organelle release (`ftp.ncbi.nlm.nih.gov/refseq/release/mitochondrion/`, GenBank flat file, about 400 MB for mitochondria).
2. **Voucher-backed genomes (EBP, DToL, ERGA):** list the assemblies with GoaT (`/api/v2/search`, `result=assembly`, query `tax_tree(Eukaryota) AND bioproject=PRJNA533106`, also PRJEB40665 for DToL and PRJEB43510 for ERGA; ask for TSV with the header `Accept: text/tab-separated-values`). Then fetch the organelle records from nuccore with E-utilities: `genome assembly[Title] AND mitochondrion[Title]` (8,567 records in Dec 2026) and `... AND (chloroplast[Title] OR plastid[Title])`. Use `esearch` with `usehistory=y`, then `efetch` in batches of 500 as `gbwithparts`.
3. **Barcode database:** for mitochondrial genes, MIDORI2 from Zenodo. List the record's files through `zenodo.org/api/records/<id>` and download with the exact `links.self` URL it returns. Use the SINTAX zip and the `LONGEST` file (one sequence per species); check the md5.
4. **Off-target sets:** about 25 complete reference genomes per bacterial group relevant to the samples (NCBI Datasets, `reference_only=true`, `assembly_level=complete_genome`, download with `include_annotation_type=GENOME_FASTA`). Non-target eukaryotes come from the non-target part of the organelle release.
5. **Taxonomy:** NCBI `new_taxdump.tar.gz` (`rankedlineage.dmp`, `names.dmp`).
6. **Overlays:** WoRMS flags per genus (`AphiaRecordsByMatchNames`, 50 names per call, 4-6 parallel requests; about 4-8 genera per second, so 50,000 genera take 2-3 hours, start early and make it resumable). A national checklist from GBIF (`species/search?datasetKey=...`), split by taxon so no query passes 10,000 records.
7. Write a manifest: source, release or query, date, size, record count, checksum.

### Step 2. Extract the target region

Parse the GenBank files and cut the target gene with 150 bp flanks from its annotation (CDS or gene named COX1, COI, CO1). Keep the organism and lineage in the FASTA header. Records without the annotation (most EBP organelles) are kept whole and scanned on both strands.

### Step 3. Harmonise taxonomy

Map each organism name to a taxid through `names.dmp` (scientific names), then to ranks through `rankedlineage.dmp` (10 pipe-separated fields: taxid, name, species, genus, family, order, class, phylum, kingdom, domain). Keep one record per species, preferring voucher-backed EBP records over RefSeq.

### Step 4. In silico PCR on complete genomes

1. Encode bases as 4-bit masks (A=1, C=2, G=4, T=8; IUPAC codes as their union). A template base matches a primer base when the masks overlap.
2. Scan the forward primer as written and the reverse primer as its reverse complement. Count mismatches over the whole primer and in the 4 bases at the 3' end (rightmost for the forward primer, leftmost for the reverse complement).
3. Classify each site: **clean** = at most 3 mismatches and none in the 3' zone; **weak** = at most 4 mismatches and at most 2 in the 3' zone; **fail** otherwise.
4. For each pair, take the best 5 sites of each primer and keep the combination whose insert lies within the expected length (plus or minus about 30 bp) and has the lowest score (total mismatches + 3 x 3' mismatches). The pair's status is the worse of its two sites; no valid combination = no site. Store the amplicon.
5. **Check:** run it on 3-5 well-known species first and confirm the exact expected insert length (313 bp and 418 bp in the COI pilot).

### Step 5. Forward-site scan in the barcode database

Read the FASTA as multi-line records. Score each forward primer's best site with the same rules. Accept a site only when it sits at the expected distance from the other forward primer (measure the modal offset on clean pairs first; 99 bases in the COI pilot); otherwise mark it *not located*. Do not score reverse sites in barcodes. Cut the amplicon of the expected length downstream of the forward site for the resolution step.

### Step 6. Coverage tables

Per taxon at each rank: number of species tested and the share clean, weak and fail for each pair (complete genomes), plus the forward-site shares (barcodes, *not located* excluded). Also tables for aquatic focus groups and for named genera the literature flags.

### Step 7. Taxonomic resolution

1. One amplicon per species per region; drop amplicons with more than 3 ambiguous bases.
2. Exact-sequence resolution: a species is resolved when no other species shares its amplicon.
3. OTU resolution: `vsearch --cluster_fast <file> --id 0.97 --threads 2 --uc <out> --qmask none` (about 4 minutes per 170,000 sequences). A species is resolved when its OTU holds no other species; a genus or family when the OTU holds only that one.

### Step 8. Off-target binding

1. Scan whole genomes on both strands with the C scanner for every site with up to 5 mismatches (296 bacterial genomes, 1.4 Gb, take about 8 minutes).
2. Pair forward and reverse sites on the same strand with an insert of 150-700 bp. Pair them with a sorted search per genome, never a table join (see Pitfalls).
3. Report, per group and pair, the share of genomes with any product and with a clean product.

### Step 9. Overlays

Attach WoRMS habitat per genus, after dropping matches whose WoRMS phylum differs from the NCBI phylum (homonyms: an insect genus can match a red alga). Collapse flags into marine/brackish, freshwater, both, aquatic and terrestrial, terrestrial only. Mark species present in the national checklist and repeat the coverage summary for that subset. Report what share of the checklist has any reference sequence at all.

### Step 10. Literature cross-check and validation

1. One row per published claim: source, claim, in silico result with n, verdict (agrees, partly, disagrees, no data).
2. Spot-check 8-20 random calls by printing the primer above the template site with mismatches marked.
3. Check every sentence of the write-up against a printed number; a title or headline must be true for every row it covers.

### Step 11. Outputs

Figures (heatmaps by phylum and by focus group, off-target heatmap), CSV tables, a write-up with methods and caveats, an exported notebook and the scripts, all copied into the project folder, plus a status line in the README.

## Adapting to other markers

The procedure is the same for any marker; only the two reference sets, the annotation to cut and the off-target sets change. The table gives a starting point. Check each source's current release and licence before use, since these change; we have run only the COI row ourselves.

| Marker | Complete genomes (both sites) | Barcode database (forward site, resolution) | Annotation to cut | Off-target sets |
| --- | --- | --- | --- | --- |
| COI (animals) | RefSeq mitochondrion + EBP mitogenomes | MIDORI2 CO1 | CDS/gene COX1 | Bacteria, non-animal mitogenomes |
| 12S, 16S mt (fish, vertebrates) | RefSeq mitochondrion + EBP mitogenomes | MIDORI2 lrRNA/srRNA, or MitoFish | rRNA genes (12S, 16S) | Non-target vertebrates (for example human), bacteria |
| 16S rRNA (bacteria, archaea) | RefSeq complete prokaryote genomes | SILVA or GTDB SSU | 16S rRNA genes | Chloroplast and mitochondrial 16S |
| 18S rRNA (eukaryotes) | EBP and RefSeq nuclear assemblies (rDNA arrays are often unassembled) | PR2 or SILVA | 18S rRNA genes | Bacterial 16S, host 18S |
| ITS (fungi) | Fungal reference assemblies | UNITE | ITS1/ITS2 region | Plant ITS |
| rbcL, trnL (plants) | RefSeq plastid + EBP plastids | Curated plastid barcode sets | rbcL CDS, trnL intron | Algal and cyanobacterial plastid-like sequences |

Three settings change with the marker:

- **Expected insert and tolerance.** Use the published amplicon length; rRNA markers vary in length, so widen the window (for example plus or minus 100 bp for 18S V4).
- **Site anchoring in barcodes (step 5).** Measure the offset between two forward primers or between the forward primer and a conserved motif. Where no second anchor exists, accept only sites with at most 4 mismatches.
- **Resolution threshold.** 97% suits COI; rRNA markers usually need exact sequences (ASVs) or 99%.

## Pitfalls and lessons learned

Every item below cost time in the COI pilot; an agent briefed with this list avoids them.

| Pitfall | What happens | Fix |
| --- | --- | --- |
| Wrapped FASTA | MIDORI2 wraps sequences at 60 bases; reading line by line turns one record into many 60-base fragments and gives nonsense counts | Join all lines up to the next header; check that the record count equals the header count |
| Reverse sites in barcodes | Most GenBank barcodes stop at the reverse primer site, so a naive scan reports 50-70% "fails" that are really truncations | Score reverse sites only on complete genomes |
| Misplaced forward sites | In short or divergent barcodes the best match can be elsewhere in the gene | Accept a site only at the expected distance from a second anchor; mark the rest *not located* |
| Join explosion | Joining all forward and reverse sites per genome needed 146 GiB for repeat-rich plant mitogenomes | Sorted positions plus a windowed search per genome and strand |
| GoaT query encoding | Spaces encoded as `+` give HTTP 400 | Encode with `%20` (`quote_via=quote` in Python) |
| GBIF paging | Species search stops at 10,000 records per query | Split recursively by child taxa until each query is under 9,500 |
| Zenodo downloads | The `?download=1` URL returned an HTML page | Use the exact `links.self` URL from the record API; verify the md5 |
| EBP organelles | Free-text search for the project names finds almost nothing | Query nuccore for `genome assembly[Title] AND mitochondrion[Title]`; use GoaT for project membership |
| NCBI rate limit | E-utilities returns HTTP 429 above 3 requests per second | Pause 0.4 s between calls and retry with back-off |
| WoRMS homonyms | The same genus name can belong to an animal and an alga | Keep a match only when the WoRMS phylum equals the NCBI phylum |
| WoRMS speed | About 4-8 genera per second | Start it first, run it in parallel with the rest, write results line by line so it resumes |
| BOLD | Refuses automated access | Skip it; GenBank carries most public BOLD records |
| Inosine | Proofreading polymerases (KAPA HiFi) stall on inosine, and scanners treat I as unknown | Replace I with N for scanning and ordering; note it in the report |
| Unannotated organelles | Most EBP mitogenomes have no gene features | Scan the whole molecule on both strands |
| Session limits | A cloud workspace can sleep when the conversation pauses, killing running jobs | Write every step's output to files, make long jobs resumable, keep a status log in the README |

Two further rules matter for honest reporting. Small groups (fewer than 10 species) are indicative only, and the report must say so. A headline number is quoted only when a printed result shows it.

## Outputs, timing and agent brief

A full run for four primer pairs took about 3 hours of wall time, most of it waiting for downloads and the WoRMS lookup; the compute itself is under 30 minutes.

| Step | Time in the COI pilot | Size |
| --- | --- | --- |
| Downloads (RefSeq, MIDORI2, EBP, bacteria, taxonomy) | 15 min | about 4 GB |
| WoRMS habitat flags | 2-3 h, in the background | 55,000 genera |
| In silico PCR, complete genomes | 2 min | 24,461 records |
| Forward-site scan, barcodes | 2 min | 244,317 species |
| Bacterial off-target scan (C) | 8 min | 296 genomes |
| vsearch clustering, two regions | 8 min | 340,000 amplicons |
| Tables, figures, report | 30 min | - |

**Deliverables checklist:**

- [ ] `download_manifest.tsv` with sources, releases, dates, counts and checksums
- [ ] `coverage_by_taxon.csv`, `focus_groups.csv`, `overall_coverage.csv`, `coverage_by_habitat.csv`
- [ ] `resolution_by_taxon.csv`, `offtarget_bacteria.csv`, `offtarget_nonanimal_*.csv`
- [ ] `literature_crosscheck.csv`
- [ ] Figures: coverage by phylum, focus groups, off-target, each with a caption and n
- [ ] Write-up: headline, recommendation, figures, literature table, methods, caveats
- [ ] Notebook and scripts in `03_analysis`; README status log updated

**Brief to give an agent** (copy, then fill in the brackets):

```
Run an in silico evaluation of metabarcoding primer pairs following the attached SOP
("SOP - In silico evaluation of metabarcoding primer pairs", Planetary Biology).
Primers (5'-3', IUPAC, inosine as N): [table]
Pairs and expected insert lengths: [table]
Marker and target group: [for example 18S V4, Eukaryota]
Reference sets: [from the SOP's marker table, or your own]
Focus groups and literature claims to cross-check: [list]
Overlays: WoRMS habitat; national checklist [Dyntaxa or other]
Project folder: [path]; write all outputs there and keep the README status log.
Use the pipeline in https://github.com/OlgaVP-PB/metabarcoding-primer-insilico (scripts 01-09, config/coi_example.json as template).
Start by testing network access to every host in the SOP's allowlist and report any that fail.
Plan first, then run; save every step to files so the run can resume.
```

**Contact:** Olga Vinnere Pettersson, Planetary Biology, SciLifeLab. The COI pilot's report, tables and scripts are in the project's `COI_insilico_primer_map` folder and the Drive COI folder.
