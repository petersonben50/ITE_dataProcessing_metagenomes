# ITE metagenome data processing

Snakemake workflows for processing the ITE shotgun metagenomes (samples
`ASBP005A`–`ASBP005E`) on the lab Slurm cluster: read QC, metagenome
assembly, ORF prediction, read mapping / ORF coverage, and HMM-based gene
identification.

All heavy lifting is done by wrapper scripts and HMM profiles kept in the
**Peterson Lab Bioinformatics Scaffold (PLBS)**, run inside Apptainer
containers. This repository holds only the project-specific orchestration
(Snakefiles, configs, Slurm profiles, and submit scripts) plus small final
tables under `dataFinal/`; raw reads, intermediate data, and large final
products live outside the repo on `/tank`.

> **Development note:** This repository is being developed collaboratively by
> Ben Peterson (@petersonben50) and GitHub Copilot (an AI assistant, used
> through VS Code). Copilot has been heavily involved in writing and revising
> the Snakefiles, configs, submit scripts, and this README. All workflow
> design decisions, parameter choices, and scientific interpretation are
> reviewed and owned by the human author; treat AI-generated code with the
> same scrutiny as any other.

## Contents

- [Repository layout](#repository-layout)
- [Workflows](#workflows)
  - [1. `MGassembly` — QC, assembly, ORFs, read mapping](#1-mgassembly--qc-assembly-orfs-read-mapping)
  - [2. `MGassembly_geneID` — HMM gene identification and marker phylogenies](#2-mgassembly_geneid--hmm-gene-identification-and-marker-phylogenies)
  - [3. `MGassembly_analysis.Rmd` — rp16 normalization and gene coverage](#3-mgassembly_analysisrmd--rp16-normalization-and-gene-coverage)
- [Running a workflow](#running-a-workflow)
- [Data locations](#data-locations)
- [Design notes and gotchas](#design-notes-and-gotchas)
- [Requirements](#requirements)
- [Status / changelog](#status--changelog)

## Repository layout

```
.
├── README.md
├── ITE_dataProcessing_metagenomes.Rproj
├── .gitignore                  # ignores data/, .snakemake/, Slurm master logs
├── dataFinal/                  # committed final tables (small, shareable)
│   └── assemblies/
│       ├── gene_ID_HMM_hits_summary.tsv          # from MGassembly_geneID
│       ├── gene_ID_hgcA_tree.nwk                 # from MGassembly_geneID
│       ├── gene_ID_dsrA_tree.nwk                 # from MGassembly_geneID
│       ├── rp16_summed_coverage.tsv              # from MGassembly_analysis.Rmd
│       ├── rp16_normalization_vector.tsv         # from MGassembly_analysis.Rmd
│       └── functional_gene_normalized_coverage.tsv  # from MGassembly_analysis.Rmd
└── code/
    ├── MGassembly_analysis.Rmd # local R analysis of the hit summary table
    ├── MGassembly/             # workflow 1: reads -> assembly -> ORFs -> coverage
    │   ├── Snakefile
    │   ├── config.yaml
    │   ├── run_workflow.sh     # sbatch entry point
    │   └── profiles/slurm/config.yaml
    └── MGassembly_geneID/      # workflow 2: ORFs -> hmmsearch -> hit summary -> marker trees
        ├── Snakefile
        ├── config.yaml
        ├── run_workflow.sh
        └── profiles/slurm/config.yaml
```

Each workflow directory is self-contained and follows the same pattern:

| File | Purpose |
|------|---------|
| `Snakefile` | Rules, output naming conventions, and up-front checks that PLBS scripts/HMMs exist. |
| `config.yaml` | Sample list, data roots, container images, PLBS script paths, and tool parameters. The only file you normally edit. |
| `profiles/slurm/config.yaml` | Snakemake workflow profile: Slurm executor, concurrency, per-rule resources, Apptainer settings. |
| `run_workflow.sh` | Slurm batch script that activates the Snakemake conda env, builds the Apptainer bind mounts from `config.yaml`, and launches the Snakemake master process. |

## Workflows

### 1. `MGassembly` — QC, assembly, ORFs, read mapping

Location: [`code/MGassembly/`](code/MGassembly/)

Takes raw paired-end reads and produces, per metagenome, a length-filtered
assembly, predicted ORFs, and per-ORF read depth.

```
raw R1/R2 ──► fastp_qc_trim (merge) ──► metaspades_assembly ──► collect_assembly ──► predict_orfs
                                                                       │                  │
raw R1/R2 ──► fastp_qc_trim_for_mapping (no merge) ─┐                  ▼                  │
                                                    ├──► map_reads_bowtie2 ◄── index_assembly_bowtie2
                                                    │             │                       │
                                                    └─────────────┴──► summarize_orf_coverage ◄──┘
```

| Rule | Tool / container | What it does | Output location |
|------|------------------|--------------|-----------------|
| `fastp_qc_trim` | fastp (`fastp.sif`) via PLBS `filterReads_for_MGassembly_by_fastp.sh` | Adapter/quality trimming **with** merging of overlapping pairs, for assembly. Produces trimmed R1/R2, unpaired R1/R2, merged, failed, and JSON/HTML reports. | `<processed>/fastp_filtering/<id>/` |
| `metaspades_assembly` | metaSPAdes (`metaSPADes.sif`) via PLBS `assembleReads_by_metaspades.py` | Assembles trimmed + unpaired + merged reads with k-mers `21,33,55,77,99,127`. Runs on the `256g` partition (22 CPUs, 240 GB, up to 20 days). | `<processed>/spades_assembly/<id>/<id>_spades_output/contigs.fasta` |
| `collect_assembly` | Python (local rule) via PLBS `filter_and_rename_contigs.py` | Drops contigs < `min_contig_length` (1000 bp) and renames the rest `<id>_0000001, …` (anvi'o-compatible). Writes a name map and a filtering report. | `<final>/assemblies/<id>.fna`, `<id>_contig_name_map.tsv`, `<id>_length_filter_report.tsv` |
| `predict_orfs` | pyrodigal (`pyrodigal.sif`) via PLBS `annotate_MGassembly_ORFs_pyrodigal.py` | ORF prediction in `meta` mode on the filtered assembly. | `<final>/ORFs/<id>.faa`, `<id>.gff` |
| `fastp_qc_trim_for_mapping` | fastp | Same trimming as above but **without** merging, so bowtie2 receives intact pairs. | `<processed>/fastp_filtering_for_mapping/<id>/` |
| `index_assembly_bowtie2` | bowtie2 (`mapping_bowtie2.sif`) via PLBS `index_MGassembly_by_bowtie.py` | `bowtie2-build` on the filtered assembly (six `.bt2` files). | `<processed>/bowtie2_indices/<id>/` |
| `map_reads_bowtie2` | bowtie2 + samtools via PLBS `mapReads_MGassembly_by_bowtie.py` | Maps each metagenome's unmerged reads to **its own** assembly; sorts and indexes the BAM. SAM and unsorted BAM are deleted afterwards. | `<processed>/bowtie2_mapping/<id>/<id>_to_<id>_bowtie2.bam` (+ `.bai`) |
| `summarize_orf_coverage` | samtools via PLBS `summarize_ORF_coverage_by_samtools.py` | GFF → BED, `samtools bedcov` (min MAPQ `orf_coverage_min_mapq`, default 0), per-ORF TSV with columns `orf_id, contig, start, end, strand, length, summed_depth, mean_depth, read_count`. | `<final>/ORF_coverage/<id>_ORF_coverage.tsv` |

`rule all` requests the fastp JSON report, final assembly, `.faa`, and ORF
coverage table for every metagenome, which pulls in everything else.

Key `config.yaml` parameters:

| Key | Current value | Notes |
|-----|---------------|-------|
| `metagenomes` | `ASBP005A`–`ASBP005E` | Raw reads must exist as `<raw_reads_dir>/<id>_R1.fastq.gz` / `_R2.fastq.gz`. |
| `raw_reads_dir` | `/tank/data/LS/petersob/metagenomes/ITE` | |
| `processed_data_root` | `…/ITE_dataProcessing_metagenomes/data/MGassembly_workshop` | Intermediate ("workshop") data. |
| `final_data_root` | `/tank/data/LS/petersob/petersob/ITE/MGassembly_final` | Curated outputs consumed by downstream workflows. |
| `spades_kmers` | `21,33,55,77,99,127` | |
| `min_contig_length` | `1000` | |
| `pyrodigal_procedure` | `meta` | |
| `orf_coverage_min_mapq` | `0` | |

### 2. `MGassembly_geneID` — HMM gene identification and marker phylogenies

Location: [`code/MGassembly_geneID/`](code/MGassembly_geneID/)

Depends on the `MGassembly` outputs (`<final>/ORFs/<id>.faa` and
`<final>/ORF_coverage/<id>_ORF_coverage.tsv`). Searches every metagenome's
ORFs against a panel of HMMs and produces a single hit table (committed to
this repo under `dataFinal/`), per-HMM FASTA files of the hits (kept on the
server), and, for selected markers, a protein phylogeny of the hits together
with a reference set (tree committed under `dataFinal/`).

```
<final>/ORFs/<id>.faa ──► hmmsearch_orfs (one job per metagenome × HMM)
                                   │
                 ┌─────────────────┴──────────────────┐
                 ▼                                    ▼
   concatenate_hit_sequences (per HMM)      summarize_hmm_hits (+ ORF coverage)
                 │                                    │
                 ▼                                    ▼
   <final>/gene_ID/hit_sequences/<hmm>.faa   dataFinal/assemblies/gene_ID_HMM_hits_summary.tsv
                 │
                 ▼  (+ reference proteins from PLBS, per configured marker)
   align_marker_proteins (MAFFT → trimAl) ──► build_marker_tree (FastTree) ──► collect_marker_tree
                                                                                      │
                                                                                      ▼
                                                              dataFinal/assemblies/gene_ID_<marker>_tree.nwk
```

| Rule | Tool / container | What it does | Output location |
|------|------------------|--------------|-----------------|
| `hmmsearch_orfs` | HMMER (`hmmer.sif`) via PLBS `annotate_MGassembly_HMMsearch.py` | `hmmsearch` of one HMM against one metagenome's ORFs, with `--cut-auto` (threshold from the model header: TC → GA → NC; falls back to `hmm_fallback_evalue` = 1e-5 if none) and `--keep-domtblout`. Also extracts hit sequences to FASTA. | `<processed>/hmmsearch/<id>/<id>__<hmm>.hmmsearch.{txt,tblout,domtblout}`, `<id>__<hmm>.hmm_hits.faa` |
| `concatenate_hit_sequences` | `cat` (local rule) | Concatenates each HMM's hit FASTAs across all metagenomes. Headers stay unique because ORF IDs carry the metagenome prefix. | `<final>/gene_ID/hit_sequences/<hmm>.faa` |
| `summarize_hmm_hits` | Python (local rule) via PLBS `annotate_MGassembly_HMMsummarize.py` | Joins every tblout/domtblout to the ORF coverage tables; one row per hit with score/E-value, HMM coverage, applied cutoff type/value, ORF depth, and a `best_hit_for_orf` flag marking the top-scoring HMM when an ORF hits several. See the PLBS script docstring for column definitions. | `dataFinal/assemblies/gene_ID_HMM_hits_summary.tsv` (in repo; path set by `hits_summary`). Log in `<processed>/logs/`. |
| `align_marker_proteins` | MAFFT 7.525 + trimAl 1.5.1 (`mafft_trimal.sif`) via PLBS `annotate_MGassembly_proteins_MAFFT.py` | One job per entry in `phylogenies`. Pools the marker HMM's hits across metagenomes with the configured reference proteins (gaps in the reference are stripped and everything is realigned), MAFFT `--amino --auto`, then trimAl (`trimal_mode`, default `automated1`). Fails with < 3 total proteins, duplicate IDs, or invalid residues. | `<processed>/phylogeny/<marker>/<marker>.{combined,aligned,filtered}.faa`, `.mafft.log`, `.trimal.log` |
| `build_marker_tree` | FastTree 2.2.0 (`fasttree.sif`) via PLBS `annotate_MGassembly_proteins_FastTree.py` | Unrooted ML tree from the filtered alignment (`fasttree_model`, default LG; Gamma20 rescaling unless `fasttree_gamma: false`). > 1 thread uses FastTreeMP. Internal values are SH-like local supports, not bootstraps. | `<processed>/phylogeny/<marker>/<marker>.tree.nwk`, `.fasttree.log` |
| `collect_marker_tree` | `cp` (local rule) | Copies the Newick tree into the repo. | `dataFinal/assemblies/gene_ID_<marker>_tree.nwk` |

HMM panel (from `<plbs>/resources/HMMs/`, configured under `hmms`):

- **Functional markers:** `dsrA_TIGR02064`, `hgcA`, `TIGR03080_1`, `TIGR03256_1`, `TIGR04550_1`
- **Ribosomal protein markers (bacterial and archaeal versions):** rpL2, rpL3,
  rpL4, rpL5, rpL6, rpL14, rpL15, rpL16, rpL18, rpL22, rpL24, rpS3, rpS8,
  rpS10, rpS17, rpS19

The HMM file stem (e.g. `rpL2_bact`) is the `{hmm}` wildcard, appears in
output filenames, and is the `hmm` column of the summary, so stems must be
unique; the Snakefile errors out on duplicates or missing files.

Marker phylogenies (configured under `phylogenies`; the key is the `{marker}`
wildcard and tree name):

| Marker | HMM | Reference proteins (`<plbs>/resources/protein_DBs/`) |
|--------|-----|------------------------------------------------------|
| `hgcA` | `hgcA` | `Hg-MATE-Db.v1.01142021_ISOCELMAG_HgcA.fas` (1020 seqs) |
| `dsrA` | `dsrA_TIGR02064` | `muller_DsrA_dataset_final.faa` (386 seqs) |

`reference_proteins` may be omitted for a hits-only tree. A configured
reference that is missing or empty fails at parse time rather than silently
running hits-only. A marker whose pooled hits + references total fewer than
three proteins fails in `align_marker_proteins` (by design — no placeholder
trees); with `--keep-going` the rest of the workflow still completes, and the
marker can be dropped from `phylogenies`.

After a run, commit the updated table and trees from the cluster checkout and
push so they can be pulled into other repositories:

```bash
git add dataFinal/assemblies/
git commit -m "Update gene ID HMM hit summary and marker trees" && git push
```

### 3. `MGassembly_analysis.Rmd` — rp16 normalization and gene coverage

Runs locally (not on the cluster) from the RStudio project
(`ITE_dataProcessing_metagenomes.Rproj`) and reads
`dataFinal/assemblies/gene_ID_HMM_hits_summary.tsv`. Requires R ≥ 4.6 with
`tidyverse`, `knitr`, and `rmarkdown`.

Steps:

1. **Filter hits.** Keep `best_hit_for_orf == TRUE` (so an ORF hitting both the
   archaeal and bacterial HMM for a ribosomal protein is counted once) and
   `hmm_coverage >= min_hmm_coverage` (default 0.5; set in the `settings`
   chunk).
2. **rp16 normalization vector.** For each of the 16 ribosomal protein genes
   (`_arch` + `_bact` HMMs pooled), sum `mean_depth` across hits in each
   metagenome, then take the mean of the 16 sums. That mean is the estimated
   number of *genome equivalents* per metagenome; median, SD, and CV are
   reported alongside.
3. **Functional gene coverage.** Sum `mean_depth` of `hgcA`, `dsrA_TIGR02064`,
   `TIGR03080_1` (pmoA/amoA), `TIGR03256_1` (mcrA), and `TIGR04550_1` (mmoD)
   per metagenome and divide by the normalization vector, giving gene copies
   per genome equivalent. A per-ORF `hgcA` table is also printed.

Outputs written to `dataFinal/assemblies/`:

| File | Contents |
|------|----------|
| `rp16_summed_coverage.tsv` | One row per metagenome × rp gene: ORF counts (total/archaeal/bacterial) and summed depth. |
| `rp16_normalization_vector.tsv` | One row per metagenome: `genome_equivalents` (mean), median, SD, CV, number of rp genes detected. |
| `functional_gene_normalized_coverage.tsv` | One row per metagenome × functional HMM: ORF count, summed depth, genome equivalents, `copies_per_genome`. |

Knit from RStudio, or from the shell:

```bash
Rscript -e 'rmarkdown::render("code/MGassembly_analysis.Rmd")'
```

## Running a workflow

All workflows are run the same way, from the cluster login node:

```bash
cd code/MGassembly            # or code/MGassembly_geneID
sbatch run_workflow.sh
```

`run_workflow.sh` **must be submitted from the workflow directory** (it uses
`$SLURM_SUBMIT_DIR` and checks for `Snakefile` + `config.yaml`). It:

1. Activates the `snakemake_env` conda environment
   (`/tank/data/LS/petersob/petersob/conda`).
2. Reads `processed_data_root` and `final_data_root` from `config.yaml`,
   creates them, and resolves their physical paths.
3. Builds the Apptainer bind string: PLBS → `/opt/plbs`, processed and final
   roots at their host paths (rw), and `$HOME`.
4. Runs `snakemake --workflow-profile profiles/slurm --keep-going
   --rerun-incomplete --apptainer-args "…"`, which submits each rule as its own
   Slurm job.

The master job itself is lightweight (1 CPU, 4 GB, `batch` partition, 10-day
limit) and writes `snakemake_master_<jobid>.out/.err` in the workflow
directory (git-ignored).

Any extra arguments are forwarded to Snakemake:

```bash
sbatch run_workflow.sh -n                          # dry run
sbatch run_workflow.sh --until fastp_qc_trim       # stop after a rule
sbatch run_workflow.sh --forcerun predict_orfs     # redo a step (see note on ancient() below)
sbatch run_workflow.sh --unlock                    # clear a stale lock after a crash
```

To run the gene ID workflow, the MGassembly workflow must have finished for
all metagenomes listed in `MGassembly_geneID/config.yaml` (the two sample
lists must match).

## Data locations

Nothing under `data/` is committed; `dataFinal/` is. On the cluster:

| What | Path |
|------|------|
| Raw reads | `/tank/data/LS/petersob/metagenomes/ITE/<id>_R{1,2}.fastq.gz` |
| MGassembly intermediates | `/tank/data/LS/petersob/petersob/ITE/ITE_dataProcessing_metagenomes/data/MGassembly_workshop/` |
| geneID intermediates | `/tank/data/LS/petersob/petersob/ITE/ITE_dataProcessing_metagenomes/data/MGassembly_geneID_workshop/{hmmsearch,phylogeny}/` |
| Final products (server only) | `/tank/data/LS/petersob/petersob/ITE/MGassembly_final/{assemblies,ORFs,ORF_coverage,gene_ID/hit_sequences}/` |
| Final tables/trees (in repo) | `dataFinal/assemblies/gene_ID_HMM_hits_summary.tsv`, `gene_ID_<marker>_tree.nwk`, and the three tables written by `MGassembly_analysis.Rmd` |
| Containers | `/tank/data/LS/petersob/containers/*.sif` |
| PLBS (scripts, HMMs, reference protein DBs) | `/tank/data/LS/petersob/Peterson_Lab_Bioinformatics_Scaffold` |

Per-rule logs are written to a `logs/` subdirectory next to each rule's
outputs, except the rules whose outputs land in `dataFinal/`
(`summarize_hmm_hits`, phylogeny rules), which log to the geneID workshop
directory so only the final tables/trees are committed.

## Design notes and gotchas

- **PLBS inputs are `ancient()`.** Wrapper scripts and HMM files are declared
  as rule inputs so they must exist, but their mtime never triggers reruns
  (otherwise a `git pull`/`chmod` in the PLBS would invalidate multi-day
  assemblies). To push a script or model change through, use
  `--forcerun <rule>`.
- **Use physical `/tank/...` paths in `config.yaml`, never
  `/home/uwm/petersob/Data/...`.** That path is a symlink, and Apptainer bind
  mounts cannot be placed through a symlink. `run_workflow.sh` resolves with
  `pwd -P` and also binds `$HOME` as a safety net.
- **Two fastp passes.** Reads are trimmed once *with* merging for metaSPAdes
  and once *without* merging for bowtie2, which needs intact pairs.
- **Self-mapping only.** Each metagenome is mapped to its own assembly; the
  PLBS naming `<metagenome>_to_<assembly>_bowtie2.*` therefore has both halves
  equal to the same ID.
- **Container paths vs. host paths.** Rules that run inside a container call
  scripts at `/opt/plbs/...`, while the Snakefile checks for existence at the
  host `plbs_location`. Local rules (`collect_assembly`,
  `concatenate_hit_sequences`, `summarize_hmm_hits`, `collect_marker_tree`)
  run outside containers on the master node and use host paths. Anything
  written into `dataFinal/` goes through a local rule, because the repository
  directory is not among the Apptainer bind mounts.
- **Slurm status via `squeue`.** The profile sets
  `slurm-status-command: squeue` because `sacct`/slurmdbd is unreachable from
  compute nodes on this cluster. This relies on `MinJobAge` (300 s) exceeding
  the plugin's polling interval.
- **Concurrency.** Both profiles cap at `jobs: 12` concurrent Slurm jobs.
- **Resource precedence.** Per-rule `set-resources` in the profile override
  the `resources:` blocks in the Snakefile. Where they differ (e.g.
  `map_reads_bowtie2` 8 CPU/32 GB in the profile vs. 16 CPU/64 GB in the
  Snakefile), the profile wins.

## Requirements

- Slurm cluster with `batch` and `256g` partitions.
- Conda environment `snakemake_env` with Snakemake ≥ 8 and the
  `snakemake-executor-plugin-slurm`.
- Apptainer (`/usr/bin/apptainer`).
- Container images: `fastp.sif`, `metaSPADes.sif`, `pyrodigal.sif`,
  `mapping_bowtie2.sif`, `hmmer.sif`, `mafft_trimal.sif`, `fasttree.sif`.
- A checkout of the Peterson Lab Bioinformatics Scaffold at `plbs_location`
  containing the wrapper scripts listed in each `config.yaml`, the HMM
  profiles under `resources/HMMs/`, and the reference protein sets under
  `resources/protein_DBs/`.

## Status / changelog

Keep this section current as the project progresses.

| Date | Change |
|------|--------|
| 2026-11-07 – 11-12 | `MGassembly` workflow adapted from `dataProcessing_GLWCHg_LE_PRE_MG`; fastp + metaSPAdes, container binding fixed for `/tank` paths. |
| 2026-12-02 | Added contig length filtering/renaming (`collect_assembly`), pyrodigal ORF prediction, `ancient()` on PLBS inputs. |
| 2026-12-02 | Added bowtie2 self-mapping and per-ORF coverage (`summarize_orf_coverage`); tuned Slurm resources. |
| 2026-12-03 | Added `MGassembly_geneID` workflow: hmmsearch against ribosomal protein + `dsrA`/`hgcA`/TIGR marker HMMs, per-HMM hit FASTAs, and joined hit/coverage summary table. Removed an unused workflow. |
| 2026-12-03 | Added this README. |
| 2026-12-03 | Moved `hmm_cutoffs.py` / hit-summary script into the PLBS (`--cut-auto` added to `annotate_MGassembly_HMMsearch.py`). Hit summary table now written into the repo at `dataFinal/assemblies/gene_ID_HMM_hits_summary.tsv`. |
| 2026-12-03 | Added `hgcA` and `dsrA` marker phylogenies (MAFFT → trimAl → FastTree against Hg-MATE / Müller DsrA references); trees committed to `dataFinal/assemblies/`, alignments kept in the workshop. |
| 2026-12-03 | Added `code/MGassembly_analysis.Rmd` (R project): rp16-based genome-equivalent normalization vector and normalized `hgcA`/TIGRFAM functional gene coverage; writes three derived tables to `dataFinal/assemblies/`. |
