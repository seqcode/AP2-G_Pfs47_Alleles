# AP2-G and Pfs47 alleles in MalariaGEN Pf8 genomes

Genotypes two loci in *Plasmodium falciparum* whole-genome sequencing data from the
[MalariaGEN Pf8](https://www.malariagen.net/) release:

- **AP2-G**: whether a sample carries the 198 bp insertion found in the Dd2 allele
  (called *Southeast Asian*) or lacks it like 3D7 (called *African*).
- **Pfs47**: which geographic haplotype a sample carries, from diagnostic SNPs
  (African, Southeast Asian, South Asian, South American, or Other).

A Snakemake pipeline downloads each sample's reads from ENA, aligns them to the two
short reference loci in `data/`, and writes per-sample results. Jupyter notebooks then
turn those results into allele calls, tables and figures.

## How it works

For each sample (country, ENA run accession):

```
download_fastq (ENA, md5-checked)
 ├─ Pfs47 branch:  align_pfs47 → mark_duplicates_pfs47 → variant_calling_pfs47 (bcftools)
 │                 → categorize_pfs47 (categorize_pfs47_alleles.py)
 └─ AP2-G branch:  align_ap2g → mark_duplicates_ap2g → genotype_ap2g (genotype_sample.py)
```

Alignments use `bwa mem` against each locus only; duplicates are removed with Picard.
FASTQs and BAMs are temporary and are deleted once used.

**AP2-G call.** `genotype_sample.py` counts read depth along the Dd2 AP2-G locus and
divides the median depth inside the insertion (0-based positions 549-646; 50 bp and
100 bp are trimmed from the insertion's ends to avoid edge effects) by the median
depth over the rest of the locus. `analyze.ipynb` then calls:

| insertion/rest ratio | AP2-G allele |
|---|---|
| > 0.5 | Southeast Asian (insertion present, Dd2-like) |
| ≤ 0.01 | African (insertion absent, 3D7-like) |
| otherwise | Uncertain |

Samples with a total median depth below 20 are dropped.

**Pfs47 call.** `categorize_pfs47_alleles.py` reads each sample's VCF and uses only
homozygous SNVs at positions 501-590 of the 1,090 bp Pfs47 locus:

| haplotype | SNVs |
|---|---|
| African | none in the window |
| Southeast Asian | 517C>T, 528C>A, 552A>T |
| South Asian | 517C>T, 552A>T |
| South American | 517C>T, 535C>T, 550T>C, 552A>T |
| Other | SNVs in the window that match none of the above |

Heterozygous calls never change the category. They are reported and flag the sample
as possibly polyclonal (`polyclonal_flag`).

## Repository contents

| path | what it is |
|---|---|
| `Snakefile` | the pipeline |
| `config/config.yaml` | default settings (sample list, paths, cluster settings) |
| `envs/` | conda environments: one per pipeline step, plus `snakemake.yaml` and `notebooks.yaml` |
| `run_snakemake.sh` | runs the pipeline on a Slurm cluster |
| `genotype_sample.py` | AP2-G insertion/rest depth ratio for one sample |
| `categorize_pfs47_alleles.py` | Pfs47 haplotype from a sample's VCF |
| `data/Dd2_ritwik.fasta` | AP2-G locus from Dd2 (chr12:889,596-890,754, 1,159 bp), with bwa/samtools index files |
| `data/Pfs47_locus.fasta` | Pfs47 locus from 3D7 (PF3D7_1346800, PF3D7_13_v3:1,878,915-1,880,004, 1,090 bp), with index files |
| `sampled_malaria_genomes.csv` | the 23,760 samples analysed (country, ENA run accession) |
| `Pf8_samples.txt` | MalariaGEN Pf8 sample metadata (used by the notebooks) |
| `test/` | 2-sample test set and a script that checks the results |
| `*.ipynb` | notebooks for sample selection, allele calls and figures (see [Notebooks](#notebooks)) |

## Setup

You need [conda](https://docs.conda.io/) (Miniforge or Miniconda). Create the
environment that runs Snakemake:

```bash
conda env create -f envs/snakemake.yaml
conda activate ap2g-snakemake
```

The pipeline steps' own tools (bwa, samtools, Picard, bcftools, pysam, …) are installed
automatically by Snakemake from `envs/` the first time it runs with `--use-conda`.

For the notebooks:

```bash
conda env create -f envs/notebooks.yaml
conda activate ap2g-notebooks
jupyter lab
```

The map figures need the Natural Earth background raster (175 MB, not in the repo).
Download it into the project directory:

```bash
wget https://naturalearth.s3.amazonaws.com/4.1.1/50m_raster/HYP_50M_SR_W.zip
unzip HYP_50M_SR_W.zip     # gives HYP_50M_SR_W.tif and side files
```

Cartopy also downloads Natural Earth border shapefiles the first time a map is drawn,
so that step needs internet access.

## Quick test (2 samples)

`test/test_samples.csv` holds one African and one Southeast Asian sample. Running it
downloads about 2.2 GB from ENA. Run it on a compute node, not a cluster login node.

```bash
conda activate ap2g-snakemake

# 1. dry run: list the jobs without running anything
snakemake --use-conda --cores 2 --configfile test/config.yaml -n

# 2. run it (results go to test_outs/)
snakemake --use-conda --cores 2 --configfile test/config.yaml

# 3. compare with the expected calls
python test/check_results.py
```

Expected output of step 3 (exact depths can differ by a read or two between tool builds):

```
sample        ratio  depth  AP2-G allele     Pfs47 haplotype  result
ERR4593928     0.00     88  African          African          PASS
ERR042656      1.24     69  Southeast Asian  Southeast Asian  PASS
```

To look at the test results in the notebooks, set `out_root = "test_outs"` in the first
cell of `analyze.ipynb` and `plot_Pfs47_results.ipynb` (see [Notebooks](#notebooks)).

On a Slurm cluster you can run the same test through the cluster script, after
creating `config/local.yaml` as described in the next section:

```bash
sbatch --account=<account> run_snakemake.sh config/local.yaml test/config.yaml
```

## Running the full analysis

The default sample list, `sampled_malaria_genomes.csv`, has 23,760 samples. Each sample
needs a 1-2 GB download, so use a cluster.

1. Put your own settings in `config/local.yaml` (ignored by git). Only list the keys you
   want to change from `config/config.yaml`, for example:

   ```yaml
   download_dir: /scratch/<you>/MalariaGEN_data   # big temporary files
   slurm_account: <account>
   slurm_partition: <partition>
   conda_prefix: /path/to/shared/snakemake_conda_envs   # optional
   ```

2. Submit the master job from the project directory:

   ```bash
   sbatch --account=<account> --partition=<partition> run_snakemake.sh config/local.yaml
   ```

   It builds the conda envs, then submits one Slurm job per sample step, at most
   `jobs` at a time and at most `download_slots` downloads at once. The master job
   writes its log to `slurm_master_sn_pipeline_<jobid>.out`; per-job logs go to
   `logs/slurm/`. Re-submitting the same command resumes where it stopped.
   Extra Snakemake options go after `--`, for example `-- --notemp` to keep the
   downloaded FASTQs and BAMs instead of deleting them once used.

To use your own samples, make a two-column CSV (`country,run_accession`, no header) and
set `samples_csv` in your settings file. Without Slurm, run `snakemake --use-conda
--cores <n> --configfile config/local.yaml` on one machine.

## Outputs

All under `out_dir` (default `outs/`):

| file | contents |
|---|---|
| `summary_stats_ap2-g/<run>_<country>_summary.csv` | AP2-G depth summary per sample: `insertion_median`, `rest_median`, `insertion_to_rest_ratio`, `total_median_depth` |
| `Pfs47_vcfs/<run>_<country>_to_Pfs47_locus.vcf` | variant calls on the Pfs47 locus |
| `pfs47_variants/pfs47_allele_calls.tsv` | Pfs47 haplotype per sample (one row per sample, all samples together) |

Picard alignment and duplicate metrics are kept in `<download_dir>/aligned/`.

## Notebooks

Run them from the project directory in this order. They read `Pf8_samples.txt` and the
pipeline's results folder. `analyze.ipynb` and `plot_Pfs47_results.ipynb` set that folder
once, in their first cell: `out_root = "outs"` (use `"test_outs"` for the quick test).
Paths below are written as `<out_root>/…`.

1. **`malaria_gen_sequencing.ipynb`**: explores the Pf8 metadata (QC-passed samples with
   an ENA accession; rows listing several accessions are split) and writes sample lists
   for the pipeline. Also draws sampling-location maps. The final list,
   `sampled_malaria_genomes.csv`, is the set of samples that passed the depth filter in
   step 3. It is already in the repo, so you only need this notebook to pick new samples.
   The cell that writes the list reads `outs/depth_filtered_bams_summary_stats.tsv` from
   step 3. An older cell that wrote a small random test list is commented out.
2. **Snakemake pipeline**: see above.
3. **`analyze.ipynb`**: reads `<out_root>/summary_stats_ap2-g/`, adds Pf8 metadata, calls
   the AP2-G allele, drops samples with depth < 20 and writes
   `<out_root>/depth_filtered_bams_summary_stats.tsv`. Figures in `<out_root>/`: depth and
   ratio histograms, AP2-G allele counts and proportions by country (`allele_by_country`,
   `allele_proportion_by_country`), the sample map (`world_map`) and samples per
   country (`world_map_country_counts`).
4. **`plot_Pfs47_results.ipynb`**: joins the Pfs47 calls
   (`<out_root>/pfs47_variants/pfs47_allele_calls.tsv`) with the AP2-G table from step 3,
   drops possibly polyclonal samples, and writes to `<out_root>/pfs47_variants/`: the
   merged table `pfs47_ap2g_full_merged.csv`, a Pfs47-by-AP2-G heatmap, AP2-G + Pfs47
   bars by country, and donut maps (global plus five regions) with AP2-G in the inner
   ring and Pfs47 in the outer ring.

## Data sources

- Sample metadata: MalariaGEN Pf8,
  <https://pf8-release.cog.sanger.ac.uk/metadata/Pf8_samples.txt>. Please cite the Pf8
  release and follow MalariaGEN's terms of use.
- Sequencing reads: European Nucleotide Archive (ENA), fetched by run accession.
- Map background: [Natural Earth](https://www.naturalearthdata.com/) (public domain).

## License

The code is released under the MIT License (see [LICENSE](LICENSE)). `Pf8_samples.txt`
is MalariaGEN data and stays under MalariaGEN's terms of use.
