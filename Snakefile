'''
Snakemake workflow for the AP2-G / Pfs47 allele pipeline. See README.md.

For every sample (country, ENA run accession) it:
  1. downloads the paired FASTQs from ENA (md5-checked),
  2. Pfs47 branch: aligns to the Pfs47 locus, removes duplicates, calls variants
     (bcftools) and assigns a geographic Pfs47 haplotype (categorize_pfs47_alleles.py),
  3. AP2-G branch: aligns to the Dd2 AP2-G locus, removes duplicates, and measures
     read depth inside vs. outside the Dd2 insertion (genotype_sample.py).

Settings live in config/config.yaml (loaded automatically). Extra YAML files given
with --configfile override it. Every rule brings its own conda env from envs/.

# dry run on the 2-sample test set
snakemake --use-conda --cores 2 --configfile test/config.yaml -n

# real run on the test set
snakemake --use-conda --cores 2 --configfile test/config.yaml

# on a Slurm cluster use run_snakemake.sh (see README.md)
'''

import csv
from pathlib import Path

shell.executable("/bin/bash")


# Resolved against the Snakefile's own directory, so the workflow can be launched
# from any working directory. --configfile on the command line still overrides it.
configfile: str(Path(workflow.basedir) / "config" / "config.yaml")


BASE_DIR = Path(workflow.basedir)


def config_path(key, default):
    """Config value as a Path, resolved against BASE_DIR when relative."""
    value = Path(config.get(key) or default)
    return value if value.is_absolute() else BASE_DIR / value


# Inputs
SAMPLES_FILE = config_path("samples_csv", "sampled_malaria_genomes.csv")
PFS47_FASTA = config_path("pfs47_fasta", "data/Pfs47_locus.fasta")
AP2G_FASTA = config_path("ap2g_fasta", "data/Dd2_ritwik.fasta")

# Small result files (VCFs, per-sample summaries, Pfs47 calls)
OUT_DIR = config_path("out_dir", "outs")
VCF_DIR = OUT_DIR / "Pfs47_vcfs"
SUMMARY_DIR = OUT_DIR / "summary_stats_ap2-g"
PFS47_DIR = OUT_DIR / "pfs47_variants"

# Big intermediate files (FASTQs, BAMs). Most are temp() and deleted once used.
DOWNLOAD_DIR = config_path("download_dir", "work")
ALIGNMENT_DIR = DOWNLOAD_DIR / "aligned"
TEMP_DIR = DOWNLOAD_DIR / "tmp"


def java_heap_mb(resources, headroom_mb: int = 2000) -> int:
    """JVM heap that fits inside the job's memory allocation, leaving headroom
    for the JVM's own non-heap memory."""
    return max(1000, int(resources.mem_mb) - headroom_mb)


def country_token(country: str) -> str:
    return country.replace(" ", "_")


def load_samples(path: Path):
    """
    Expect two columns: country, run_accession (no header, or header starting with 'country').
    """
    samples = []
    if not path.exists():
        raise FileNotFoundError(f"Samples CSV not found: {path}")
    with path.open() as handle:
        reader = csv.reader(handle)
        for row in reader:
            if not row:
                continue
            if row[0].strip().startswith("#"):
                continue
            if len(row) < 2:
                raise ValueError(f"Expected 2 columns (country, run_accession) in {path}, saw: {row}")
            country, run_accession = [field.strip() for field in row[:2]]
            if country.lower() == "country" and run_accession.lower() in {"id", "run", "accession"}:
                continue  # header row
            samples.append(
                {
                    "country": country,
                    "run": run_accession,
                    "country_ID": country_token(country),
                }
            )
    if not samples:
        raise ValueError(f"No samples loaded from {path}")
    return samples


SAMPLES = load_samples(SAMPLES_FILE)

RUNS = [s["run"] for s in SAMPLES]
SLUGS = [s["country_ID"] for s in SAMPLES]
SAMPLE_LOOKUP = {(s["run"], s["country_ID"]): s for s in SAMPLES}

# Common path templates (use country_ID in filenames for safety)
FASTQ_R1 = DOWNLOAD_DIR / "reads_fastq" / "{run_accession}" / "{run_accession}_{country_ID}_1.fastq.gz"
FASTQ_R2 = DOWNLOAD_DIR / "reads_fastq" / "{run_accession}" / "{run_accession}_{country_ID}_2.fastq.gz"
FASTQC_R1 = DOWNLOAD_DIR / "reads_fastq" / "{run_accession}" / "{run_accession}_{country_ID}_1_fastqc.html"
FASTQC_R2 = DOWNLOAD_DIR / "reads_fastq" / "{run_accession}" / "{run_accession}_{country_ID}_2_fastqc.html"

# Pfs47 branch
BAM_PFS47 = ALIGNMENT_DIR / "{run_accession}_{country_ID}_to_Pfs47.bam"
MARKED_PFS47 = ALIGNMENT_DIR / "{run_accession}_{country_ID}_to_Pfs47_marked.bam"
VCF_FILE = VCF_DIR / "{run_accession}_{country_ID}_to_Pfs47_locus.vcf"
PFS47_CALLS_TSV = PFS47_DIR / "pfs47_allele_calls.tsv"
PFS47_MARKER = PFS47_DIR / "markers" / "{run_accession}_{country_ID}.categorized.done"
PFS47_LOCK = PFS47_DIR / ".calls.lock"

# AP2-G branch. No VCF here: the AP2-G allele is a length polymorphism (an
# insertion in Dd2), so it is called from read depth, not from SNVs.
BAM_AP2G = ALIGNMENT_DIR / "{run_accession}_{country_ID}_to_AP2G.bam"
MARKED_AP2G = ALIGNMENT_DIR / "{run_accession}_{country_ID}_to_AP2G_marked.bam"
SUMMARY_FILE = SUMMARY_DIR / "{run_accession}_{country_ID}_summary.csv"


def sample_from_wc(wildcards):
    key = (wildcards.run_accession, wildcards.country_ID)
    if key not in SAMPLE_LOOKUP:
        raise ValueError(f"Sample not found for run={wildcards.run_accession}, country_ID={wildcards.country_ID}")
    return SAMPLE_LOOKUP[key]


rule all:
    input:
        # Pfs47 branch: variant calls + geographic-haplotype categorization
        expand(str(VCF_FILE), zip, run_accession=RUNS, country_ID=SLUGS),
        expand(str(PFS47_MARKER), zip, run_accession=RUNS, country_ID=SLUGS),
        # AP2-G branch: insertion / rest depth summary
        expand(str(SUMMARY_FILE), zip, run_accession=RUNS, country_ID=SLUGS),


rule download_fastq:
    output:
        r1=temp(str(FASTQ_R1)),
        r2=temp(str(FASTQ_R2)),
    params:
        outdir=lambda w: str(DOWNLOAD_DIR / "reads_fastq" / w.run_accession),
    threads: 1
    resources:
        mem_mb=4000,
        time_min=120,
        download_slots=1
    conda:
        "envs/download.yaml"
    shell:
        r"""
        # random start delay so many parallel jobs don't hit ENA at the same moment
        sleep $((RANDOM % 60 + 1)) && set -euo pipefail

        mkdir -p "{params.outdir}"

        # Query ENA for fastq_ftp and fastq_md5
        report=$(wget -qO - \
          "https://www.ebi.ac.uk/ena/portal/api/filereport?accession={wildcards.run_accession}&result=read_run&fields=fastq_ftp,fastq_md5&format=tsv&download=false")

        # Skip header line and extract columns:
        # col1 = run_accession, col2 = fastq_ftp, col3 = fastq_md5
        fastq_ftp=$(printf '%s\n' "${{report}}" | tail -n +2 | cut -f2)
        fastq_md5=$(printf '%s\n' "${{report}}" | tail -n +2 | cut -f3)

        if [ -z "${{fastq_ftp}}" ] || [ "${{fastq_ftp}}" = "fastq_ftp" ]; then
            echo "[ERROR] No fastq_ftp returned for {wildcards.run_accession}" >&2
            exit 1
        fi

        if [ -z "${{fastq_md5}}" ] || [ "${{fastq_md5}}" = "fastq_md5" ]; then
            echo "[ERROR] No fastq_md5 returned for {wildcards.run_accession}" >&2
            exit 1
        fi

        # Split paired-end entries (semicolon-separated)
        IFS=';' read -r ftp_r1 ftp_r2 <<< "${{fastq_ftp}}"
        IFS=';' read -r md5_r1 md5_r2 <<< "${{fastq_md5}}"

        url_r1="ftp://${{ftp_r1}}"
        url_r2=""
        if [ -n "${{ftp_r2}}" ]; then
            url_r2="ftp://${{ftp_r2}}"
        fi

        # --- Download ---
        wget -c -t 5 --timeout=300 -P "{params.outdir}" "${{url_r1}}"
        if [ -n "${{url_r2}}" ]; then
            wget -c -t 5 --timeout=300 -P "{params.outdir}" "${{url_r2}}"
        fi

        # Map source filenames to Snakemake outputs
        r1_src=$(basename "${{ftp_r1}}")
        mv "{params.outdir}/${{r1_src}}" "{output.r1}"

        r2_present=0
        if [ -n "${{ftp_r2}}" ]; then
            r2_src=$(basename "${{ftp_r2}}")
            mv "{params.outdir}/${{r2_src}}" "{output.r2}"
            r2_present=1
        fi

        # --- MD5 integrity check on final output paths ---
        failed=0

        # ENA MD5 is for the file as downloaded (.fastq.gz), so check the gzipped file directly
        if ! echo "${{md5_r1}}  {output.r1}" | md5sum -c -; then
            echo "[ERROR] MD5 check failed for {output.r1}" >&2
            failed=1
        fi

        if [ $r2_present -eq 1 ]; then
            if ! echo "${{md5_r2}}  {output.r2}" | md5sum -c -; then
                echo "[ERROR] MD5 check failed for {output.r2}" >&2
                failed=1
            fi
        fi

        if [ $failed -ne 0 ]; then
            echo "[ERROR] One or more FASTQ files failed MD5 check, removing and failing rule" >&2
            rm -f "{output.r1}"
            if [ $r2_present -eq 1 ]; then
                rm -f "{output.r2}"
            fi
            exit 1
        fi
        """


# Optional read QC. It only runs if you un-comment the qc1/qc2 inputs in
# align_pfs47 / align_ap2g below (the FASTQs are temporary, so QC has to run
# before they are deleted).
rule fastqc:
    input:
        r1=str(FASTQ_R1),
        r2=str(FASTQ_R2),
    output:
        r1_html=str(FASTQC_R1),
        r2_html=str(FASTQC_R2),
    threads: 1
    resources:
        mem_mb=8000,
        time_min=60
    conda:
        "envs/fastqc.yaml"
    shell:
        r"""
        fastqc "{input.r1}" "{input.r2}"
        """


# --- Pfs47 branch -----------------------------------------------------------

rule align_pfs47:
    group: "fast"
    input:
        r1=str(FASTQ_R1),
        r2=str(FASTQ_R2),
        # qc1=str(FASTQC_R1),
        # qc2=str(FASTQC_R2),
    output:
        bam=temp(str(BAM_PFS47)),
        bai=temp(str(BAM_PFS47) + ".bai"),
        metrics=str(ALIGNMENT_DIR / "{run_accession}_{country_ID}_to_Pfs47_wgsmetrics.txt"),
    params:
        tmp=lambda w: TEMP_DIR / f"tmp.{w.run_accession}.pfs47",
        heap=lambda w, resources: java_heap_mb(resources),
    threads: 1
    resources:
        mem_mb=16000,
        time_min=240
    conda:
        "envs/align.yaml"
    shell:
        r"""
        mkdir -p "{ALIGNMENT_DIR}" "{TEMP_DIR}"

        bwa mem -M -T 30 -t {threads} -v 1 "{PFS47_FASTA}" "{input.r1}" "{input.r2}" \
        | samtools view --threads {threads} -F 4 -b \
        | samtools sort --threads {threads} -o "{output.bam}" -T "{params.tmp}" -

        samtools index "{output.bam}"
        picard -Xmx{params.heap}m CollectWgsMetrics \
            --INPUT "{output.bam}" \
            --OUTPUT "{output.metrics}" \
            --REFERENCE_SEQUENCE "{PFS47_FASTA}"
        """


rule mark_duplicates_pfs47:
    group: "fast"
    input:
        bam=str(BAM_PFS47),
    output:
        bam=temp(str(MARKED_PFS47)),
        bai=temp(str(MARKED_PFS47) + ".bai"),
        metrics=str(ALIGNMENT_DIR / "{run_accession}_{country_ID}_to_Pfs47_marked_metrics.txt"),
    params:
        heap=lambda w, resources: java_heap_mb(resources),
    threads: 1
    resources:
        mem_mb=16000,
        time_min=180
    conda:
        "envs/align.yaml"
    shell:
        r"""
        picard -Xmx{params.heap}m MarkDuplicates \
            --INPUT "{input.bam}" \
            --OUTPUT "{output.bam}" \
            --METRICS_FILE "{output.metrics}" \
            --CREATE_INDEX false \
            --VALIDATION_STRINGENCY SILENT \
            --REMOVE_DUPLICATES true

        # Make sure the index matches Snakemake's declared output
        samtools index "{output.bam}" "{output.bai}"
        """


rule variant_calling_pfs47:
    group: "fast"
    input:
        bam=str(MARKED_PFS47),
    output:
        vcf=str(VCF_FILE),
    threads: 1
    resources:
        mem_mb=16000,
        time_min=180
    conda:
        "envs/calling.yaml"
    shell:
        r"""
        mkdir -p "{VCF_DIR}"

        bcftools mpileup -Ou --threads {threads} -f "{PFS47_FASTA}" "{input.bam}" | \
        bcftools call -mv -Ov --threads {threads} -o "{output.vcf}"
        """


# Categorize one sample's VCF into a geographic haplotype, merging it into the
# shared combined TSV (categorize_pfs47_alleles.py de-dups on run_accession).
# Every sample updates that one TSV, so it can't be a clean per-rule output;
# instead each sample's tracked output is an empty marker file. flock serializes
# the read-modify-write of the shared TSV so parallel jobs don't clobber each other.
rule categorize_pfs47:
    group: "fast"
    input:
        vcf=str(VCF_FILE),
    output:
        marker=str(PFS47_MARKER),
    params:
        calls=str(PFS47_CALLS_TSV),
        lock=str(PFS47_LOCK),
        script=str(BASE_DIR / "categorize_pfs47_alleles.py"),
    threads: 1
    resources:
        mem_mb=4000,
        time_min=30
    conda:
        "envs/python.yaml"
    shell:
        r"""
        mkdir -p "$(dirname "{output.marker}")"

        flock "{params.lock}" \
            python "{params.script}" "{input.vcf}" \
                --output "{params.calls}" \
                --reference "{PFS47_FASTA}"

        touch "{output.marker}"
        """


# --- AP2-G branch -----------------------------------------------------------
# Aligns to the Dd2 AP2-G locus, then genotype_sample.py compares the median
# depth inside the Dd2 insertion with the median depth over the rest of the locus.

rule align_ap2g:
    group: "fast"
    input:
        r1=str(FASTQ_R1),
        r2=str(FASTQ_R2),
        # qc1=str(FASTQC_R1),
        # qc2=str(FASTQC_R2),
    output:
        bam=temp(str(BAM_AP2G)),
        bai=temp(str(BAM_AP2G) + ".bai"),
        metrics=str(ALIGNMENT_DIR / "{run_accession}_{country_ID}_to_AP2G_wgsmetrics.txt"),
    params:
        tmp=lambda w: TEMP_DIR / f"tmp.{w.run_accession}.ap2g",
        heap=lambda w, resources: java_heap_mb(resources),
    threads: 1
    resources:
        mem_mb=16000,
        time_min=240
    conda:
        "envs/align.yaml"
    shell:
        r"""
        mkdir -p "{ALIGNMENT_DIR}" "{TEMP_DIR}"

        bwa mem -M -T 30 -t {threads} -v 1 "{AP2G_FASTA}" "{input.r1}" "{input.r2}" \
        | samtools view --threads {threads} -F 4 -b \
        | samtools sort --threads {threads} -o "{output.bam}" -T "{params.tmp}" -

        samtools index "{output.bam}"
        picard -Xmx{params.heap}m CollectWgsMetrics \
            --INPUT "{output.bam}" \
            --OUTPUT "{output.metrics}" \
            --REFERENCE_SEQUENCE "{AP2G_FASTA}"
        """


rule mark_duplicates_ap2g:
    group: "fast"
    input:
        bam=str(BAM_AP2G),
    output:
        bam=temp(str(MARKED_AP2G)),
        bai=temp(str(MARKED_AP2G) + ".bai"),
        metrics=str(ALIGNMENT_DIR / "{run_accession}_{country_ID}_to_AP2G_marked_metrics.txt"),
    params:
        heap=lambda w, resources: java_heap_mb(resources),
    threads: 1
    resources:
        mem_mb=16000,
        time_min=180
    conda:
        "envs/align.yaml"
    shell:
        r"""
        picard -Xmx{params.heap}m MarkDuplicates \
            --INPUT "{input.bam}" \
            --OUTPUT "{output.bam}" \
            --METRICS_FILE "{output.metrics}" \
            --CREATE_INDEX false \
            --VALIDATION_STRINGENCY SILENT \
            --REMOVE_DUPLICATES true

        # Make sure the index matches Snakemake's declared output
        samtools index "{output.bam}" "{output.bai}"
        """


rule genotype_ap2g:
    group: "fast"
    input:
        bam=str(MARKED_AP2G),
        # The index is listed so Snakemake keeps the temp .bai until this rule
        # has run; pysam needs it to read depth along the locus.
        bai=str(MARKED_AP2G) + ".bai",
    output:
        summary=str(SUMMARY_FILE),
    params:
        country=lambda w: sample_from_wc(w)["country"],
        run=lambda w: sample_from_wc(w)["run"],
        script=str(BASE_DIR / "genotype_sample.py"),
    threads: 1
    resources:
        mem_mb=16000,
        time_min=60
    conda:
        "envs/python.yaml"
    shell:
        r"""
        python "{params.script}" "{params.country}" "{params.run}" \
            --bam "{input.bam}" \
            --reference "{AP2G_FASTA}" \
            --output "{output.summary}"
        """
