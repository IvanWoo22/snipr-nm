# SNIPR-Nm — Small RNA Sequencing Analysis Pipeline

SNIPR-Nm is a high-throughput sequencing analysis workflow accompanying the experimental method for studying small-RNA abundance and 3′-terminal 2′-O-methylation (Nm).

SNIPR-Nm trims paired small-RNA reads with Cutadapt and merges pairs with PEAR. The analysis uses **exact-match counts** from `mirna.exact.tsv` for every supplied reference, including external controls and zero-count entries. The built-in offline QC report covers raw R1/R2, trimmed R1/R2 and merged reads.

[中文说明](README_zh.md) includes setup, code-update instructions, parameter definitions and scientific interpretation.

## Contents

- [Background: What is SNIPR-Nm?](#background-what-is-snipr-nm)
- [Directory structure](#directory-structure)
- [Pipeline architecture](#pipeline-architecture)
- [Installation and setup](#installation-and-setup)
- [Updating an existing installation](#updating-an-existing-installation)
- [Inputs](#inputs)
- [Running and resources](#running-and-resources)
- [Count definitions and outputs](#count-definitions-and-outputs)
- [QC, storage and limitations](#qc-storage-and-limitations)
- [Recount from portable checkpoints](#recount-from-portable-checkpoints)
- [FAQ](#faq)
- [References](#references)

## Background: What is SNIPR-Nm?

3′-terminal 2′-O-methylation (Nm) is an important modification affecting small-RNA stability and function. It is widespread in plant small RNAs and is well established in animal piRNAs; Nm has also been reported in mammalian miRNAs. Measuring abundance together with terminal modification helps connect these molecules to their biological roles. This is the question that motivated SNIPR-Nm. See [Tang et al., 2025](https://doi.org/10.64898/2025.12.11.693694).

**Why combine abundance and modification measurements?** Conventional small RNA-seq can underestimate Nm-modified molecules because of adapter-ligation bias. Standard stem-loop RT-qPCR measures selected targets but does not, by itself, identify their terminal methylation status. These limitations motivated a sequencing-based approach to studying abundance and modification across many targets.

The SNIPR-Nm experimental method uses a library design sensitive to terminal Nm. The method paper reports an application to piRNAs and miRNAs in mouse testis.

The sequencing workflow supports reference-based counting of plant or animal small RNAs and external controls when the library design and adapters are compatible. See [Count definitions and outputs](#count-definitions-and-outputs).

## Directory structure

```text
snipr-nm/
├── SNIPR-Nm.nf             # Nextflow workflow
├── nextflow.config         # Parameters and resource profiles
├── samplesheet.csv         # Sample-sheet template; replace placeholder paths
├── src/fastq_metrics.cpp   # Native full-file QC and sequence counting
├── bin/                    # Input checks, preprocessing, counting and reports
│   ├── stage_metrics.py    # Per-stage QC and merged-read counting
│   ├── mirna_count.pl      # Reference matching
│   ├── checkpoint_tools.py # Seal and verify portable counts checkpoints
│   ├── snipr_qc.py         # Standalone Python QC
│   ├── fastq2count.pl      # Standalone Perl sequence counting
│   └── aggregate_qc.py     # Batch QC report
├── scripts/nextflow-local.sh
├── README.md
└── README_zh.md
```

The tree highlights the main entry points; `bin/` also contains helpers for trimming, PEAR, compact-mode cleanup, matrix export and HTML rendering. Supply your own reference FASTA with `--mirna_fa`; the repository does not bundle a species reference.

## Pipeline architecture

The workflow trims adapters, merges paired reads, counts sequences and compiles an exact-match matrix across samples. It collects QC before trimming, after trimming and after merging.

```text
Paired FASTQ (R1/R2)
    ↓
Input validation and checksum audit → raw R1/R2 QC
    ↓
Cutadapt: adapter trimming → clean R1/R2 QC
    ↓
PEAR: paired-read merging
    ↓
Native scanner: sequence counts + merged QC
    ↓
Validated counts checkpoint
    ↓
Exact matching to reference sequences
    ↓
Exact-match count matrix (mirna.exact.tsv)

raw + clean + merged QC → sample reports → batch SNIPR QC report
```

Use `checkpoint` for step-level resume or `compact` to reduce intermediate disk use. Both modes use the same count definitions. Use `--counts_sheet` to start reference recounting from validated count files.

## Installation and setup

### 1. Install the dependencies

On Linux/macOS, use Conda; if needed, install the matching architecture from the [official Miniforge instructions](https://github.com/conda-forge/miniforge#install). Skip environment creation if you already have the dependencies. The command below pins the main tool versions validated with this workflow:

```bash
conda create -n snipr --override-channels --strict-channel-priority \
  -c conda-forge -c bioconda \
  nextflow=25.10.4 openjdk=21 python=3.12 cutadapt=5.2 pear=0.9.11 \
  perl gzip git
conda activate snipr
```

The native QC scanner also requires a C++17 compiler and zlib development files. Nextflow builds and caches it automatically. Install these once for your operating system:

```bash
# Ubuntu / Debian
sudo apt-get update
sudo apt-get install build-essential zlib1g-dev
```

```bash
# macOS: install Xcode Command Line Tools and complete the installer dialog
xcode-select --install
```

On other Linux distributions, install the equivalent C++ compiler and zlib development packages. Verify the tools in the active environment:

```bash
command -v nextflow java cutadapt pear python3 perl gzip git c++
nextflow -version
java -version
python3 --version
perl -MIO::Uncompress::Gunzip -e 'print "Perl gzip support OK\n"'
```

The scripts use Python 3.11+ with its standard library and Perl with `IO::Uncompress::Gunzip`. See the [Bioconda](https://bioconda.github.io/) and [Nextflow installation documentation](https://docs.seqera.io/nextflow/install) for installation details.

### 2. Get the code and prepare inputs

```bash
git clone https://github.com/IvanWoo22/snipr-nm.git
cd snipr-nm
cp samplesheet.csv my_samples.csv
nextflow run SNIPR-Nm.nf --help
```

Edit `my_samples.csv`, keeping the `sample_id,R1,R2` header and filling in real sample IDs and paired FASTQ paths below it. Prepare a reference FASTA for your species, target RNAs and external controls. See [Inputs](#inputs) for the format and constraints. When using the Conda environment above, run `conda activate snipr` in each new terminal.

### 3. Save the configuration and run

Create your own `run.config` in the project directory, replace the reference path, and check that the adapters match your library. Relative sample-sheet, reference and output paths resolve from the launch directory:

```groovy
params {
    samplesheet = 'my_samples.csv'
    mirna_fa = '/path/to/reference.fa'
    outdir = 'results'
    adaptor_r1 = 'AGATCGGAAGAGCACA'
    adaptor_r2 = 'GATCGTCGGACTGTAGAA'
}
```

Tools available on PATH need no absolute paths. For a tool installed elsewhere, set, for example, `params.pear_bin = '/full/path/to/pear'` in `run.config`; other overrides are `cutadapt_bin`, `perl_bin`, `py_bin` and `cxx_bin`. These values accept executable paths only. Keeping personal sample sheets and configuration in separate files avoids editing the bundled files when updating the repository.

```bash
nextflow run SNIPR-Nm.nf -c run.config \
  -work-dir work -with-trace trace.tsv
```

After completion, inspect `results/mirna.exact.tsv` and `results/snipr_qc_report.html`. To resume, run the same command from the same launch directory with `-resume` and a new trace filename, keeping the original inputs, options, `work/` and `.nextflow/`. See [Running and resources](#running-and-resources) for resource settings and command-line overrides.

<details>
<summary>Existing environments or offline Nextflow</summary>

An existing environment only needs the dependencies above and executables on PATH. If the Nextflow 25.10.4 JAR is already under `.runtime/nextflow/` or `NXF_HOME`, set `JAVA_HOME` to Java 21 and use `scripts/nextflow-local.sh` in place of `nextflow`; the launcher does not install dependencies. Validate tool upgrades in a new work directory because version changes to tools on PATH do not automatically invalidate the Nextflow cache.

</details>

## Updating an existing installation

Wait for active runs to finish, save local source edits and activate the original runtime environment, then run:

```bash
cd /path/to/snipr-nm
git status --short
git switch main
git pull --ff-only origin main
nextflow run SNIPR-Nm.nf --help
```

Resolve unsaved source edits or diverged Git history before updating; personal sample sheets, configuration and analysis data do not need to be committed. This updates pipeline code only; see [Installation and setup](#installation-and-setup) for dependency changes. Resume using the original command plus `-resume`, retaining the inputs, configuration, launch directory and work directory. Tasks affected by code changes may rerun.

## Inputs

The repository's `samplesheet.csv` is a format template. Save your copy as `my_samples.csv` and replace the placeholder paths before running.

CSV columns: `sample_id,R1,R2`; optional `R1_md5,R2_md5` contain MD5 checksums of the input files as delivered, including gzip compression. Relative paths resolve against the CSV directory. Quote paths containing commas.

```csv
sample_id,R1,R2
S1,/path/to/S1_R1.fastq.gz,/path/to/S1_R2.fastq.gz
S2,/path/to/S2_R1.fastq.gz,/path/to/S2_R2.fastq.gz
```

Sample IDs must begin with an ASCII letter or digit and contain only ASCII letters, digits, `_`, `-`, `.`. The workflow reserves some IDs for output columns, including `Name`. Empty sheets, duplicate IDs and reused mate files are rejected. FASTQ files can be plain or gzip, use four-line records, ACGTN sequences and Phred+33 quality. Inputs must have finished transferring before the run. Input audits record SHA256, MD5, size and modification time; file-content identity is checked around trimming; supplied MD5 values are compared explicitly. Without a supplied expected checksum, hashing does not establish transfer completeness.

A reference FASTA is required: no species is assumed. Multiline sequences, lowercase and RNA U are normalized to uppercase DNA. References must contain at least four ACGTN bases. Full headers and reference order are preserved; duplicate names fail. Every reference is counted: supply a miRNA/control subset if the original FASTA also contains other RNA classes. Identical-sequence aliases remain separate rows, so summing reference rows is not a deduplicated read-union count.

## Running and resources

### Start and resume

After the first run described above, resume with the same `run.config`, launch directory, inputs and work directory. Keep any original profile or command-line overrides as well:

```bash
nextflow run SNIPR-Nm.nf -c run.config \
  -work-dir work -resume -with-trace trace.resume.tsv
```

Alternatively, start a run by supplying inputs directly on the command line:

```bash
nextflow run SNIPR-Nm.nf \
  --samplesheet my_samples.csv --mirna_fa /path/to/reference.fa \
  --outdir results -work-dir work -with-trace trace.tsv
```

Command-line `--parameter` values override the corresponding `params` values in `run.config`. `-c`, `-profile`, `-work-dir` and `-resume` are Nextflow options with one leading hyphen; workflow parameters use two. For a separate analysis, choose a new `analysis/<batch>/` directory for results, work files and the trace, or use a directory outside the repository. Omit `-resume`. Git ignores `analysis/`.

### View progress and results

While running, inspect `.nextflow.log` from another terminal. After normal completion with `SNIPR-Nm completed successfully`, inspect the result tables:

```bash
tail -n 20 .nextflow.log
head -n 5 results/mirna.exact.tsv
head -n 5 results/snipr_qc_data/sample_summary.tsv
```

Open `results/snipr_qc_report.html` in a browser (`open results/snipr_qc_report.html` on macOS or `xdg-open results/snipr_qc_report.html` on desktop Linux). On a remote server, copy the HTML report and `snipr_qc_data/` to your computer for offline viewing. Use your configured output path if different from `results`.

### Resource profiles and parameters

| Profile | CPU budget | Memory budget | Task slots | Cutadapt / PEAR / compact threads |
|---|---|---|---|---|
| `desktop` (default) | 6 | 10 GB | 6 | 4 / 4 / 4 |
| `workstation` | 8 | 12 GB | 8 | 4 / 4 / 4 |
| `test` | 2 | 6 GB | 4 | 1 / 1 / 1 |

For example, start a separate run using the workstation profile:

```bash
nextflow run SNIPR-Nm.nf -c run.config -profile workstation \
  --outdir analysis/workstation/results -work-dir analysis/workstation/work \
  -with-trace trace.workstation.tsv
```

Each scan uses one CPU. Defaults allow up to four tasks per QC process and two per counting or preprocessing process; `test` reduces the QC and preprocessing caps. The total budget applies to one workflow invocation and reserves resources for scheduling; it is not an OS-enforced limit. Independent runs do not share that budget. Cluster execution requires a separate executor configuration; no LSF configuration is bundled.

| Parameter | Default | Meaning |
|---|---|---|
| `--samplesheet` | `samplesheet.csv` | Input sample sheet |
| `--mirna_fa` | required | Small-RNA/control reference FASTA |
| `--outdir` | `./results` | Published output directory |
| `--adaptor_r1` | `AGATCGGAAGAGCACA` | R1 3′ adapter |
| `--adaptor_r2` | `GATCGTCGGACTGTAGAA` | R2 3′ adapter |
| `--cutadapt_opts` | `-O 5 -m 17 -e 0.18 --discard-untrimmed` | Adapter trimming and read filtering options |
| `--pear_min_ovlp` | `17` | Minimum overlap, PEAR **`-v`** |
| `--pear_min_length` | `17` | Minimum assembled length, PEAR **`-n`** |
| `--pear_memory` | `1G` | PEAR `-y` working-memory argument |
| `--cutadapt_threads` / `--pear_threads` | `4` / `4` | Tool thread counts |
| `--qc_sample_reads` | `100000` | First N reads per stage for detailed QC |
| `--local_cpus` / `--local_memory` | `6` / `10 GB` | Local scheduling budget |
| `--local_queue_size` | `6` | Concurrent task limit |
| `--intermediates` | `checkpoint` | Step-level cache or temporary-file cleanup with `compact` |
| `--counts_sheet` | unset | Validated counts sample sheet; skips FASTQ preprocessing and QC |
| `--count_max_unique` | `1000000` | Spill exact counts at this unique-sequence threshold; no read truncation |
| `--qc_max_forks` / `--count_max_forks` | `4` / `2` | Per-process QC/count concurrency caps |
| `--preprocess_max_forks` | `2` | Per-process preprocessing cap, not a combined cap across stages |
| `--compact_threads` | `4` | Threads for sequential tools inside a compact task |
| `--execution_reports` | `false` | Write trace, report and timeline under pipeline_info |

Use one resource profile per run. Command-line `--local_cpus`, `--local_memory`, `--local_queue_size` and tool-thread options override its defaults. When overriding resources in a separate `-c` file, set `executor.cpus`, `executor.memory`, `executor.queueSize` and the appropriate `process` selectors directly; changing only a late `params.*` assignment does not recompute previously derived config values. See the [Nextflow configuration rules](https://docs.seqera.io/nextflow/config).

`cutadapt_opts` is parsed into an argument list in both modes. Quoted values are supported; shell substitutions, variable expansion, pipes and redirects are not evaluated. Changing adapters, filters or PEAR settings changes the reads entering counting; record the settings and revalidate them.

### Default Cutadapt filtering

| Option | Meaning |
|---|---|
| `-O 5` | At least 5 adapter bases must align to the read |
| `-m 17` | Discard reads shorter than 17 nt after trimming |
| `-e 0.18` | Maximum adapter-match error rate of 0.18 |
| `--discard-untrimmed` | Discard reads without a detected adapter |

With adapters supplied for both mates and the default `--pair-filter=any`, either mate failing a filter discards the pair. These defaults do not add `-q` quality trimming. See the [Cutadapt 5.2 guide](https://cutadapt.readthedocs.io/en/v5.2/guide.html#filtering-paired-end-reads).

`--cutadapt_opts` replaces the entire default option string. Quote the full string on the command line, or set `params.cutadapt_opts` in `run.config`. Keep any defaults you still need when adding options such as `-q`, `--max-n` or `-M`.

## Count definitions and outputs

An **exact match** requires the full merged-read sequence to equal the reference sequence. Each reference retains its own row, including references with identical sequences or zero matches.

The files used to inspect counts and QC are shown below.

```text
results/
├── reference_annotations.tsv          # All reference names/sequences, including controls
├── mirna.exact.tsv                    # Name, sequence, exact counts for each sample
├── snipr_qc_report.html               # Built-in offline SNIPR batch report
├── snipr_qc_data/                     # Sample summary TSV, stage JSONs and sample reports
└── S1/
    ├── input_manifest.json
    ├── cutadapt.log / cutadapt.json
    ├── pear.log / pear.json           # pear.json only in checkpoint; compact has intermediates.json
    ├── reads.count.tsv.gz             # sequence/count, no header
    ├── counts.manifest.json           # Portable checkpoint hashes, inputs/parameters and QC evidence
    ├── S1_qc_metrics.json
    ├── S1_quality_by_pos.json
    ├── S1_length_dist.json
    └── S1_qc_report.html
```

`mirna.exact.tsv` is a tab-separated matrix with `Name` and `sequence` columns followed by one count column per sample. Each row of `reads.count.tsv.gz` contains a unique merged-read sequence and its frequency, before reference matching. `S1/` illustrates a sample directory. Use `cutadapt.log`/`cutadapt.json` to inspect adapter hits and filter retention, and `pear.log` to inspect merged, unmerged and discarded counts.

In `mirna.exact.tsv`, sample columns follow the sample sheet and reference rows follow the FASTA. Aggregation checks that all samples and references are present. For standalone reference matching, run `perl bin/mirna_count.pl [--header] counts.tsv[.gz] reference.fa`. `fastq2count.pl` accepts stdin or a single FASTQ filename.

## QC, storage and limitations

The report separates whole-file metrics from first-N detailed metrics:

| Metric | Scope and definition |
|---|---|
| Reads, bases, length distribution | All records in raw R1/R2, clean R1/R2 and merged files |
| Mean quality, Q30, GC | All bases; Q30 is the percentage with Phred ≥30, GC is (G+C)/all bases, including N in the denominator |
| 18–25 nt fraction | Reads of that length divided by all reads, including reads longer than 50 nt; not a measure of miRNA identity |
| Trim / merge retention | Clean pairs/raw pairs and merged pairs/clean pairs in `snipr_qc_data/sample_summary.tsv` |
| Position quality, sequence redundancy, dinucleotide entropy, complete adapter motif | First `qc_sample_reads` reads per stage; explicitly labelled with sample size, not a random sample |

Redundancy is not PCR duplication, and complete motif prevalence is not partial-adapter contamination. Empty denominators are null/NA. QC does not filter reads. Interpret these metrics against the library design, RNA class and controls; there is no universal pass/fail cutoff across libraries.

The workflow reconciles raw mate counts, Cutadapt input/output, PEAR assembled/unassembled/discarded counts and the sum of sequence counts. A library with zero reads after trimming skips PEAR and retains zero reference counts.

With `-resume`, changing the reference FASTA can reuse preprocessing. In `checkpoint` mode, changing the QC sample size recomputes metrics and counts while reusing completed trimming and merging steps.

`checkpoint` keeps compressed merged reads in the work directory for step-level resume. `compact` removes temporary trimmed and merged FASTQ files after validating each sample's counts and QC. Resuming a failed `compact` task can repeat preprocessing for that sample. Allow space for uncompressed PEAR outputs for all samples that merge concurrently.

To start a new FASTQ run with compact intermediates and execution reports:

```bash
nextflow run SNIPR-Nm.nf -c run.config \
  --intermediates compact --outdir analysis/compact/results \
  -work-dir analysis/compact/work --execution_reports true
```

When `--count_max_unique` is reached, sequence counting writes temporary files to the task work directory. Allow disk space for those files. Memory use depends on the number of unique sequences, read length and the QC sample size.

Wait for successful completion before using the batch results. A failed run may leave partial outputs. Keep the work directory and `.nextflow/cache` to resume. Use a fresh output directory when changing the sample set. After upgrading tools on PATH, validate in a fresh work directory. On macOS, a run without containers may have blank CPU and memory fields in the trace.

`--execution_reports true` writes `pipeline_info/trace.tsv`, `report.html`, and `timeline.html`, overwriting per run. Use new outdirs or explicit `-with-trace/-with-report/-with-timeline` paths for a history.

## Recount from portable checkpoints

Save a `checkpoints.csv` with the following columns. Relative paths resolve against this CSV directory:

```csv
sample_id,counts,manifest
S1,/results/S1/reads.count.tsv.gz,/results/S1/counts.manifest.json
S2,/results/S2/reads.count.tsv.gz,/results/S2/counts.manifest.json
```

```bash
nextflow run SNIPR-Nm.nf --counts_sheet checkpoints.csv \
  --mirna_fa updated_reference.fa --outdir analysis/recount/results \
  -work-dir analysis/recount/work
```

Import checks the `snipr-counts-v1` manifest, sample identity, file checksums, sorted unique sequences, read totals and QC evidence. Recounting uses the validated count files and the supplied reference to generate a new matrix. Preserve raw FASTQ files to retain read IDs, quality scores and pairing information.

## FAQ

### An input file cannot be found

Check the sample sheet and reference path, and confirm that the files exist and have finished transferring. Relative FASTQ paths are resolved against the sample-sheet directory. Software paths must identify an executable; verify its availability in the environment used to launch Nextflow.

### A sample or reference has zero counts

Check `cutadapt.json`, `pear.log` and the sample QC report to locate where reads were retained or lost. A sample with no reads after trimming is supported and keeps zero-count reference rows. For a reference with zero matches, check whether its full sequence occurs in `reads.count.tsv.gz`. Both relative and absolute `--outdir` paths are supported; changing the path alone does not resolve a failed task or a missing report. A failed workflow can leave partial published outputs.

### Adding more samples

Append unique sample IDs and mate paths to the sample sheet, then rerun the original command with `-resume` from the same launch directory and work directory. Unchanged samples can reuse their cached tasks. If removing samples or changing the analysis set, prefer a new output directory because obsolete published sample directories are not removed automatically.

### Investigating a failed step

Start with `.nextflow.log`, then inspect `.command.err`, `.command.out` and `.command.sh` in the failed task's work directory. Correct the reported input, dependency or resource problem before resuming with the original command plus `-resume`. Keep the work directory and `.nextflow/` cache while investigating; they contain the evidence and cached outputs needed for recovery.

## References

Tang Y, et al. **A high-throughput methods SNIPR-Nm reveals small RNA methylation ratio.** bioRxiv, 2025 (preprint). [doi:10.64898/2025.12.11.693694](https://doi.org/10.64898/2025.12.11.693694). Consult the method paper for experimental design, controls and interpretation of Nm ratios.
