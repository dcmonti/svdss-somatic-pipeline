# SVDSS Somatic SV Pipeline

A Snakemake pipeline for somatic structural variant (SV) calling from long-read
sequencing data (PacBio HiFi) using [SVDSS](https://github.com/Parsoa/SVDSS).

The pipeline:

1. Error-corrects normal reads with `hifiasm` and emits the `r_utg` contigs.
2. Error-corrects tumor reads with `hifiasm` (somatic-aware threshold).
3. Aligns tumor (and optionally normal) EC reads to the reference with `minimap2`.
4. Builds a [ropebwt3](https://github.com/lh3/ropebwt3) FMD index over
   `reference + r_utg_contigs + reads_missing_from_contigs`.
5. Extracts Sample-Specific Strings (SFS) from the tumor reads.
6. Runs `SVDSS call` to produce a sorted VCF of somatic SV candidates.

```
hifiasm(N) ─► r_utg.gfa ─► r_utg.fa ─┐
hifiasm(N) ─► normal.ec.fa ──────────┤
                                      ├─► index_base.fmd ─► search(normal) ─► missing.fa
                                      │                                          │
                                      └──────────────► index_full.fmd ◄──────────┘
                                                              │
hifiasm(T) ─► tumor.ec.fa ─► align ─► tumor.bam ─┐            │
                                                  │   search(tumor) ─► specifics.sfs
                                                  │            │
                                                  └──► SVDSS call ─► calls.vcf
```

---

## Repository layout

```
.
├── Snakefile               # workflow
├── config.example.yaml     # template — copy to config.yaml and edit
├── envs/
│   └── environment.yml     # conda env (snakemake + minimap2/samtools/bcftools/pysam)
└── scripts/
    └── tag_bam.py          # used only when call.use_haplotags = true
```

Outputs land under `outdir` (default: `results/`) and `hifiasm_outdir` (default: `hifiasm/`).

---

## Installation

### 1. Conda environment (Snakemake + alignment / VCF tooling)

The repo ships a conda env file at [envs/environment.yml](envs/environment.yml).
Use **mamba** (or `conda`) and `bioconda`:

```bash
# one-time channel setup (skip if already done)
conda config --add channels defaults
conda config --add channels bioconda
conda config --add channels conda-forge
conda config --set channel_priority strict

# create the env
conda env create -f envs/environment.yml
conda activate svdss-somatic
```

This installs: `snakemake`, `minimap2`, `samtools`, `bcftools`, `pysam`, `python>=3.9`.

> Note: `SVDSS` and `hifiasm` are **not** in the conda env because this pipeline
> assumes the custom builds documented below.

### 2. SVDSS (build from source)

This pipeline uses the somatic-oriented fork of SVDSS (the upstream binary does
not expose `--normal-contigs-bam` and a few other flags). Build it and either
put it on `PATH` or point to it explicitly via `svdss_bin` in the config:

```bash
git clone --recursive https://github.com/dcmonti/SVDSS
cd SVDSS
mkdir build && cd build
cmake .. && make -j
# the binary is build/SVDSS
```

### 3. hifiasm (build from source)

The tumor error-correction step requires the somatic-aware fork of hifiasm that
exposes `--tumor-purity`, `--clonality`, `--dispersion`, `--somatic-fnr` and
`--bin-only`. Standard upstream hifiasm only works if you set
`hifiasm.tumor_purity: 0` and `hifiasm.classic: true` in the config, in which
case the pipeline falls back to plain `--het-cov`.

```bash
git clone https://github.com/ldenti/hifiasm/
cd hifiasm
git checkout het_cov
make -j
# the binary is ./hifiasm
```

Point at the binaries from the config:

```yaml
svdss_bin:   "/path/to/SVDSS/build/SVDSS"
hifiasm_bin: "/path/to/hifiasm/hifiasm"
```

If they are on `PATH`, leave the defaults (`SVDSS`, `hifiasm`).

### 4. (Optional) haplotagging

If you plan to set `call.use_haplotags: true`, you must provide a tumor BAM that
already carries `HP:i:` tags. Typical preparation pipeline (run outside this
repo, e.g. with the small variant calls from DeepVariant or Clair3):

```
DeepVariant/Clair3  ─►  whatshap phase  ─►  whatshap haplotag  ─►  tumor.haplotag.bam
```

Pass the resulting BAM via `call.tumor_haplotag_bam` in the config.

---

## Quick start

```bash
# 1. Copy the example config and edit paths
cp config.example.yaml config.yaml
$EDITOR config.yaml

# 2. Dry-run (shows the DAG without executing)
snakemake --configfile config.yaml -j 16 -np

# 3. Full execution
snakemake --configfile config.yaml -j 16

# 4. (Optional) render the DAG
snakemake --configfile config.yaml --dag | dot -Tpng > dag.png
```

Run individual checkpoints:

```bash
snakemake --configfile config.yaml -j 16 hifiasm/normal_het_10/normal.r_utg.fa
snakemake --configfile config.yaml -j 16 results/index/full.fmd
snakemake --configfile config.yaml -j 16 results/search/specifics.dedup.sfs
snakemake --configfile config.yaml -j 16 results/call/calls.vcf
```

---

## Configuration cheat-sheet

All knobs live in `config.yaml`. The most relevant ones:

| Section | Key | Meaning |
|---|---|---|
| top-level | `reference` | reference FASTA |
| top-level | `second_reference` | optional extra FASTA folded into the FMD index |
| top-level | `normal_reads`, `tumor_reads` | input FASTQ/FASTA (raw, pre-EC) |
| `hifiasm` | `normal_het_cov` | hifiasm `--het-cov` on the normal sample |
| `hifiasm` | `tumor_purity` > 0 | switch tumor EC to negative-binomial threshold (`--tumor-purity` + friends) |
| `hifiasm` | `tumor_het_cov` | tumor `--het-cov` (used when `tumor_purity == 0`) |
| `hifiasm` | `classic: true` | run stock upstream hifiasm without any custom flags |
| `search` | `noputative` / `noassemble` | toggle the two SVDSS search filters |
| `call` | `min_cluster_weight` | minimum supporting reads per call (default 2) |
| `call` | `min_sv_length` | minimum SV length reported (default 25 bp) |
| `call` | `use_normal_contigs` | enable germline filter via aligned r_utg contigs |
| `call` | `use_haplotags` + `tumor_haplotag_bam` | propagate HP tags into SFS / call BAM |
| `call` | `exclusion_bed` | BED of regions to skip (e.g. centromeres) |
| `prebuilt` | any path | skip the corresponding upstream step |
| top-level | `threads` | per-rule thread cap |

See [config.example.yaml](config.example.yaml) for the full, commented list.

### Resuming from precomputed inputs

If you already have, say, a built FMD index or EC FASTA, set the appropriate
key under `prebuilt:`:

```yaml
prebuilt:
  fmd_index:       "/path/to/full.fmd"      # skips index_base + search_normal + extract + index_full
  rutg_fa:         "/path/to/normal.r_utg.fa"
  normal_ec_reads: "/path/to/normal.ec.fa"
  tumor_ec_reads:  "/path/to/tumor.ec.fa"
  tumor_bam:       "/path/to/tumor.bam"     # skips hifiasm_tumor + align_tumor
  normal_bam:      "/path/to/normal.bam"
```

---

## Output

```
results/
├── search/
│   ├── specifics.sfs
│   └── specifics.dedup.sfs
├── index/
│   └── full.fmd
├── call/
│   ├── calls.unsorted.vcf
│   ├── calls.vcf            # ← main output
│   ├── calls.clusters       # (save_clusters: true)
│   └── calls.poa            # (save_poa: true)
├── haplotypes/              # only when use_haplotags: true
│   └── haplotypes_tumor.txt
├── logs/
└── benchmarks/

hifiasm/
├── <normal_sample>_het_<N>/
│   ├── normal.bp.r_utg.gfa
│   ├── normal.r_utg.fa
│   ├── normal.ec.fa
│   ├── normal.ec.base.fmd
│   ├── normal.ec.sfs
│   └── normal.ec.missing.fa
└── <tumor_sample>_{nb_…|het_<N>}/
    ├── tumor.ec.fa
    ├── tumor.ec.bin
    ├── tumor.all.bam
    └── tumor.all.bam.bai
```

Main VCF INFO fields produced by `SVDSS call`:

- `SVTYPE` — `INS` or `DEL` (also `BND` / `INV` / `DUP` when `clipped: true`)
- `SVLEN` — length (negative for deletions)
- `END` — end position
- `WEIGHT` — number of supporting reads
- `COV`, `COV0`, `COV1`, `COV2` — total and per-haplotype coverage
- `CIGAR` — consensus-to-reference CIGAR
- `READS` — comma-separated supporting read names

Genotype fields are `./.` placeholders unless a downstream genotyper (e.g.
`kanpig`) is run on `calls.vcf`.

---

## Dependencies

Installed via [envs/environment.yml](envs/environment.yml):

- [Snakemake](https://snakemake.readthedocs.io/) ≥ 7
- [minimap2](https://github.com/lh3/minimap2)
- [samtools](http://www.htslib.org/) / [bcftools](http://www.htslib.org/)
- [pysam](https://github.com/pysam-developers/pysam)

Installed manually:

- [SVDSS](https://github.com/dcmonti/SVDSS) (somatic fork — see *Installation §2*)
- [hifiasm](https://github.com/ldenti/hifiasm/tree/het_cov) (somatic fork — see *Installation §3*)
