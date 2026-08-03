#!/usr/bin/env snakemake -s
# ============================================================
# SVDSS Somatic SV Calling Pipeline
#
# Workflow:
#   1. hifiasm normal       -> normal.bp.r_utg.gfa + normal.ec.fa
#   2. gfa2fa                -> normal.r_utg.fa
#   3. hifiasm tumor (EC)   -> tumor.ec.fa
#   4. minimap2 tumor EC     -> tumor.all.bam
#   5. SVDSS index base      -> base.fmd       (ref [+ second_ref] + r_utg)
#   6. SVDSS search normal   -> normal.sfs
#   7. extract missing reads -> missing.fa     (reads not represented in r_utg)
#   8. SVDSS index full      -> full.fmd       (ref [+ second_ref] + r_utg + missing)
#   9. SVDSS search tumor    -> specifics.sfs
#  10. dedup / annotate SFS  -> specifics.dedup.sfs
#  11. (optional) align r_utg to reference for germline contig filter
#  12. (optional) tag tumor BAM with HP from a user-provided haplotag BAM
#  13. SVDSS call            -> calls.unsorted.vcf
#  14. bcftools sort         -> calls.vcf
# ============================================================

import gzip
import os
from os.path import join as pjoin

# ---- Global config ----
SVDSS    = config["svdss_bin"]
HIFIASM  = config["hifiasm_bin"]
HIFIASM_NORMAL = (
    HIFIASM if not config["hifiasm"].get("classic", False)
    else config.get("hifiasm_normal_bin", HIFIASM)
)

REF        = config["reference"]
SECOND_REF = config.get("second_reference", "") or ""
UNITED_REF = " ".join(filter(None, [REF, SECOND_REF]))
THREADS    = config["threads"]

# ---- Output directories ----
ODIR         = config["outdir"]
HIFIASM_BASE = config["hifiasm_outdir"]

# ---- Sample names ----
NORMAL_READS = config["normal_reads"]
TUMOR_READS  = config["tumor_reads"]
NORMAL_SAMPLE_NAME = os.path.splitext(os.path.basename(NORMAL_READS))[0]
TUMOR_SAMPLE_NAME  = os.path.splitext(os.path.basename(TUMOR_READS))[0]

# ---- Hifiasm parameters ----
USE_CLASSIC      = config["hifiasm"].get("classic", False)
NORMAL_HET_COV   = config["hifiasm"].get("normal_het_cov", "unset")
TUMOR_HET_COV    = config["hifiasm"].get("tumor_het_cov", 4)
TUMOR_PURITY     = config["hifiasm"].get("tumor_purity", 0) or 0
TUMOR_CLONALITY  = config["hifiasm"].get("tumor_clonality", 1.0)
TUMOR_DISPERSION = config["hifiasm"].get("tumor_dispersion", 0.02)
TUMOR_SOMATIC_FNR = config["hifiasm"].get("tumor_somatic_fnr", 0.10)
HIFIASM_EXTRA    = config["hifiasm"].get("extra", "")

if USE_CLASSIC:
    HIFIASM_N_DIR = pjoin(HIFIASM_BASE, f"{NORMAL_SAMPLE_NAME}_classic")
else:
    HIFIASM_N_DIR = pjoin(HIFIASM_BASE, f"{NORMAL_SAMPLE_NAME}_het_{NORMAL_HET_COV}")

if TUMOR_PURITY > 0:
    HIFIASM_T_DIR = pjoin(
        HIFIASM_BASE,
        f"{TUMOR_SAMPLE_NAME}_nb_p{TUMOR_PURITY}_f{TUMOR_CLONALITY}_fnr{TUMOR_SOMATIC_FNR}",
    )
else:
    HIFIASM_T_DIR = pjoin(HIFIASM_BASE, f"{TUMOR_SAMPLE_NAME}_het_{TUMOR_HET_COV}")

# ---- Prebuilt inputs (skip upstream steps if provided) ----
PREBUILT_FMD        = config.get("prebuilt", {}).get("fmd_index", "") or ""
PREBUILT_RUTG_FA    = config.get("prebuilt", {}).get("rutg_fa", "") or ""
PREBUILT_NORMAL_EC  = config.get("prebuilt", {}).get("normal_ec_reads", "") or ""
PREBUILT_TUMOR_EC   = config.get("prebuilt", {}).get("tumor_ec_reads", "") or ""
PREBUILT_TUMOR_BAM  = config.get("prebuilt", {}).get("tumor_bam", "") or ""
PREBUILT_NORMAL_BAM = config.get("prebuilt", {}).get("normal_bam", "") or ""

# ---- Derived paths ----
NORMAL_PREFIX    = pjoin(HIFIASM_N_DIR, "normal")
NORMAL_RUTG_GFA  = NORMAL_PREFIX + ".bp.r_utg.gfa"
NORMAL_RUTG_FA   = PREBUILT_RUTG_FA   if PREBUILT_RUTG_FA   else pjoin(HIFIASM_N_DIR, "normal.r_utg.fa")
NORMAL_EC_READS  = PREBUILT_NORMAL_EC if PREBUILT_NORMAL_EC else NORMAL_PREFIX + ".ec.fa"

TUMOR_PREFIX    = pjoin(HIFIASM_T_DIR, "tumor")
TUMOR_EC_READS  = PREBUILT_TUMOR_EC  if PREBUILT_TUMOR_EC  else TUMOR_PREFIX + ".ec.fa"
TUMOR_BAM       = PREBUILT_TUMOR_BAM if PREBUILT_TUMOR_BAM else pjoin(HIFIASM_T_DIR, "tumor.all.bam")
NORMAL_BAM      = PREBUILT_NORMAL_BAM if PREBUILT_NORMAL_BAM else pjoin(HIFIASM_N_DIR, "normal.all.bam")
NORMAL_RUTG_BAM = pjoin(HIFIASM_N_DIR, "normal.r_utg.bam")

# Homopolymer-compressed (HPC) indexing/search. When enabled a separate set of
# indices/SFS is produced (".hpc"/".hpcN" suffix, N = cap) so HPC and non-HPC
# runs (and different caps) coexist. The --hpc/--hpc-cap flags are passed to
# both the index and search steps. hpc_cap caps each homopolymer run at N copies
# (1 = full collapse, minimap2-style; >1 preserves short runs). Index and search
# always use the same value (a single derived flag), so they cannot desync.
HPC_ENABLED = config.get("index", {}).get("hpc", False)
HPC_CAP     = int(config.get("index", {}).get("hpc_cap", 1))
_HPC_TOKEN  = "hpc" if HPC_CAP == 1 else f"hpc{HPC_CAP}"
HPC_SUFFIX  = f".{_HPC_TOKEN}" if HPC_ENABLED else ""
HPC_FLAG    = f"--hpc --hpc-cap {HPC_CAP}" if HPC_ENABLED else ""
HPC_TAG     = _HPC_TOKEN if HPC_ENABLED else "no_hpc"

# Index (two-phase)
INDEX_REF = config.get("index", {}).get("index_ref", "") or REF
INDEX_BASE_FMD = NORMAL_PREFIX + f".ec.base{HPC_SUFFIX}.fmd"
NORMAL_SFS     = NORMAL_PREFIX + f".ec{HPC_SUFFIX}.sfs"
MISSING_READS  = NORMAL_PREFIX + f".ec.missing{HPC_SUFFIX}.fa.gz"
FMD_INDEX      = PREBUILT_FMD if PREBUILT_FMD else pjoin(ODIR, "index", f"full{HPC_SUFFIX}.fmd")

# Search / Call
SFS_RAW   = pjoin(ODIR, "search", f"specifics.{HPC_TAG}.sfs")
SFS_DEDUP = pjoin(ODIR, "search", f"specifics.{HPC_TAG}.dedup.sfs")
CALLS_RAW = pjoin(ODIR, "call", "calls.unsorted.vcf")
CALLS_VCF = pjoin(ODIR, "call", "calls.vcf")
CLUSTERS      = pjoin(ODIR, "call", "calls.clusters")
CLIP_CLUSTERS = pjoin(ODIR, "call", "calls.clipped_clusters")
POA           = pjoin(ODIR, "call", "calls.poa")

# Postprocess
SFS_FINAL = SFS_DEDUP if config.get("postprocess", {}).get("dedup_sfs", True) else SFS_RAW

# Call options
SAVE_CLUSTERS = config["call"].get("save_clusters", True)
SAVE_POA      = config["call"].get("save_poa", False)
SAVE_CLIPPED_CLUSTERS = (
    config["call"].get("save_clipped_clusters", False)
    and config["call"].get("clipped", False)
)
USE_NORMAL_CONTIGS = config["call"].get("use_normal_contigs", False)

# Germline-filter source BAM. The filter (--normal-contigs-bam) counts how many
# normal entries carry a concordant indel; it is read-based, so it needs read
# depth to clear its min-read threshold. Normal EC *reads* ("reads", default)
# give that depth; phased *contigs* ("contigs") carry ~1 copy per haplotype and
# systematically under-filter germline events (empirically: 97 vs 209 events
# filtered on HG008). Use "reads" unless you specifically need the assembly.
GERMLINE_SOURCE = config["call"].get("germline_source", "reads")
if GERMLINE_SOURCE not in ("reads", "contigs"):
    raise ValueError("call.germline_source must be 'reads' or 'contigs'")
GERMLINE_BAM = NORMAL_RUTG_BAM if GERMLINE_SOURCE == "contigs" else NORMAL_BAM

# Haplotagging (HP). When enabled, the user MUST provide a haplotagged tumor BAM.
USE_HAPLOTAGS         = config["call"].get("use_haplotags", False)
TUMOR_HAPLOTAG_BAM_IN = config["call"].get("tumor_haplotag_bam", "") or ""

if USE_HAPLOTAGS and not TUMOR_HAPLOTAG_BAM_IN:
    raise WorkflowError(
        "call.use_haplotags is true but call.tumor_haplotag_bam is empty. "
        "Provide a path to a tumor BAM containing HP tags (e.g. produced by whatshap haplotag)."
    )

HP_TUMOR_TXT     = pjoin(ODIR, "haplotypes", "haplotypes_tumor.txt")
TAGGED_TUMOR_BAM = TUMOR_BAM.replace(".bam", ".htag.bam")
FINAL_CALL_BAM   = TAGGED_TUMOR_BAM if USE_HAPLOTAGS else TUMOR_BAM


# ============================================================
# Target rule
# ============================================================
def all_targets():
    targets = [CALLS_VCF]
    if config["alignment"].get("align_normal", False):
        targets.append(NORMAL_BAM)
    return targets


rule all:
    input:
        all_targets(),


# ============================================================
# Rule: hifiasm_normal
#   Full hifiasm assembly on normal reads.
#   Produces .bp.r_utg.gfa (contigs) and .ec.fa (error-corrected reads).
# ============================================================
if not PREBUILT_NORMAL_EC:
    rule hifiasm_normal:
        input:
            reads=NORMAL_READS,
        output:
            rutg_gfa=NORMAL_RUTG_GFA,
            ec_reads=NORMAL_PREFIX + ".ec.fa",
        params:
            prefix=NORMAL_PREFIX,
            het_cov_flag=(
                "" if USE_CLASSIC or NORMAL_HET_COV == "unset"
                else f"--het-cov {NORMAL_HET_COV}"
            ),
            extra=HIFIASM_EXTRA,
        threads: THREADS
        log:
            pjoin(HIFIASM_N_DIR, "logs", "hifiasm_normal.log"),
        benchmark:
            pjoin(HIFIASM_N_DIR, "benchmarks", "hifiasm_normal.txt")
        shell:
            """
            mkdir -p $(dirname {params.prefix})
            {HIFIASM_NORMAL} \
                -t {threads} \
                --write-ec \
                {params.het_cov_flag} \
                -o {params.prefix} \
                {params.extra} \
                {input.reads} \
                > {log} 2>&1
            """


# ============================================================
# Rule: gfa2fa
#   Convert r_utg GFA to FASTA by extracting S (segment) lines.
# ============================================================
rule gfa2fa:
    input:
        gfa=NORMAL_RUTG_GFA,
    output:
        fa=NORMAL_RUTG_FA,
    shell:
        r"""
        awk '/^S/{{print ">"$2; print $3}}' {input.gfa} > {output.fa}
        """


# ============================================================
# Rule: hifiasm_tumor
#   Error correction only (--bin-only) on tumor reads.
# ============================================================
if not PREBUILT_TUMOR_EC:
    rule hifiasm_tumor:
        input:
            reads=TUMOR_READS,
        output:
            ec_reads=TUMOR_EC_READS,
            ec_bin=TUMOR_PREFIX + ".ec.bin",
        params:
            prefix=TUMOR_PREFIX,
            ec_threshold_flags=(
                f"--tumor-purity {TUMOR_PURITY} "
                f"--clonality {TUMOR_CLONALITY} "
                f"--dispersion {TUMOR_DISPERSION} "
                f"--somatic-fnr {TUMOR_SOMATIC_FNR}"
            ) if TUMOR_PURITY > 0 else f"--het-cov {TUMOR_HET_COV}",
            extra=HIFIASM_EXTRA,
        threads: THREADS
        log:
            pjoin(HIFIASM_T_DIR, "logs", "hifiasm_tumor.log"),
        benchmark:
            pjoin(HIFIASM_T_DIR, "benchmarks", "hifiasm_tumor.txt")
        shell:
            """
            mkdir -p $(dirname {params.prefix})
            {HIFIASM} \
                -t {threads} \
                --write-ec \
                {params.ec_threshold_flags} \
                -o {params.prefix} \
                {params.extra} \
                --bin-only {input.reads} \
                > {log} 2>&1
            """


# ============================================================
# Rule: align_tumor
#   Align error-corrected tumor reads to reference with minimap2.
# ============================================================
if not PREBUILT_TUMOR_BAM:
    rule align_tumor:
        input:
            ref=REF,
            reads=TUMOR_EC_READS,
        output:
            bam=TUMOR_BAM,
            bai=TUMOR_BAM + ".bai",
        params:
            preset=config["alignment"].get("preset", "map-hifi"),
            extra=config["alignment"].get("extra", "--secondary=no --eqx --cs --MD"),
        threads: THREADS
        log:
            pjoin(HIFIASM_T_DIR, "logs", "align_tumor.log"),
        benchmark:
            pjoin(HIFIASM_T_DIR, "benchmarks", "align_tumor.txt")
        shell:
            """
            mkdir -p $(dirname {output.bam})
            minimap2 -ax {params.preset} \
                {params.extra} \
                -t {threads} \
                {input.ref} {input.reads} \
                2> {log} \
            | samtools sort -@ {threads} -m 2G -o {output.bam}
            samtools index {output.bam}
            """


# ============================================================
# Rule: align_normal (optional)
#   Align error-corrected normal reads to reference with minimap2.
# ============================================================
if not PREBUILT_NORMAL_BAM:
    rule align_normal:
        input:
            ref=REF,
            reads=NORMAL_EC_READS,
        output:
            bam=NORMAL_BAM,
            bai=NORMAL_BAM + ".bai",
        params:
            preset=config["alignment"].get("preset", "map-hifi"),
            extra=config["alignment"].get("extra", "--secondary=no --eqx --cs --MD"),
        threads: THREADS
        log:
            pjoin(HIFIASM_N_DIR, "logs", "align_normal.log"),
        benchmark:
            pjoin(HIFIASM_N_DIR, "benchmarks", "align_normal.txt")
        shell:
            """
            mkdir -p $(dirname {output.bam})
            minimap2 -ax {params.preset} \
                {params.extra} \
                -t {threads} \
                {input.ref} {input.reads} \
                2> {log} \
            | samtools sort -@ {threads} -m 2G -o {output.bam}
            samtools index {output.bam}
            """


# ============================================================
# Rule: index_base
#   FMD index from reference (+ optional second_reference) + r_utg contigs.
#   Used to search normal reads and find missing ones.
# ============================================================
if not PREBUILT_FMD:
    rule index_base:
        input:
            rutg=NORMAL_RUTG_FA,
        output:
            fmd=INDEX_BASE_FMD,
        params:
            ref=INDEX_REF,
            batch_size=config["index"].get("batch_size", "20G"),
            sais_threads=config["index"].get("sais_threads", 4),
            hpc=HPC_FLAG,
            extra=config["index"].get("extra", ""),
        threads: THREADS
        log:
            pjoin(HIFIASM_N_DIR, "logs", "index_base.log"),
        benchmark:
            pjoin(HIFIASM_N_DIR, "benchmarks", "index_base.txt")
        shell:
            """
            mkdir -p $(dirname {output.fmd})
            {SVDSS} index \
                -m {params.batch_size} \
                -t {threads} \
                -p {params.sais_threads} \
                -d \
                {params.hpc} \
                {params.extra} \
                {params.ref} {input.rutg} \
                -o {output.fmd} \
                2>&1 | tee {log}
            """


# ============================================================
# Rule: search_normal
#   Search normal EC reads against the base index (ref+rutg) to find
#   reads that produce SFS = reads missing from r_utg.
# ============================================================
if not PREBUILT_FMD:
    rule search_normal:
        input:
            fmd=INDEX_BASE_FMD,
            fastx=NORMAL_EC_READS,
        output:
            sfs=NORMAL_SFS,
        params:
            bsize=config["search"].get("bsize", 50000),
            hpc=HPC_FLAG,
            extra=config["search"].get("extra", ""),
        threads: THREADS
        log:
            pjoin(HIFIASM_N_DIR, "logs", "search_normal.log"),
        benchmark:
            pjoin(HIFIASM_N_DIR, "benchmarks", "search_normal.txt")
        shell:
            """
            mkdir -p $(dirname {output.sfs})
            {SVDSS} search \
                --index {input.fmd} \
                --fastx {input.fastx} \
                --bsize {params.bsize} \
                --threads {threads} \
                {params.hpc} \
                {params.extra} \
                > {output.sfs} \
                2> {log}
            """


# ============================================================
# Rule: extract_missing_reads
#   From the normal SFS, take unique read names (col1, skip *) then
#   pull those reads from normal.ec.fa into missing.fa.
# ============================================================
if not PREBUILT_FMD:
    rule extract_missing_reads:
        input:
            sfs=NORMAL_SFS,
            ec_reads=NORMAL_EC_READS,
        output:
            fa=MISSING_READS,
        log:
            pjoin(HIFIASM_N_DIR, "logs", "extract_missing_reads.log"),
        run:
            read_names = set()
            with open(input.sfs) as f:
                for line in f:
                    stripped = line.strip()
                    if not stripped or stripped.startswith("#"):
                        continue
                    cols = stripped.split("\t")
                    if cols[0] != "*":
                        read_names.add(cols[0])

            n_extracted = 0
            opener = gzip.open if input.ec_reads.endswith(".gz") else open
            with opener(input.ec_reads, "rt") as inf, gzip.open(output.fa, "wt") as outf:
                write_seq = False
                for line in inf:
                    if line.startswith(">"):
                        name = line[1:].strip().split()[0]
                        write_seq = name in read_names
                        if write_seq:
                            outf.write(line)
                            n_extracted += 1
                    elif write_seq:
                        outf.write(line)

            with open(log[0], "w") as logf:
                logf.write(f"Unique read names in SFS: {len(read_names)}\n")
                logf.write(f"Reads extracted to missing.fa: {n_extracted}\n")


# ============================================================
# Rule: index_full
#   Final FMD index = base index (ref [+ second_reference] + r_utg) with the
#   missing normal reads appended. Instead of re-indexing ref + r_utg + missing
#   from scratch, we load the base FMD via ropebwt3's `-i` (append) flag and
#   merge only missing.fa on top. `SVDSS index` forwards `-i` straight to
#   `ropebwt3 build` (see indexer.cpp / build.c), which restores the existing
#   index and merges new sequences into it. A BWT/FMD is canonical for the
#   multiset of sequences it contains, so appending yields an index that is
#   equivalent for search to a full rebuild, while skipping the (expensive)
#   re-indexing of the reference + r_utg. In HPC mode the base .fmd carries a
#   `.hpc` sidecar (written by index_base); the wrapper requires it before
#   appending in HPC mode and homopolymer-compresses missing.fa on the fly.
# ============================================================
if not PREBUILT_FMD:
    rule index_full:
        input:
            base_fmd=INDEX_BASE_FMD,
            missing=MISSING_READS,
        output:
            fmd=FMD_INDEX,
        params:
            batch_size=config["index"].get("batch_size", "20G"),
            sais_threads=config["index"].get("sais_threads", 4),
            hpc=HPC_FLAG,
            extra=config["index"].get("extra", ""),
        threads: THREADS
        log:
            pjoin(ODIR, "logs", "index_full.log"),
        benchmark:
            pjoin(ODIR, "benchmarks", "index_full.txt")
        shell:
            """
            mkdir -p $(dirname {output.fmd})
            {SVDSS} index \
                -m {params.batch_size} \
                -t {threads} \
                -p {params.sais_threads} \
                -d \
                -i {input.base_fmd} \
                {params.hpc} \
                {params.extra} \
                {input.missing} \
                -o {output.fmd} \
                2>&1 | tee {log}
            """


# ============================================================
# Rule: search
#   Search tumor EC reads against the full index for SFS.
# ============================================================
rule search:
    input:
        fmd=FMD_INDEX,
        fastx=TUMOR_EC_READS,
    output:
        sfs=SFS_RAW,
    params:
        bsize=config["search"].get("bsize", 50000),
        noputative="--noputative" if config["search"].get("noputative", False) else "",
        noassemble="--noassemble" if config["search"].get("noassemble", False) else "",
        hpc=HPC_FLAG,
        extra=config["search"].get("extra", ""),
    threads: THREADS
    log:
        pjoin(ODIR, "logs", "search.log"),
    benchmark:
        pjoin(ODIR, "benchmarks", "search.txt")
    shell:
        """
        mkdir -p $(dirname {output.sfs})
        {SVDSS} search \
            --index {input.fmd} \
            --fastx {input.fastx} \
            --bsize {params.bsize} \
            --threads {threads} \
            {params.noputative} \
            {params.noassemble} \
            {params.hpc} \
            {params.extra} \
            > {output.sfs} \
            2> {log}
        """


# ============================================================
# Rule: extract_haplotypes_tumor (optional, USE_HAPLOTAGS only)
#   Build a read_name <TAB> HP table from a user-provided haplotagged BAM.
# ============================================================
if USE_HAPLOTAGS:
    rule extract_haplotypes_tumor:
        input:
            TUMOR_HAPLOTAG_BAM_IN,
        output:
            HP_TUMOR_TXT,
        shell:
            r"""
            mkdir -p $(dirname {output})
            samtools view {input} | awk '{{for(i=12;i<=NF;i++) if($i ~ /^HP:i:/) {{print $1, substr($i, 6); next}}}}' > {output}
            """


# ============================================================
# Rule: dedup_trim_sfs
#   Remove duplicate SFS entries. If USE_HAPLOTAGS, write the HP value
#   (0/1/2) into column 4 (consumed by SVDSS as the SFS.htag field).
# ============================================================
rule dedup_trim_sfs:
    input:
        sfs=SFS_RAW,
        hp_tumor=[HP_TUMOR_TXT] if USE_HAPLOTAGS else [],
    output:
        sfs=SFS_DEDUP,
    params:
        max_length=config.get("postprocess", {}).get("max_sfs_length", 0),
        use_haplotags=USE_HAPLOTAGS,
    log:
        pjoin(ODIR, "logs", "dedup_sfs.log"),
    run:
        haplotypes = {}
        if params.use_haplotags and input.hp_tumor:
            with open(input.hp_tumor[0]) as hf:
                for line in hf:
                    if line.strip():
                        r, hp = line.split()
                        haplotypes[r] = hp

        seen = set()
        written_reads = set()
        current_read = ""
        n_in = 0
        n_out = 0
        with open(input.sfs) as inf, open(output.sfs, "w") as outf:
            for line in inf:
                stripped = line.rstrip("\n")
                if not stripped:
                    continue
                if stripped.startswith("#"):
                    outf.write(f"{stripped}\n")
                    continue
                n_in += 1
                cols = stripped.split("\t")
                if cols[0] != "*":
                    current_read = cols[0]

                sfs_key = (current_read, cols[1], cols[2])
                if sfs_key in seen:
                    continue
                if params.max_length and int(cols[2]) > params.max_length:
                    continue
                seen.add(sfs_key)

                if current_read not in written_reads:
                    cols[0] = current_read
                    written_reads.add(current_read)
                else:
                    cols[0] = "*"

                if params.use_haplotags:
                    hp = haplotypes.get(current_read, "0")
                    if len(cols) < 4:
                        cols.append(hp)
                    else:
                        cols[3] = hp

                outf.write("\t".join(cols) + "\n")
                n_out += 1
        with open(log[0], "w") as logf:
            logf.write(f"Input SFS entries: {n_in}\n")
            logf.write(f"Output SFS entries (dedup): {n_out}\n")
            logf.write(f"Removed duplicates: {n_in - n_out}\n")


# ============================================================
# Rule: tag_tumor_bam (optional, USE_HAPLOTAGS only)
#   Copy HP tags from the user-provided haplotagged BAM onto TUMOR_BAM
#   so the SVDSS call step can see haplotypes on the EC alignments.
# ============================================================
if USE_HAPLOTAGS:
    rule tag_tumor_bam:
        input:
            bam=TUMOR_BAM,
            tags=HP_TUMOR_TXT,
        output:
            bam=TAGGED_TUMOR_BAM,
            bai=TAGGED_TUMOR_BAM + ".bai",
        params:
            script=pjoin(workflow.basedir, "scripts", "tag_bam.py"),
        threads: 4
        shell:
            """
            python3 {params.script} {input.bam} {input.tags} {output.bam}
            samtools index {output.bam}
            """


# ============================================================
# Rule: align_normal_contigs (optional, germline_source == "contigs" only)
#   Align hifiasm normal r_utg contigs to reference. Used by SVDSS
#   call via --normal-contigs-bam as a germline filter when
#   call.germline_source is "contigs" (default is "reads", see align_normal).
# ============================================================
if USE_NORMAL_CONTIGS and GERMLINE_SOURCE == "contigs":
    rule align_normal_contigs:
        input:
            ref=REF,
            contigs=NORMAL_RUTG_FA,
        output:
            bam=NORMAL_RUTG_BAM,
            bai=NORMAL_RUTG_BAM + ".bai",
        params:
            extra=config["alignment"].get("extra", "--secondary=no --eqx --cs --MD"),
        threads: THREADS
        log:
            pjoin(HIFIASM_N_DIR, "logs", "align_normal_contigs.log"),
        benchmark:
            pjoin(HIFIASM_N_DIR, "benchmarks", "align_normal_contigs.txt")
        shell:
            """
            mkdir -p $(dirname {output.bam})
            minimap2 -ax asm10 \
                {params.extra} \
                -t {threads} \
                {input.ref} {input.contigs} \
                2> {log} \
            | samtools sort -@ {threads} -m 2G -o {output.bam}
            samtools index {output.bam}
            """


# ============================================================
# Rule: call
#   SVDSS call: cluster SFS, POA + realignment, emit SVs.
# ============================================================
rule call:
    input:
        fa=REF,
        bam=FINAL_CALL_BAM,
        sfs=SFS_FINAL,
        **({"normal_ctg_bam": GERMLINE_BAM} if USE_NORMAL_CONTIGS else {}),
    output:
        vcf=CALLS_RAW,
        **({"clusters": CLUSTERS} if SAVE_CLUSTERS else {}),
        **({"clip_clusters": CLIP_CLUSTERS} if SAVE_CLIPPED_CLUSTERS else {}),
        **({"poa": POA} if SAVE_POA else {}),
    params:
        min_cluster_weight=config["call"].get("min_cluster_weight", 2),
        min_sv_length=config["call"].get("min_sv_length", 25),
        min_mapq=config["call"].get("min_mapq", 20),
        max_cluster_dist=config["call"].get("max_cluster_dist", 0),
        noht="--noht" if config["call"].get("noht", False) else "",
        clipped="--clipped" if config["call"].get("clipped", False) else "",
        clusters_flag=("--clusters " + CLUSTERS) if SAVE_CLUSTERS else "",
        clipped_clusters_flag=("--clip-clusters " + CLIP_CLUSTERS) if SAVE_CLIPPED_CLUSTERS else "",
        poa_flag=("--poa " + POA) if SAVE_POA else "",
        normal_ctg_flag=("--normal-contigs-bam " + GERMLINE_BAM) if USE_NORMAL_CONTIGS else "",
        exclusion_bed=("--bed-exclusion " + config["call"]["exclusion_bed"]) if config["call"].get("exclusion_bed", "") else "",
        extra=config["call"].get("extra", ""),
    threads: THREADS
    log:
        pjoin(ODIR, "logs", "call.log"),
    benchmark:
        pjoin(ODIR, "benchmarks", "call.txt")
    shell:
        """
        mkdir -p $(dirname {output.vcf})
        {SVDSS} call \
            --reference {input.fa} \
            --bam {input.bam} \
            --sfs {input.sfs} \
            --threads {threads} \
            --min-cluster-weight {params.min_cluster_weight} \
            --min-sv-length {params.min_sv_length} \
            --min-mapq {params.min_mapq} \
            --max-cluster-dist {params.max_cluster_dist} \
            {params.noht} \
            {params.clipped} \
            {params.clusters_flag} \
            {params.clipped_clusters_flag} \
            {params.poa_flag} \
            {params.normal_ctg_flag} \
            {params.exclusion_bed} \
            {params.extra} \
            > {output.vcf} \
            2> {log}
        """


# ============================================================
# Rule: sort_vcf
#   Sort the final VCF with bcftools.
# ============================================================
rule sort_vcf:
    input:
        vcf=CALLS_RAW,
    output:
        vcf=CALLS_VCF,
    log:
        pjoin(ODIR, "logs", "sort_vcf.log"),
    shell:
        """
        bcftools sort {input.vcf} -o {output.vcf} 2> {log}
        """