nextflow.enable.types = true

process CONSENSUS_MITO {
    tag "${sample}"
    conda "${moduleDir}/environment.yml"

    input:
    record(
        sample: String,
        original_cram: Path,
        original_crai: Path,
        shifted_cram: Path,
        shifted_crai: Path
    )

    record(
        mito_genome: Path,
        shifted_mito_genome: Path
    )

    output:
    record(
        sample: sample,
        consensus_fasta: file("${sample}.mito.fa"),
        qc: file("${sample}.mito.qc.tsv")
    )

    script:
    """
    #!/usr/bin/env bash
    set -euo pipefail

    # Generate original mitochondrial pileup.
    samtools mpileup \\
        -aa \\
        -A \\
        -B \\
        -x \\
        -q ${params.mito_minmq} \\
        -Q ${params.mito_minbq} \\
        -d ${params.mito_max_depth_per_sample} \\
        -f "${mito_genome}" \\
        "${original_cram}" \\
        > original.mpileup

    # Generate shifted mitochondrial pileup.
    samtools mpileup \\
        -aa \\
        -A \\
        -B \\
        -x \\
        -q ${params.mito_minmq} \\
        -Q ${params.mito_minbq} \\
        -d ${params.mito_max_depth_per_sample} \\
        -f "${shifted_mito_genome}" \\
        "${shifted_cram}" \\
        > shifted.mpileup

    # Generate consensus and QC.
    python3 "\$(command -v call_mito_consensus.py)" \\
        --sample "${sample}" \\
        --original-pileup original.mpileup \\
        --shifted-pileup shifted.mpileup \\
        --reference "${mito_genome}" \\
        --shifted-reference "${shifted_mito_genome}" \\
        --shift-bases ${params.mito_shift} \\
        --breakpoint-window ${params.mito_breakpoint_window} \\
        --min-depth ${params.mito_min_depth} \\
        --major-af ${params.mito_major_af} \\
        --mixed-min-af ${params.mito_het_af} \\
        --min-minor-depth ${params.mito_het_min_depth} \\
        --max-del-af ${params.mito_max_non_snv_af} \\
        --het-mode "${params.mito_het_mode}" \\
        --out-fasta "${sample}.mito.fa" \\
        --out-qc "${sample}.mito.qc.tsv"
    """
}