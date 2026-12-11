nextflow.enable.types = true

process MERGE_MITO_CONSENSUS {

    //conda "${moduleDir}/environment.yml"

    input:
    record(
        consensus_fastas: Iterable<Path>,
        qc_files: Iterable<Path>
    )

    output:
    record(
        consensus_fasta: file("mito.consensus.fa"),
        qc: file("mito.qc.tsv")
    )

    script:
    def fasta_files = consensus_fastas.join(' ')
    def qc_files_list = qc_files.join(' ')

    """
    #!/usr/bin/env bash
    set -euo pipefail

    # Combine reference-aligned consensus sequences.
    cat ${fasta_files} > mito.consensus.fa

    # Combine QC tables, retaining one header.
    awk 'FNR == 1 && NR != 1 {next} {print}' \
        ${qc_files_list} \
        > mito.qc.tsv

    """
}