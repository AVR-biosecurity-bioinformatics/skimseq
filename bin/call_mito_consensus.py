#!/usr/bin/env python3

import argparse
import csv
import statistics
from collections import Counter

from pyfaidx import Fasta


BASES = "ACGT"

IUPAC = {
    frozenset("AG"): "R",
    frozenset("CT"): "Y",
    frozenset("GC"): "S",
    frozenset("AT"): "W",
    frozenset("GT"): "K",
    frozenset("AC"): "M",
}


def parse_args():
    p = argparse.ArgumentParser(
        description="Call mitochondrial consensus from samtools mpileup."
    )

    p.add_argument("--sample", required=True)

    p.add_argument("--original-pileup", required=True)
    p.add_argument("--shifted-pileup", required=True)

    p.add_argument("--reference", required=True)
    p.add_argument("--shifted-reference", required=True)

    p.add_argument("--shift-bases", type=int, required=True)
    p.add_argument("--breakpoint-window", type=int, default=500)

    p.add_argument("--min-depth", type=int, default=20)
    p.add_argument("--major-af", type=float, default=0.80)
    p.add_argument("--mixed-min-af", type=float, default=0.20)
    p.add_argument("--min-minor-depth", type=int, default=5)
    p.add_argument("--max-del-af", type=float, default=0.20)

    p.add_argument(
        "--het-mode",
        choices=("N", "iupac"),
        default="N",
    )

    p.add_argument("--out-fasta", required=True)
    p.add_argument("--out-qc", required=True)

    return p.parse_args()


def read_reference(path):
    """Read a single-record mitochondrial FASTA."""

    fa = Fasta(
        path,
        as_raw=True,
        sequence_always_upper=True,
    )

    try:
        contigs = list(fa.keys())

        if len(contigs) != 1:
            raise ValueError(
                f"Expected one FASTA record in {path}, "
                f"found {len(contigs)}: {contigs}"
            )

        contig = contigs[0]
        sequence = str(fa[contig]).upper()

    finally:
        fa.close()

    if not sequence:
        raise ValueError(f"Empty mitochondrial reference: {path}")

    return contig, sequence


def get_rotation(reference, shifted_reference, shift_bases):
    """
    Determine the zero-based circular rotation.

    The shifted reference must be an exact circular rotation
    of the original reference.

    --shift-bases is interpreted using seqkit restart semantics:
    the 1-based position becoming the first shifted base.
    """

    length = len(reference)

    if len(shifted_reference) != length:
        raise ValueError(
            "Original and shifted references have different lengths"
        )

    if not 1 <= shift_bases <= length:
        raise ValueError(
            f"--shift-bases must be between 1 and {length}"
        )

    # seqkit restart -i N starts at original position N.
    shift = shift_bases - 1

    expected = reference[shift:] + reference[:shift]

    if shifted_reference != expected:
        # Diagnose whether a different rotation was used.
        detected = (reference + reference).find(shifted_reference)

        if 0 <= detected < length:
            raise ValueError(
                f"Shifted reference starts at original position "
                f"{detected + 1}, but --shift-bases is "
                f"{shift_bases}"
            )

        raise ValueError(
            "Shifted reference is not a circular rotation "
            "of the original reference"
        )

    return shift


def shifted_to_original_pos(pos, shift, length):
    """Convert shifted 1-based coordinates to original coordinates."""

    return ((pos + shift - 1) % length) + 1


def is_breakpoint_pos(pos, length, window):
    return window > 0 and (
        pos <= window or pos > length - window
    )


def parse_pileup_bases(bases, ref):
    """
    Parse the samtools mpileup read-bases column.

    Count:
        A/C/G/T: aligned nucleotide observations
        deletions: reads spanning a reference deletion

    Indel annotations are skipped because their sequences
    are not nucleotide observations at the current position.

    Reference skips and ambiguous nucleotides are excluded.
    """

    counts = dict.fromkeys(BASES, 0)
    deletions = 0

    i = 0

    while i < len(bases):
        char = bases[i]

        # Read start and following mapping-quality character.
        if char == "^":
            if i + 1 >= len(bases):
                raise ValueError("Truncated read-start marker")

            i += 2
            continue

        # Read end.
        if char == "$":
            i += 1
            continue

        # Insertion or deletion annotation.
        if char in "+-":
            i += 1
            start = i

            while i < len(bases) and bases[i].isdigit():
                i += 1

            if start == i:
                raise ValueError("Invalid indel annotation")

            length = int(bases[start:i])

            if i + length > len(bases):
                raise ValueError("Truncated indel sequence")

            i += length
            continue

        # Reference match.
        if char in ".,":
            if ref in counts:
                counts[ref] += 1

        # Nucleotide mismatch.
        elif char.upper() in counts:
            counts[char.upper()] += 1

        # Read spans a deletion.
        elif char in "*#":
            deletions += 1

        # Reference skip or ambiguous nucleotide.
        elif char in "<>Nn":
            pass

        else:
            raise ValueError(
                f"Unexpected pileup character: {char!r}"
            )

        i += 1

    return counts, deletions


def iter_mpileup(path, contig, reference):
    """
    Stream position-sorted samtools mpileup output.

    Expected columns:
        chrom, pos, ref, depth, bases, qualities

    Missing positions are handled by the consensus loop.
    """

    previous_pos = 0
    length = len(reference)

    with open(path) as handle:
        for line_number, line in enumerate(handle, 1):
            if not line.strip():
                continue

            fields = line.rstrip("\r\n").split("\t")

            if len(fields) != 6:
                raise ValueError(
                    f"{path}:{line_number}: expected 6 columns, "
                    f"found {len(fields)}"
                )

            chrom = fields[0]
            pos = int(fields[1])
            ref = fields[2].upper()
            depth = int(fields[3])

            if chrom != contig:
                raise ValueError(
                    f"{path}:{line_number}: unexpected contig "
                    f"{chrom!r}, expected {contig!r}"
                )

            if not 1 <= pos <= length:
                raise ValueError(
                    f"{path}:{line_number}: position {pos} "
                    f"outside reference length {length}"
                )

            if pos <= previous_pos:
                raise ValueError(
                    f"{path}:{line_number}: unsorted or "
                    f"duplicate position {pos}"
                )

            if depth < 0:
                raise ValueError(
                    f"{path}:{line_number}: negative depth"
                )

            if ref != reference[pos - 1]:
                raise ValueError(
                    f"{path}:{line_number}: reference mismatch "
                    f"at position {pos}: "
                    f"pileup={ref}, FASTA={reference[pos - 1]}"
                )

            previous_pos = pos

            counts, deletions = parse_pileup_bases(
                fields[4],
                ref,
            )

            yield pos, counts, deletions


def call_consensus(counts, deletions, args):
    """Call a nucleotide or ambiguity code using read counts."""

    snv_depth = sum(counts.values())
    total_depth = snv_depth + deletions

    ranked = sorted(
        counts.items(),
        key=lambda x: (-x[1], x[0]),
    )

    major_base, major_count = ranked[0]
    second_base, second_count = ranked[1]

    major_af = (
        major_count / snv_depth
        if snv_depth else 0.0
    )

    second_af = (
        second_count / snv_depth
        if snv_depth else 0.0
    )

    del_af = (
        deletions / total_depth
        if total_depth else 0.0
    )

    mixed = (
        second_count >= args.min_minor_depth
        and second_af >= args.mixed_min_af
    )

    if snv_depth < args.min_depth:
        call = "N"
        filt = "LOW_DEPTH"

    elif del_af > args.max_del_af:
        call = "N"
        filt = "DELETION_EVIDENCE"

    elif major_af >= args.major_af:
        call = major_base
        filt = "PASS"

    elif args.het_mode == "iupac" and mixed:
        call = IUPAC.get(
            frozenset((major_base, second_base)),
            "N",
        )
        filt = "MIXED_IUPAC"

    else:
        call = "N"
        filt = "LOW_MAJOR_AF"

    return {
        "call": call,
        "filter": filt,
        "snv_depth": snv_depth,
        "total_depth": total_depth,
        "del_af": del_af,
        "mixed": mixed,
    }


def wrap_fasta(sequence, width=80):
    return "\n".join(
        sequence[i:i + width]
        for i in range(0, len(sequence), width)
    )


QC_FIELDS = [
    "sample_id",
    "mito_length",
    "mean_total_depth",
    "median_total_depth",
    "mean_snv_depth",
    "median_snv_depth",
    "covered_bases",
    "covered_fraction",
    "pass_bases",
    "n_bases",
    "n_fraction",
    "low_depth_sites",
    "low_major_af_sites",
    "mixed_iupac_sites",
    "mixed_sites",
    "deletion_evidence_sites",
    "any_deletion_evidence_sites",
    "non_reference_bases",
    "shifted_source_bases",
]


def main():
    args = parse_args()

    # Read references.
    contig, reference = read_reference(args.reference)

    shifted_contig, shifted_reference = read_reference(
        args.shifted_reference
    )

    length = len(reference)

    # Validate parameters.
    if not 0 <= args.breakpoint_window <= length:
        raise ValueError(
            "--breakpoint-window must be between 0 "
            "and mitochondrial length"
        )

    if args.min_depth < 0 or args.min_minor_depth < 0:
        raise ValueError(
            "Depth thresholds must be non-negative"
        )

    for name in ("major_af", "mixed_min_af", "max_del_af"):
        value = getattr(args, name)

        if not 0 <= value <= 1:
            raise ValueError(
                f"--{name.replace('_', '-')} must be between 0 and 1"
            )

    # Validate rotation and obtain zero-based offset.
    shift = get_rotation(
        reference,
        shifted_reference,
        args.shift_bases,
    )

    # Retain shifted observations only near the breakpoint.
    shifted = {}

    for pos, counts, deletions in iter_mpileup(
        args.shifted_pileup,
        shifted_contig,
        shifted_reference,
    ):
        original_pos = shifted_to_original_pos(
            pos,
            shift,
            length,
        )

        if is_breakpoint_pos(
            original_pos,
            length,
            args.breakpoint_window,
        ):
            shifted[original_pos] = (
                counts,
                deletions,
            )

    # Stream original pileup.
    original = iter_mpileup(
        args.original_pileup,
        contig,
        reference,
    )

    current = next(original, None)

    consensus = []
    total_depths = []
    snv_depths = []

    filters = Counter()

    mixed_sites = 0
    deletion_sites = 0
    shifted_bases = 0
    non_reference_bases = 0

    # Call each original-reference position.
    for pos in range(1, length + 1):
        ref_base = reference[pos - 1]

        counts = dict.fromkeys(BASES, 0)
        deletions = 0

        source = "missing"

        # Original-reference observation.
        if current is not None and current[0] == pos:
            counts = current[1]
            deletions = current[2]

            source = "original"
            current = next(original, None)

        # Prefer shifted observations around the breakpoint.
        if pos in shifted:
            counts, deletions = shifted.pop(pos)
            source = "shifted"

        result = call_consensus(
            counts,
            deletions,
            args,
        )

        call = result["call"]

        consensus.append(call)
        total_depths.append(result["total_depth"])
        snv_depths.append(result["snv_depth"])

        filters[result["filter"]] += 1

        if result["mixed"]:
            mixed_sites += 1

        if deletions > 0:
            deletion_sites += 1

        if source == "shifted":
            shifted_bases += 1

        if call in BASES and call != ref_base:
            non_reference_bases += 1

    # Ensure original pileup was fully consumed.
    if current is not None:
        raise ValueError(
            f"Unexpected original position {current[0]} "
            f"beyond mitochondrial length {length}"
        )

    for record in original:
        raise ValueError(
            f"Unexpected extra original position {record[0]}"
        )

    sequence = "".join(consensus)

    if len(sequence) != length:
        raise ValueError(
            f"Consensus length mismatch: "
            f"expected {length}, found {len(sequence)}"
        )

    # Write FASTA.
    with open(args.out_fasta, "w") as handle:
        handle.write(
            f">{args.sample} {contig}:1-{length}\n"
        )

        handle.write(
            wrap_fasta(sequence) + "\n"
        )

    # Calculate QC.
    n_bases = sequence.count("N")

    covered_bases = sum(
        depth >= args.min_depth
        for depth in snv_depths
    )

    qc = {
        "sample_id": args.sample,
        "mito_length": length,
        "mean_total_depth": f"{statistics.mean(total_depths):.3f}",
        "median_total_depth": f"{statistics.median(total_depths):.3f}",
        "mean_snv_depth": f"{statistics.mean(snv_depths):.3f}",
        "median_snv_depth": f"{statistics.median(snv_depths):.3f}",
        "covered_bases": covered_bases,
        "covered_fraction": f"{covered_bases / length:.6f}",
        "pass_bases": filters["PASS"],
        "n_bases": n_bases,
        "n_fraction": f"{n_bases / length:.6f}",
        "low_depth_sites": filters["LOW_DEPTH"],
        "low_major_af_sites": filters["LOW_MAJOR_AF"],
        "mixed_iupac_sites": filters["MIXED_IUPAC"],
        "mixed_sites": mixed_sites,
        "deletion_evidence_sites": filters["DELETION_EVIDENCE"],
        "any_deletion_evidence_sites": deletion_sites,
        "non_reference_bases": non_reference_bases,
        "shifted_source_bases": shifted_bases,
    }

    # Write QC.
    with open(args.out_qc, "w", newline="") as handle:
        writer = csv.DictWriter(
            handle,
            delimiter="\t",
            fieldnames=QC_FIELDS,
        )

        writer.writeheader()
        writer.writerow(qc)


if __name__ == "__main__":
    main()