#!/usr/bin/env python3
"""
Masking of aligned sequences: the default (repeat region/ITR) column mask,
the supplementary column mask (`--additional-mask`) and the per-sequence
mask (`--sequence-mask`).

Default mask sites are written as "N"; supplementary and sequence-specific
mask sites are written as SUPPLEMENTARY_MASK_CHAR ("?").
"""
import collections
import csv

from Bio import SeqIO

from squirrel.utils.qc_flags import row_should_be_masked, SUPPLEMENTARY_MASK_CHAR

DEFAULT_MASK_CHAR = "N"


def _is_set(value):
    # snakemake passes unset config values through as the string 'None'
    return value not in [None, "None", ""]


def _uncommented(handle):
    return filter(lambda row: row[0] != '#', handle)


def read_column_mask(mask_file):
    """
    Reads a mask csv with 1-based inclusive `Minimum` and `Maximum` columns.
    Returns a list of 0-based half-open (start, end) tuples.
    """
    sites = []
    with open(mask_file, "r") as f:
        reader = csv.DictReader(_uncommented(f))
        for row in reader:
            start = int(row["Minimum"]) - 1
            end = int(row["Maximum"])
            sites.append((start, end))
    return sites


def read_additional_mask(mask_file, include_phylo_flags=False):
    """
    Reads a supplementary mask csv (e.g. a squirrel suggested_mask.csv).
    Rows flagged only for phylogenetic reasons are skipped unless
    include_phylo_flags is True (see qc_flags.row_should_be_masked).
    Returns (list of 0-based half-open (start, end) tuples, number of rows skipped).
    """
    sites = []
    skipped = 0
    with open(mask_file, "r") as f:
        reader = csv.DictReader(_uncommented(f))
        for row in reader:
            if not row_should_be_masked(row, include_phylo_flags):
                skipped += 1
                continue
            start = int(row["Minimum"]) - 1
            end = int(row["Maximum"])
            sites.append((start, end))
    return sites, skipped


def read_sequence_mask(mask_file):
    """
    Reads a per-sequence mask csv with `sequence` and 1-based `site` columns.
    Returns a dict of sequence id -> set of 1-based sites.
    """
    mask_seqs = collections.defaultdict(set)
    with open(mask_file, "r") as f:
        reader = csv.DictReader(_uncommented(f))
        for row in reader:
            mask_seqs[row["sequence"]].add(int(row["site"]))
    return mask_seqs


def mask_sequence(seq, column_sites=(), supplementary_sites=(), sequence_sites=()):
    """
    Masks a single aligned sequence string. Supplementary and sequence-specific
    masks are applied after (and so take precedence over) the default mask.
    """
    seq = list(seq)
    for start, end in column_sites:
        seq[start:end] = DEFAULT_MASK_CHAR * len(seq[start:end])
    for start, end in supplementary_sites:
        seq[start:end] = SUPPLEMENTARY_MASK_CHAR * len(seq[start:end])
    for site in sequence_sites:
        if 0 < site <= len(seq):
            seq[site - 1] = SUPPLEMENTARY_MASK_CHAR
    return "".join(seq)


def mask_alignment(input_fasta, output_fasta, mask_file=None, additional_mask=None,
                   sequence_mask=None, include_phylo_flags=False):
    """
    Applies all masks to an alignment and writes the result.
    Returns a dict summarising what was done.
    """
    column_sites = read_column_mask(mask_file) if _is_set(mask_file) else []

    supplementary_sites = []
    skipped = 0
    if _is_set(additional_mask):
        supplementary_sites, skipped = read_additional_mask(additional_mask, include_phylo_flags)

    mask_seqs = read_sequence_mask(sequence_mask) if _is_set(sequence_mask) else {}

    records = 0
    with open(output_fasta, "w") as fw:
        for record in SeqIO.parse(input_fasta, "fasta"):
            records += 1
            new_seq = mask_sequence(str(record.seq), column_sites, supplementary_sites,
                                    mask_seqs.get(record.id, ()))
            fw.write(f">{record.description}\n{new_seq}\n")

    return {
        "records": records,
        "column_sites": len(column_sites),
        "supplementary_sites": len(supplementary_sites),
        "supplementary_skipped": skipped,
        "sequence_masked": len(mask_seqs),
    }
