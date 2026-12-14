#!/usr/bin/env python3
"""
Shared definitions for the categories of sites flagged in QC mode (`-qc`),
used both when writing the suggested mask file and when applying a
supplementary mask (`--additional-mask`).
"""

# Character used to mask sites supplied via --additional-mask / --sequence-mask.
# Distinct from "N" so supplementary masking can be told apart from
# low-coverage Ns and the default repeat/ITR masking.
SUPPLEMENTARY_MASK_CHAR = "?"

FLAG_TYPE_ALIGNMENT = "alignment"
FLAG_TYPE_PHYLO = "phylogenetic"

ALIGNMENT_FLAGS = {"clustered_snps", "N_adjacent", "gap_adjacent"}
PHYLO_FLAGS = {"reversion", "convergent_snp"}


def get_flag_types(notes):
    """Return the set of flag categories for an iterable of note values."""
    flag_types = set()
    for note in notes:
        if note in ALIGNMENT_FLAGS:
            flag_types.add(FLAG_TYPE_ALIGNMENT)
        elif note in PHYLO_FLAGS:
            flag_types.add(FLAG_TYPE_PHYLO)
    return flag_types


def format_flag_types(flag_types):
    order = [FLAG_TYPE_ALIGNMENT, FLAG_TYPE_PHYLO]
    return ";".join([i for i in order if i in flag_types])


def row_should_be_masked(row, include_phylo_flags):
    """
    Decide whether a row of an additional mask file should be masked.

    Rows from a squirrel suggested mask file carry a `flag_type` column (or,
    for files from older versions, only a `note` column). By default only
    alignment-related flags are masked; phylogenetic flags (reversions,
    convergent SNPs) are only masked if include_phylo_flags is True.
    Rows with no category information (e.g. user-made mask files) are always masked.
    """
    flag_types = set()
    if row.get("flag_type"):
        flag_types = {i for i in row["flag_type"].split(";") if i}
    elif row.get("note"):
        flag_types = get_flag_types(row["note"].split(";"))

    if not flag_types:
        return True
    if FLAG_TYPE_ALIGNMENT in flag_types:
        return True
    if include_phylo_flags and FLAG_TYPE_PHYLO in flag_types:
        return True
    return False
