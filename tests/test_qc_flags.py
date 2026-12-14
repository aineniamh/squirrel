"""Flag categorisation used by the suggested mask file and --additional-mask."""
import pytest

from squirrel.utils import qc_flags
from squirrel.utils.qc_flags import (
    ALIGNMENT_FLAGS, PHYLO_FLAGS, FLAG_TYPE_ALIGNMENT, FLAG_TYPE_PHYLO,
    get_flag_types, format_flag_types, row_should_be_masked,
)


def test_mask_char_is_question_mark():
    assert qc_flags.SUPPLEMENTARY_MASK_CHAR == "?"


def test_flag_sets_are_disjoint():
    assert not ALIGNMENT_FLAGS & PHYLO_FLAGS


@pytest.mark.parametrize("note", ["clustered_snps", "N_adjacent", "gap_adjacent"])
def test_alignment_notes(note):
    assert get_flag_types([note]) == {FLAG_TYPE_ALIGNMENT}


@pytest.mark.parametrize("note", ["reversion", "convergent_snp"])
def test_phylo_notes(note):
    assert get_flag_types([note]) == {FLAG_TYPE_PHYLO}


def test_mixed_and_unknown_notes():
    assert get_flag_types(["reversion", "N_adjacent", "something_else"]) == {
        FLAG_TYPE_ALIGNMENT, FLAG_TYPE_PHYLO}
    assert get_flag_types(["something_else"]) == set()
    assert get_flag_types([]) == set()


def test_format_flag_types_has_stable_order():
    assert format_flag_types({FLAG_TYPE_PHYLO, FLAG_TYPE_ALIGNMENT}) == "alignment;phylogenetic"
    assert format_flag_types({FLAG_TYPE_PHYLO}) == "phylogenetic"
    assert format_flag_types(set()) == ""


@pytest.mark.parametrize("row,default,with_phylo", [
    # new-style suggested_mask.csv rows
    ({"flag_type": "alignment"}, True, True),
    ({"flag_type": "phylogenetic"}, False, True),
    ({"flag_type": "alignment;phylogenetic"}, True, True),
    # old-style rows with only a note column
    ({"note": "clustered_snps"}, True, True),
    ({"note": "reversion"}, False, True),
    ({"note": "convergent_snp;reversion"}, False, True),
    ({"note": "convergent_snp;gap_adjacent"}, True, True),
    # flag_type takes precedence over note
    ({"flag_type": "phylogenetic", "note": "N_adjacent"}, False, True),
    # user-made mask files with no category information: always masked
    ({}, True, True),
    ({"note": ""}, True, True),
    ({"note": "my repeat region"}, True, True),
    ({"flag_type": ""}, True, True),
])
def test_row_should_be_masked(row, default, with_phylo):
    row = {"Minimum": "1", "Maximum": "1", **row}
    assert row_should_be_masked(row, include_phylo_flags=False) is default
    assert row_should_be_masked(row, include_phylo_flags=True) is with_phylo
