"""Applying the default, supplementary (--additional-mask) and sequence masks."""
import pytest

from conftest import write_fasta, read_fasta, write_csv
from squirrel.utils import masking

SEQ = "ACGTACGTAC" * 3  # 30 bp


# ---------------------------------------------------------------------------
# mask_sequence
# ---------------------------------------------------------------------------

def test_default_mask_uses_N():
    assert masking.mask_sequence("ACGTACGT", column_sites=[(1, 3)]) == "ANNTACGT"


def test_supplementary_mask_uses_question_mark():
    assert masking.mask_sequence("ACGTACGT", supplementary_sites=[(4, 5)]) == "ACGT?CGT"


def test_sequence_mask_uses_question_mark_and_is_one_based():
    assert masking.mask_sequence("ACGTACGT", sequence_sites={1, 8}) == "?CGTACG?"


def test_supplementary_overrides_default_where_they_overlap():
    out = masking.mask_sequence("ACGTACGT", column_sites=[(0, 4)], supplementary_sites=[(2, 3)])
    assert out == "NN?NACGT"


def test_masking_never_changes_sequence_length():
    out = masking.mask_sequence("ACGT", column_sites=[(2, 10)], supplementary_sites=[(3, 20)],
                                sequence_sites={0, 5, 100})
    assert out == "ACN?"


def test_no_masks_is_identity():
    assert masking.mask_sequence(SEQ) == SEQ


# ---------------------------------------------------------------------------
# reading mask files
# ---------------------------------------------------------------------------

def test_read_column_mask_converts_to_zero_based_half_open(tmp_path):
    f = write_csv(tmp_path / "m.csv", ["Minimum", "Maximum", "Length"], [[1, 3, 3], [10, 10, 1]])
    assert masking.read_column_mask(f) == [(0, 3), (9, 10)]


def test_read_column_mask_ignores_comment_lines(tmp_path):
    f = tmp_path / "m.csv"
    f.write_text("# a comment\nMinimum,Maximum\n5,6\n")
    assert masking.read_column_mask(str(f)) == [(4, 6)]


@pytest.fixture
def suggested_mask(tmp_path):
    """A suggested_mask.csv as squirrel -qc writes it, with every flag category."""
    return write_csv(
        tmp_path / "suggested_mask.csv",
        ["Name", "Minimum", "Maximum", "Length", "present_in", "note", "flag_type"],
        [
            [5, 5, 5, 1, "seq1", "clustered_snps", "alignment"],
            [10, 10, 10, 1, "seq1", "N_adjacent;gap_adjacent", "alignment"],
            [15, 15, 15, 1, "15T|Node2_seq1", "reversion", "phylogenetic"],
            [20, 20, 20, 1, "C20T|Node1_seq2", "convergent_snp", "phylogenetic"],
            [25, 25, 25, 1, "seq2;C25T|Node1_seq2", "N_adjacent;convergent_snp", "alignment;phylogenetic"],
        ])


def test_read_additional_mask_defaults_to_alignment_flags_only(suggested_mask):
    sites, skipped = masking.read_additional_mask(suggested_mask)
    assert sites == [(4, 5), (9, 10), (24, 25)]
    assert skipped == 2


def test_read_additional_mask_with_phylo_flags(suggested_mask):
    sites, skipped = masking.read_additional_mask(suggested_mask, include_phylo_flags=True)
    assert sites == [(4, 5), (9, 10), (14, 15), (19, 20), (24, 25)]
    assert skipped == 0


def test_read_additional_mask_old_format_uses_note(tmp_path):
    f = write_csv(tmp_path / "old.csv", ["Name", "Minimum", "Maximum", "Length", "present_in", "note"],
                  [[3, 3, 3, 1, "x", "reversion"], [4, 4, 4, 1, "x", "N_adjacent"]])
    assert masking.read_additional_mask(f) == ([(3, 4)], 1)
    assert masking.read_additional_mask(f, include_phylo_flags=True) == ([(2, 3), (3, 4)], 0)


def test_read_additional_mask_plain_ranges_always_masked(tmp_path):
    f = write_csv(tmp_path / "plain.csv", ["Minimum", "Maximum"], [[2, 4]])
    assert masking.read_additional_mask(f) == ([(1, 4)], 0)


def test_read_sequence_mask(tmp_path):
    f = write_csv(tmp_path / "s.csv", ["sequence", "site"], [["a", 1], ["a", 3], ["b", 2]])
    assert masking.read_sequence_mask(f) == {"a": {1, 3}, "b": {2}}


# ---------------------------------------------------------------------------
# mask_alignment (what msa.smk calls)
# ---------------------------------------------------------------------------

@pytest.fixture
def toy_alignment(tmp_path):
    return write_fasta(tmp_path / "aln.fasta", {"seq1": SEQ, "seq2": SEQ, "seq3": SEQ})


@pytest.fixture
def default_mask(tmp_path):
    return write_csv(tmp_path / "to_mask.csv",
                     ["Reference", "Name", "Type", "Minimum", "Maximum", "Length", "Direction"],
                     [["ref", "repeat", "misc_feature", 1, 2, 2, "none"]])


def test_mask_alignment_default_only(tmp_path, toy_alignment, default_mask):
    out = tmp_path / "out.fasta"
    summary = masking.mask_alignment(toy_alignment, str(out), mask_file=default_mask)
    seqs = read_fasta(out)
    assert summary["records"] == 3
    assert all(s.startswith("NN") and "?" not in s for s in seqs.values())


def test_mask_alignment_with_suggested_mask(tmp_path, toy_alignment, default_mask, suggested_mask):
    out = tmp_path / "out.fasta"
    summary = masking.mask_alignment(toy_alignment, str(out), mask_file=default_mask,
                                     additional_mask=suggested_mask)
    assert summary["supplementary_sites"] == 3
    assert summary["supplementary_skipped"] == 2
    for seq in read_fasta(out).values():
        assert len(seq) == len(SEQ)
        assert [i + 1 for i, c in enumerate(seq) if c == "?"] == [5, 10, 25]
        assert seq[14] == SEQ[14] and seq[19] == SEQ[19]  # phylo-only sites untouched


def test_mask_alignment_with_phylo_flags(tmp_path, toy_alignment, suggested_mask):
    out = tmp_path / "out.fasta"
    masking.mask_alignment(toy_alignment, str(out), additional_mask=suggested_mask,
                           include_phylo_flags=True)
    for seq in read_fasta(out).values():
        assert [i + 1 for i, c in enumerate(seq) if c == "?"] == [5, 10, 15, 20, 25]


def test_mask_alignment_sequence_mask_only_affects_named_sequence(tmp_path, toy_alignment):
    seq_mask = write_csv(tmp_path / "s.csv", ["sequence", "site"], [["seq2", 7]])
    out = tmp_path / "out.fasta"
    masking.mask_alignment(toy_alignment, str(out), sequence_mask=seq_mask)
    seqs = read_fasta(out)
    assert seqs["seq2"][6] == "?"
    assert seqs["seq1"] == SEQ and seqs["seq3"] == SEQ


@pytest.mark.parametrize("unset", [None, "None", ""])
def test_mask_alignment_treats_snakemake_none_as_unset(tmp_path, toy_alignment, unset):
    out = tmp_path / "out.fasta"
    summary = masking.mask_alignment(toy_alignment, str(out), mask_file=unset,
                                     additional_mask=unset, sequence_mask=unset)
    assert read_fasta(out) == read_fasta(toy_alignment)
    assert summary["supplementary_sites"] == 0


def test_mask_alignment_keeps_full_description(tmp_path):
    aln = write_fasta(tmp_path / "aln.fasta", [("seq1|human|2024 clade=cladei", SEQ)])
    out = tmp_path / "out.fasta"
    masking.mask_alignment(aln, str(out))
    assert out.read_text().startswith(">seq1|human|2024 clade=cladei\n")
