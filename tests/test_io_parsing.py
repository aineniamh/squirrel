"""Command-line option handling and input validation (squirrel.utils.io_parsing)."""
import os

import pytest

from conftest import write_fasta, write_csv, read_fasta
from squirrel.utils import io_parsing as io
from squirrel.utils.config import *
from squirrel.utils.initialising import setup_config_dict


@pytest.fixture
def config(tmp_path):
    c = setup_config_dict(str(tmp_path))
    c[KEY_TEMPDIR] = str(tmp_path)
    return c


# ---------------------------------------------------------------------------
# mask file options
# ---------------------------------------------------------------------------

def test_find_additional_mask_file(tmp_path, config):
    write_csv(tmp_path / "m.csv", ["Minimum", "Maximum"], [[1, 2]])
    assert io.find_additional_mask_file(str(tmp_path), "m.csv", config) == str(tmp_path / "m.csv")


def test_find_additional_mask_file_accepts_suggested_mask(tmp_path, config):
    write_csv(tmp_path / "m.csv", ["Name", "Minimum", "Maximum", "Length", "present_in", "note", "flag_type"],
              [[5, 5, 5, 1, "s", "reversion", "phylogenetic"]])
    assert io.find_additional_mask_file(str(tmp_path), "m.csv", config)


@pytest.mark.parametrize("header,rows", [
    (["Minimum"], [[1]]),                       # missing Maximum
    (["Minimum", "Maximum"], [["a", 2]]),       # non-numeric
])
def test_find_additional_mask_file_invalid(tmp_path, config, header, rows):
    write_csv(tmp_path / "m.csv", header, rows)
    with pytest.raises(SystemExit):
        io.find_additional_mask_file(str(tmp_path), "m.csv", config)


def test_find_additional_mask_file_missing(tmp_path, config):
    with pytest.raises(SystemExit):
        io.find_additional_mask_file(str(tmp_path), "nope.csv", config)


def test_find_sequence_mask_file(tmp_path, config):
    write_csv(tmp_path / "s.csv", ["sequence", "site"], [["a", 3]])
    assert io.find_sequence_mask_file(str(tmp_path), "s.csv", config) == str(tmp_path / "s.csv")


@pytest.mark.parametrize("header,rows", [(["sequence"], [["a"]]), (["sequence", "site"], [["a", "x"]])])
def test_find_sequence_mask_file_invalid(tmp_path, config, header, rows):
    write_csv(tmp_path / "s.csv", header, rows)
    with pytest.raises(SystemExit):
        io.find_sequence_mask_file(str(tmp_path), "s.csv", config)


def test_pipeline_options_defaults(tmp_path, config):
    io.pipeline_options(False, False, None, None, False, False, False, "cladeii", str(tmp_path), config)
    assert config[KEY_NO_MASK] is False
    assert config[KEY_MASK_PHYLO_FLAGS] is False
    assert config[KEY_ADDITIONAL_MASK] is None
    assert config[KEY_TRIM_END] == VALUE_TRIM_END


def test_pipeline_options_mask_phylo_flags(tmp_path, config):
    write_csv(tmp_path / "m.csv", ["Minimum", "Maximum"], [[1, 2]])
    io.pipeline_options(False, False, "m.csv", None, True, False, False, "cladeii", str(tmp_path), config)
    assert config[KEY_MASK_PHYLO_FLAGS] is True
    assert config[KEY_ADDITIONAL_MASK] == str(tmp_path / "m.csv")


@pytest.mark.parametrize("clade,trim_end", [
    ("cladeii", 197209), ("cladeiib", 197209), ("cladei", 196858), ("cladeia", 196858), ("variola", 185578)])
def test_pipeline_options_no_itr_mask(tmp_path, config, clade, trim_end):
    io.pipeline_options(False, True, None, None, False, False, False, clade, str(tmp_path), config)
    assert config[KEY_TRIM_END] == trim_end


# ---------------------------------------------------------------------------
# input fasta checks
# ---------------------------------------------------------------------------

def test_qc_fasta_file_ok(tmp_path):
    io.qc_fasta_file(write_fasta(tmp_path / "in.fasta", {"a|human|2024": "ACGT", "b": "NNNN"}))


@pytest.mark.parametrize("bad_id", ["a,b", "a;b", "a(b)", "a:b", "a'b", "a[b]"])
def test_qc_fasta_file_rejects_special_characters(tmp_path, bad_id):
    with pytest.raises(SystemExit):
        io.qc_fasta_file(write_fasta(tmp_path / "in.fasta", {bad_id: "ACGT"}))


def test_qc_fasta_file_rejects_all_N(tmp_path):
    with pytest.raises(SystemExit):
        io.qc_fasta_file(write_fasta(tmp_path / "in.fasta", {"a": "NNNN", "b": "NN"}))


def test_find_exclude_file(tmp_path, config):
    fasta = write_fasta(tmp_path / "in.fasta", {"keep": "ACGT", "drop": "ACGT", "drop2": "ACGT"})
    write_csv(tmp_path / "ex.csv", ["name", "note"], [["drop", ""], ["drop2", ""]])
    new = io.find_exclude_file(str(tmp_path), fasta, "ex.csv", config)
    assert list(read_fasta(new)) == ["keep"]


def test_find_exclude_file_needs_name_column(tmp_path, config):
    fasta = write_fasta(tmp_path / "in.fasta", {"a": "ACGT"})
    write_csv(tmp_path / "ex.csv", ["id"], [["a"]])
    with pytest.raises(SystemExit):
        io.find_exclude_file(str(tmp_path), fasta, "ex.csv", config)


def test_find_query_file(tmp_path):
    write_fasta(tmp_path / "in.fasta", {"a": "ACGT"})
    assert io.find_query_file(str(tmp_path), str(tmp_path), ["in.fasta"]) == str(tmp_path / "in.fasta")
    with pytest.raises(SystemExit):
        io.find_query_file(str(tmp_path), str(tmp_path), ["a.fasta", "b.fasta"])


# ---------------------------------------------------------------------------
# output naming, threads, clade
# ---------------------------------------------------------------------------

@pytest.mark.parametrize("outfile,query,stem", [
    (None, ["in.fasta"], "in"),
    (None, ["my.seqs.fasta"], "my.seqs"),
    ("out.aln.fasta", ["in.fasta"], "out.aln"),
    ("result", ["in.fasta"], "result"),
])
def test_set_up_outfile_stem(tmp_path, outfile, query, stem):
    (tmp_path / query[0]).write_text(">a\nACGT\n")
    got_stem, outdir = io.set_up_outfile_stem(outfile, str(tmp_path), query, str(tmp_path))
    assert got_stem == stem
    assert outdir == str(tmp_path)


def test_set_up_outfile_stem_with_directory(tmp_path):
    stem, outdir = io.set_up_outfile_stem("sub/out.fasta", str(tmp_path), ["in.fasta"], str(tmp_path))
    assert stem == "out"
    assert outdir == str(tmp_path / "sub") and os.path.isdir(outdir)


def test_set_up_threads(config):
    io.set_up_threads(4, config)
    assert config[KEY_THREADS] == 4 and config[KEY_PHYLO_THREADS] == 4
    with pytest.raises(SystemExit):
        io.set_up_threads("many", config)


@pytest.mark.parametrize("clade", VALUE_VALID_CLADES)
def test_set_up_clade_valid(config, clade):
    io.set_up_clade(clade, config)
    assert config[KEY_CLADE] == clade
    assert config.get(KEY_SPLIT_CLADE, False) == (clade == "split")


def test_set_up_clade_invalid(config):
    with pytest.raises(SystemExit):
        io.set_up_clade("cladeiii", config)


@pytest.mark.parametrize("style,justify,ok", [
    ("circle", "left", True), ("square", "right", True), ("triangle", None, False), (None, "centre", False)])
def test_parse_tf_options(tmp_path, config, style, justify, ok):
    args = (False, None, None, None, None, style, justify, str(tmp_path), config)
    if ok:
        io.parse_tf_options(*args)
        assert config[KEY_POINT_STYLE] == style
    else:
        with pytest.raises(SystemExit):
            io.parse_tf_options(*args)


def test_parse_tf_options_tree_figure_only_needs_files(tmp_path, config):
    with pytest.raises(SystemExit):
        io.parse_tf_options(True, None, None, None, None, None, None, str(tmp_path), config)


# ---------------------------------------------------------------------------
# phylo options and background
# ---------------------------------------------------------------------------

def test_phylo_options_outgroups(tmp_path, config):
    fasta = write_fasta(tmp_path / "in.fasta", {"a": "ACGT", "og1": "ACGT", "og2": "ACGT"})
    out = io.phylo_options(True, False, "og1,og2", False, False, fasta, "cladeii", config)
    assert out == fasta
    assert config[KEY_RUN_PHYLO] is True
    assert config[KEY_OUTGROUPS] == ["og1", "og2"]


def test_phylo_options_apobec3_implies_phylo(tmp_path, config):
    fasta = write_fasta(tmp_path / "in.fasta", {"a": "ACGT", "og1": "ACGT"})
    io.phylo_options(False, True, "og1", False, False, fasta, "cladeii", config)
    assert config[KEY_RUN_PHYLO] is True and config[KEY_RUN_APOBEC3_PHYLO] is True


def test_phylo_options_outgroup_missing_from_input(tmp_path, config):
    fasta = write_fasta(tmp_path / "in.fasta", {"a": "ACGT"})
    with pytest.raises(SystemExit):
        io.phylo_options(True, False, "og1", False, False, fasta, "cladeii", config)


def test_phylo_options_binary_mask_needs_apobec3(tmp_path, config):
    fasta = write_fasta(tmp_path / "in.fasta", {"a": "ACGT"})
    with pytest.raises(SystemExit):
        io.phylo_options(True, False, "og1", False, True, fasta, "cladeii", config)


@pytest.fixture
def toy_background(tmp_path):
    return write_fasta(tmp_path / "bg.fasta", [
        ("og1 clade=cladeiib", "AAAA"),
        ("i1 clade=cladeia", "CCCC"),
        ("i2 clade=cladeib", "CCCA"),
        ("ii1 clade=cladeiib", "GGGG"),
        ("var1 clade=variola", "TTTT"),
    ])


@pytest.mark.parametrize("clade,expected", [
    ("cladei", {"og1", "i1", "i2", "q1"}),
    ("cladeia", {"og1", "i1", "q1"}),
    ("cladeii", {"og1", "ii1", "q1"}),
    ("variola", {"og1", "var1", "q1"}),
])
def test_add_background_to_input(tmp_path, config, toy_background, clade, expected):
    fasta = write_fasta(tmp_path / "in.fasta", {"q1": "ACGT"})
    config[KEY_OUTGROUPS] = ["og1"]
    out = io.add_background_to_input(fasta, toy_background, clade, config)
    assert set(read_fasta(out)) == expected


def test_add_background_rejects_duplicate_names(tmp_path, config, toy_background):
    fasta = write_fasta(tmp_path / "in.fasta", {"i1": "ACGT"})
    config[KEY_OUTGROUPS] = ["og1"]
    with pytest.raises(SystemExit):
        io.add_background_to_input(fasta, toy_background, "cladei", config)


def test_add_outgroup_to_input_does_not_duplicate(tmp_path, config, toy_background):
    fasta = write_fasta(tmp_path / "in.fasta", {"q1": "ACGT", "og1": "AAAA"})
    config[KEY_OUTGROUPS] = ["og1"]
    out = io.add_outgroup_to_input(fasta, toy_background, False, "cladeii", config)
    from Bio import SeqIO
    assert [r.id for r in SeqIO.parse(out, "fasta")] == ["q1", "og1"]
