"""Config defaults and packaged data files."""
import csv
import os

import pytest
from Bio import SeqIO

from squirrel.utils import initialising
from squirrel.utils.config import *

CLADES = ["cladei", "cladeia", "cladeib", "cladeii", "cladeiia", "cladeiib", "variola", "panclade"]


@pytest.fixture
def config(tmp_path):
    return initialising.setup_config_dict(str(tmp_path))


def test_config_defaults(config):
    assert config[KEY_SEQ_QC] is False
    assert config[KEY_MASK_PHYLO_FLAGS] is False
    assert config[KEY_ADDITIONAL_MASK] is None
    assert config[KEY_SEQUENCE_MASK] is None
    assert config[KEY_TRIM_END] == VALUE_TRIM_END


def test_global_datafiles_exist(config):
    initialising.get_global_datafiles(config)
    for key in [KEY_REPORT_TEMPLATE, KEY_BACKGROUND_FASTA, KEY_REFERENCE_PANEL, KEY_GRANTHAM_SCORES,
                KEY_ASSEMBLY_REFERENCES, KEY_ASSIGNMENT_REFERENCE, KEY_PLEARN_MODEL, KEY_PLEARN_HEADER]:
        assert os.path.exists(config[key]), (key, config[key])


@pytest.mark.parametrize("clade", CLADES)
def test_clade_datafiles_exist(config, clade):
    config[KEY_CLADE] = clade
    initialising.get_datafiles(config)
    for key in [KEY_REFERENCE_FASTA, KEY_TO_MASK, KEY_GENE_BOUNDARIES]:
        assert os.path.exists(config[key]), (clade, key, config[key])


@pytest.mark.parametrize("clade", CLADES)
def test_clade_mask_file_is_consistent_with_reference(config, clade):
    """The default mask is applied with Minimum/Maximum; Length must agree and fit in the reference."""
    config[KEY_CLADE] = clade
    initialising.get_datafiles(config)
    ref_len = len(SeqIO.read(config[KEY_REFERENCE_FASTA], "fasta"))
    with open(config[KEY_TO_MASK]) as f:
        for row in csv.DictReader(f):
            mn, mx, length = int(row["Minimum"]), int(row["Maximum"]), int(row["Length"])
            assert 1 <= mn <= mx <= ref_len, row
            assert length == mx - mn + 1, row


@pytest.mark.parametrize("clade", CLADES)
def test_trim_end_within_reference(config, clade):
    config[KEY_CLADE] = clade
    initialising.get_datafiles(config)
    ref_len = len(SeqIO.read(config[KEY_REFERENCE_FASTA], "fasta"))
    assert config[KEY_TRIM_END] <= ref_len


def test_invalid_clade_exits(config):
    config[KEY_CLADE] = "cladeiii"
    with pytest.raises(SystemExit):
        initialising.get_datafiles(config)


def test_outgroups_present_in_background(config):
    initialising.get_global_datafiles(config)
    ids = {r.id for r in SeqIO.parse(config[KEY_BACKGROUND_FASTA], "fasta")}
    for clade, outgroups in OUTGROUP_DICT.items():
        for og in outgroups:
            assert og in ids, (clade, og)
