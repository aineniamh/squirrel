"""
End-to-end runs of the squirrel CLI on the example sequences in test/.

These need the external tools (minimap2, gofasta, and for phylo runs iqtree
and jclusterfunk) and are skipped when they are not installed.
Run only these with `pytest -m integration`, or skip them with
`pytest -m "not integration"`; the slow phylo runs are also marked `slow`.
"""
import csv
import os

import pytest
from Bio import SeqIO

from conftest import (EXAMPLE_DIR, DATA_DIR, read_fasta, read_csv, write_csv, run_squirrel,
                      requires_alignment_tools, requires_phylo_tools)

pytestmark = pytest.mark.integration

CI_WITH_OG = os.path.join(EXAMPLE_DIR, "cI_test.with_og.fasta")
CI_OUTGROUP = "JX878419"
CI_REF_LEN = len(SeqIO.read(os.path.join(DATA_DIR, "PX667572.fasta"), "fasta"))
CI_MASK = os.path.join(DATA_DIR, "to_mask.cladei.csv")


def default_mask_sites(mask_file=CI_MASK):
    sites = set()
    with open(mask_file) as f:
        for row in csv.DictReader(f):
            sites.update(range(int(row["Minimum"]), int(row["Maximum"]) + 1))
    return sites


def chars_at(seq, ch):
    return [i + 1 for i, c in enumerate(seq) if c == ch]


def rule_logs(result):
    """Contents of any snakemake rule log files mentioned in the output (e.g. the minimap2/gofasta log)."""
    import re
    text = ""
    for path in sorted(set(re.findall(r"log: (\S+\.log)", result.stdout + result.stderr))):
        if os.path.exists(path):
            with open(path) as f:
                text += f"\n--- {path} ---\n{f.read()[-3000:]}"
    return text


def assert_success(result):
    assert result.returncode == 0, (
        f"squirrel failed:\nSTDOUT:\n{result.stdout[-3000:]}\nSTDERR:\n{result.stderr[-3000:]}"
        f"\nRULE LOGS:{rule_logs(result)}")


# ---------------------------------------------------------------------------
# CLI basics (no external tools needed)
# ---------------------------------------------------------------------------

def test_version(tmp_path):
    from squirrel import __version__
    r = run_squirrel(["--version"], tmp_path)
    assert r.returncode == 0
    assert __version__ in r.stdout


def test_no_arguments_prints_help_and_fails(tmp_path):
    r = run_squirrel([], tmp_path)
    assert r.returncode != 0
    assert "--additional-mask" in r.stdout and "--mask-phylo-flags" in r.stdout


def test_missing_additional_mask_file_fails(tmp_path):
    r = run_squirrel([CI_WITH_OG, "--clade", "cladei", "--additional-mask", "missing.csv",
                      "-o", str(tmp_path / "out")], tmp_path)
    assert r.returncode != 0
    assert "cannot find additional mask file" in r.stderr


def test_invalid_clade_fails(tmp_path):
    r = run_squirrel([CI_WITH_OG, "--clade", "cladeiii", "-o", str(tmp_path / "out")], tmp_path)
    assert r.returncode != 0
    assert "clade must be one of" in r.stderr


# ---------------------------------------------------------------------------
# alignment + masking
# ---------------------------------------------------------------------------

def align(tmp_path_factory, name, *extra):
    outdir = tmp_path_factory.mktemp(name)
    r = run_squirrel([CI_WITH_OG, "--clade", "cladei", "-o", str(outdir), *extra], outdir)
    assert_success(r)
    return outdir, r, read_fasta(outdir / "cI_test.with_og.aln.fasta")


@pytest.fixture(scope="module")
def default_alignment(tmp_path_factory):
    return align(tmp_path_factory, "default")


@pytest.fixture(scope="module")
def toy_suggested_mask(tmp_path_factory):
    d = tmp_path_factory.mktemp("masks")
    return write_csv(d / "suggested_mask.csv",
                     ["Name", "Minimum", "Maximum", "Length", "present_in", "note", "flag_type"], [
                         [1000, 1000, 1000, 1, "KJ642617", "clustered_snps", "alignment"],
                         [2000, 2000, 2000, 1, "10C|Node2_KJ642617", "reversion", "phylogenetic"],
                         [3000, 3000, 3000, 1, "KJ642617;C3000T|Node1_KJ642612", "N_adjacent;convergent_snp",
                          "alignment;phylogenetic"],
                     ])


@requires_alignment_tools
def test_alignment_shape(default_alignment):
    _, _, seqs = default_alignment
    assert len(seqs) == 8
    assert {len(s) for s in seqs.values()} == {CI_REF_LEN}


@requires_alignment_tools
def test_default_mask_applied_with_N(default_alignment):
    _, _, seqs = default_alignment
    sites = default_mask_sites()
    for name, seq in seqs.items():
        assert all(seq[s - 1] == "N" for s in sites), name
        assert "?" not in seq


@requires_alignment_tools
def test_no_mask(tmp_path_factory):
    _, _, seqs = align(tmp_path_factory, "nomask", "--no-mask")
    sites = sorted(default_mask_sites())
    # at least some default-masked sites have real bases when masking is off
    unmasked = sum(seq[s - 1] in "ACGT" for seq in seqs.values() for s in sites)
    assert unmasked > 0
    assert all("?" not in s for s in seqs.values())


@requires_alignment_tools
def test_additional_mask_only_masks_alignment_flags_by_default(tmp_path_factory, default_alignment,
                                                               toy_suggested_mask):
    _, _, unmasked = default_alignment
    _, r, seqs = align(tmp_path_factory, "addmask", "--additional-mask", toy_suggested_mask)
    assert "1 phylogenetic-flagged sites" in r.stdout
    for name, seq in seqs.items():
        assert chars_at(seq, "?") == [1000, 3000], name
        assert seq[1999] == unmasked[name][1999]
        # everything else is identical to the default run
        assert seq.replace("?", "") == "".join(c for i, c in enumerate(unmasked[name]) if i + 1 not in (1000, 3000))


@requires_alignment_tools
def test_additional_mask_with_phylo_flags(tmp_path_factory, toy_suggested_mask):
    _, r, seqs = align(tmp_path_factory, "addmask_phylo", "--additional-mask", toy_suggested_mask,
                       "--mask-phylo-flags")
    assert "phylogenetic-flagged sites" not in r.stdout
    for name, seq in seqs.items():
        assert chars_at(seq, "?") == [1000, 2000, 3000], name


@requires_alignment_tools
def test_additional_mask_plain_ranges(tmp_path_factory):
    d = tmp_path_factory.mktemp("plainmask")
    mask = write_csv(d / "plain.csv", ["Minimum", "Maximum"], [[5000, 5002]])
    _, _, seqs = align(tmp_path_factory, "plain", "--additional-mask", mask)
    for seq in seqs.values():
        assert chars_at(seq, "?") == [5000, 5001, 5002]


@requires_alignment_tools
def test_sequence_mask(tmp_path_factory, default_alignment):
    _, _, unmasked = default_alignment
    d = tmp_path_factory.mktemp("seqmask")
    mask = write_csv(d / "seq.csv", ["sequence", "site"], [["KJ642617", 6000], ["KJ642617", 6001]])
    _, _, seqs = align(tmp_path_factory, "seqmask_run", "--sequence-mask", mask)
    assert chars_at(seqs["KJ642617"], "?") == [6000, 6001]
    for name in seqs:
        if name != "KJ642617":
            assert seqs[name] == unmasked[name]


@requires_alignment_tools
def test_seq_qc_alignment_only(tmp_path_factory):
    outdir, r, _ = align(tmp_path_factory, "qc_aln", "--seq-qc")
    rows = read_csv(outdir / "cI_test.with_og.suggested_mask.csv")
    assert rows, "expected the example data to have some alignment flags"
    for row in rows:
        assert row["flag_type"] == "alignment"
    assert (outdir / "suggested_to_exclude.csv").exists()
    assert (outdir / "cI_test.with_og.report.html").exists()


@requires_alignment_tools
def test_clade_split(tmp_path):
    """--clade split runs the clade assignment alignment (clade.smk) then one alignment per clade."""
    r = run_squirrel([os.path.join(EXAMPLE_DIR, "varied_test.fasta"), "--clade", "split", "-o", str(tmp_path / "out")],
                     tmp_path)
    assert_success(r)
    out = tmp_path / "out"
    rows = read_csv(out / "assignment_report.csv")
    assert rows and all(row["prediction"] for row in rows)
    for clade in ["cladei", "cladeii"]:
        seqs = read_fasta(out / f"varied_test.{clade}.aln.fasta")
        assert seqs and len({len(s) for s in seqs.values()}) == 1


# ---------------------------------------------------------------------------
# phylogenetics + reconstruction + QC (slow)
# ---------------------------------------------------------------------------

@pytest.fixture(scope="module")
def apobec3_qc_run(tmp_path_factory):
    outdir = tmp_path_factory.mktemp("apobec3_qc")
    r = run_squirrel([CI_WITH_OG, "--clade", "cladei", "--run-apobec3-phylo", "--outgroups", CI_OUTGROUP,
                      "--seq-qc", "--assembly-refs", os.path.join(DATA_DIR, "ref_seq.fasta"),
                      "-o", str(outdir)], outdir)
    assert_success(r)
    return outdir, r


@pytest.mark.slow
@requires_phylo_tools
def test_apobec3_qc_outputs(apobec3_qc_run):
    outdir, _ = apobec3_qc_run
    stem = "cI_test.with_og"
    for suffix in [".tree", ".tree.state", ".tree.branch_snps.reconstruction.csv",
                   ".tree.amino_acid.reconstruction.csv", ".tree.svg", ".suggested_mask.csv", ".report.html"]:
        assert (outdir / f"{stem}{suffix}").exists(), suffix


@pytest.mark.slow
@requires_phylo_tools
def test_apobec3_qc_suggested_mask_has_flag_types(apobec3_qc_run):
    outdir, _ = apobec3_qc_run
    path = outdir / "cI_test.with_og.suggested_mask.csv"
    with open(path) as f:
        assert next(csv.reader(f)) == ["Name", "Minimum", "Maximum", "Length", "present_in", "note", "flag_type"]
    from squirrel.utils.qc_flags import get_flag_types, format_flag_types
    for row in read_csv(path):
        assert row["flag_type"] == format_flag_types(get_flag_types(row["note"].split(";")))


@pytest.mark.slow
@requires_phylo_tools
def test_apobec3_qc_report_shows_flag_type(apobec3_qc_run):
    outdir, _ = apobec3_qc_run
    assert "Flag Type" in (outdir / "cI_test.with_og.report.html").read_text()


@pytest.mark.slow
@requires_phylo_tools
def test_masked_rerun_runs_phylo_and_clears_flags(apobec3_qc_run, tmp_path_factory):
    """Feed the suggested mask back in: the '?'-masked alignment must still build a tree,
    and the masked alignment flags should not be raised again."""
    first_outdir, _ = apobec3_qc_run
    mask = first_outdir / "cI_test.with_og.suggested_mask.csv"
    flagged = {int(r["Name"]) for r in read_csv(mask) if "alignment" in r["flag_type"]}

    outdir = tmp_path_factory.mktemp("apobec3_masked")
    r = run_squirrel([CI_WITH_OG, "--clade", "cladei", "--run-apobec3-phylo", "--outgroups", CI_OUTGROUP,
                      "--seq-qc", "--assembly-refs", os.path.join(DATA_DIR, "ref_seq.fasta"),
                      "--additional-mask", str(mask), "-o", str(outdir)], outdir)
    assert_success(r)

    seqs = read_fasta(outdir / "cI_test.with_og.aln.fasta")
    for seq in seqs.values():
        assert set(chars_at(seq, "?")) == flagged
    assert (outdir / "cI_test.with_og.tree").exists()

    reflagged = {int(r["Name"]) for r in read_csv(outdir / "cI_test.with_og.suggested_mask.csv")}
    assert not (reflagged & flagged)
