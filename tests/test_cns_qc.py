"""
QC mode (-qc): alignment-based flags (clustered SNPs, N/gap-adjacent SNPs),
phylogeny-based flags (reversions, convergent SNPs), the merged
suggested_mask.csv and N-content screening.
"""
import pytest

from conftest import write_fasta, write_csv, read_csv, mutate, write_state_file
from squirrel.utils import cns_qc

BASE = "A" * 40


def flag(tmp_path, seqs, outgroups=()):
    aln = write_fasta(tmp_path / "aln.fasta", seqs)
    sites = cns_qc.check_for_alignment_issues(aln, list(outgroups))
    return {site: (sorted(v["note"]), sorted(v["present_in"])) for site, v in sites.items()}


# ---------------------------------------------------------------------------
# check_for_alignment_issues
# ---------------------------------------------------------------------------

def test_clean_alignment_has_no_flags(tmp_path):
    seqs = {"a": BASE, "b": mutate(BASE, 10, "T"), "c": mutate(BASE, 30, "G")}
    assert flag(tmp_path, seqs) == {}


def test_two_adjacent_unique_snps_are_clustered(tmp_path):
    seqs = {"a": BASE, "b": BASE, "c": mutate(mutate(BASE, 10, "T"), 11, "G")}
    assert flag(tmp_path, seqs) == {
        10: (["clustered_snps"], ["c"]),
        11: (["clustered_snps"], ["c"]),
    }


def test_three_unique_snps_within_ten_bases_are_clustered(tmp_path):
    c = mutate(mutate(mutate(BASE, 10, "T"), 14, "G"), 18, "C")
    assert flag(tmp_path, {"a": BASE, "b": BASE, "c": c}) == {
        10: (["clustered_snps"], ["c"]),
        14: (["clustered_snps"], ["c"]),
        18: (["clustered_snps"], ["c"]),
    }


def test_spread_out_unique_snps_are_not_clustered(tmp_path):
    c = mutate(mutate(BASE, 10, "T"), 25, "G")
    assert flag(tmp_path, {"a": BASE, "b": BASE, "c": c}) == {}


def test_shared_snps_are_not_clustered(tmp_path):
    # the same two adjacent SNPs in two sequences are not unique, so not flagged
    c = mutate(mutate(BASE, 10, "T"), 11, "G")
    assert flag(tmp_path, {"a": BASE, "b": BASE, "c": c, "d": c}) == {}


def test_snp_next_to_N_is_flagged(tmp_path):
    c = mutate(mutate(BASE, 10, "T"), 12, "N")
    assert flag(tmp_path, {"a": BASE, "b": BASE, "c": c}) == {10: (["N_adjacent"], ["c"])}


def test_snp_next_to_gap_is_flagged(tmp_path):
    c = mutate(mutate(BASE, 10, "T"), 11, "-")
    assert flag(tmp_path, {"a": BASE, "b": BASE, "c": c}) == {10: (["gap_adjacent"], ["c"])}


def test_snp_next_to_masked_site_is_not_N_adjacent(tmp_path):
    # '?' is supplementary masking, not low coverage, so shouldn't trigger N_adjacent
    c = mutate(mutate(BASE, 10, "T"), 12, "?")
    assert flag(tmp_path, {"a": BASE, "b": BASE, "c": c}) == {}


@pytest.mark.parametrize("missing", ["N", "-", "?"])
def test_missing_data_is_not_counted_as_unique_mutation(tmp_path, missing):
    # d has missing data at three variable columns within 10 bases;
    # these are not SNPs and must not produce clustered_snps flags
    d = mutate(mutate(mutate(BASE, 10, missing), 13, missing), 16, missing)
    seqs = {"a": BASE, "a2": BASE, "b": mutate(BASE, 10, "T"), "c": mutate(BASE, 13, "T"),
            "e": mutate(BASE, 16, "T"), "d": d}
    assert flag(tmp_path, seqs) == {}


def test_masked_sites_are_not_reflagged_on_rerun(tmp_path):
    # running QC on an alignment that already had its flagged sites masked with '?'
    c = mutate(mutate(BASE, 10, "?"), 11, "?")
    assert flag(tmp_path, {"a": BASE, "b": BASE, "c": c}) == {}


def test_outgroups_are_not_flagged(tmp_path):
    og = mutate(mutate(BASE, 10, "T"), 11, "G")
    assert flag(tmp_path, {"a": BASE, "b": BASE, "og": og}, outgroups=["og"]) == {}


def test_site_flagged_for_several_reasons_and_sequences(tmp_path):
    c = mutate(mutate(BASE, 10, "T"), 11, "G")             # clustered at 10, 11
    d = mutate(mutate(BASE, 10, "C"), 8, "N")              # N-adjacent at 10
    flags = flag(tmp_path, {"a": BASE, "b": BASE, "c": c, "d": d})
    assert flags[10] == (["N_adjacent", "clustered_snps"], ["c", "d"])
    assert flags[11] == (["clustered_snps"], ["c"])


def test_clustered_note_recorded_when_site_already_flagged(tmp_path):
    # d is N-adjacent at 10 (d is processed first), c is clustered at 10:
    # the site must carry both notes regardless of sequence order
    c = mutate(mutate(BASE, 10, "T"), 11, "G")
    d = mutate(mutate(BASE, 10, "C"), 8, "N")
    flags = flag(tmp_path, [("a", BASE), ("b", BASE), ("d", d), ("c", c)])
    assert flags[10][0] == ["N_adjacent", "clustered_snps"]


# ---------------------------------------------------------------------------
# merge_flagged_sites -> suggested_mask.csv
# ---------------------------------------------------------------------------

def alignment_flag(site, seq, note):
    return {site: {"Name": site, "Minimum": site, "Maximum": site, "Length": 1,
                   "present_in": [seq], "note": {note}}}


def test_merge_writes_flag_type_column(tmp_path):
    out = tmp_path / "suggested_mask.csv"
    sites = {**alignment_flag(5, "s1", "clustered_snps"), **alignment_flag(9, "s2", "gap_adjacent")}
    cns_qc.merge_flagged_sites(sites, {}, {}, str(out))
    rows = read_csv(out)
    assert list(rows[0].keys()) == ["Name", "Minimum", "Maximum", "Length", "present_in", "note", "flag_type"]
    assert [(r["Name"], r["note"], r["flag_type"]) for r in rows] == [
        ("5", "clustered_snps", "alignment"),
        ("9", "gap_adjacent", "alignment"),
    ]


def test_merge_adds_phylo_flags(tmp_path):
    out = tmp_path / "suggested_mask.csv"
    reversions = {"Node2_A": {"15C"}}
    convergence = {"Node2_B": {"G20A"}, "Node1_C": {"G20A"}}
    cns_qc.merge_flagged_sites(alignment_flag(5, "s1", "clustered_snps"), reversions, convergence, str(out))
    rows = {r["Name"]: r for r in read_csv(out)}

    assert rows["5"]["flag_type"] == "alignment"
    assert rows["15"]["note"] == "reversion"
    assert rows["15"]["flag_type"] == "phylogenetic"
    assert rows["15"]["present_in"] == "15C|Node2_A"
    assert rows["20"]["note"] == "convergent_snp"
    assert rows["20"]["flag_type"] == "phylogenetic"
    assert sorted(rows["20"]["present_in"].split(";")) == ["G20A|Node1_C", "G20A|Node2_B"]


def test_merge_site_with_both_flag_types(tmp_path):
    out = tmp_path / "suggested_mask.csv"
    cns_qc.merge_flagged_sites(alignment_flag(15, "s1", "N_adjacent"), {"Node2_A": {"15C"}}, {}, str(out))
    (row,) = read_csv(out)
    assert row["note"] == "N_adjacent;reversion"
    assert row["flag_type"] == "alignment;phylogenetic"
    assert row["present_in"] == "s1;15C|Node2_A"


def test_merge_rows_sorted_by_site(tmp_path):
    out = tmp_path / "suggested_mask.csv"
    sites = {**alignment_flag(100, "s", "N_adjacent"), **alignment_flag(7, "s", "N_adjacent")}
    cns_qc.merge_flagged_sites(sites, {"b": {"50T"}}, {}, str(out))
    assert [r["Name"] for r in read_csv(out)] == ["7", "50", "100"]


def test_merge_collapses_long_present_in(tmp_path):
    out = tmp_path / "suggested_mask.csv"
    site = alignment_flag(5, "s0", "N_adjacent")
    site[5]["present_in"] = [f"s{i}" for i in range(11)]
    cns_qc.merge_flagged_sites(site, {}, {}, str(out))
    assert read_csv(out)[0]["present_in"] == "many"


def test_merge_with_nothing_flagged_writes_header_only(tmp_path):
    out = tmp_path / "suggested_mask.csv"
    cns_qc.merge_flagged_sites({}, {}, {}, str(out))
    assert out.read_text() == "Name,Minimum,Maximum,Length,present_in,note,flag_type\n"


def test_suggested_mask_round_trips_through_additional_mask(tmp_path):
    """The file QC writes can be fed straight back to --additional-mask."""
    from squirrel.utils.masking import read_additional_mask
    out = tmp_path / "suggested_mask.csv"
    cns_qc.merge_flagged_sites(alignment_flag(5, "s1", "clustered_snps"),
                               {"Node2_A": {"15C"}}, {"Node1_C": {"G20A"}}, str(out))
    assert read_additional_mask(str(out)) == ([(4, 5)], 2)
    assert read_additional_mask(str(out), include_phylo_flags=True) == ([(4, 5), (14, 15), (19, 20)], 0)


# ---------------------------------------------------------------------------
# phylogeny-based checks on a toy tree
#
#        Node1            Node1->Node2: C10T          Node1->C: G20A (TC... GA)
#       /     \           Node2->A:     T10C  (reversion of C10T)
#    Node2     C          Node2->B:     G20A  (convergent with Node1->C)
#    /   \
#   A     B
# ---------------------------------------------------------------------------

@pytest.fixture
def branch_snps(tmp_path):
    return write_csv(tmp_path / "branch_snps.csv", ["parent", "child", "site", "snp", "dimer"], [
        ["Node1", "Node2", 10, "C->T", "TC"],
        ["Node2", "A", 10, "T->C", ""],
        ["Node2", "B", 20, "G->A", "GA"],
        ["Node1", "C", 20, "G->A", "GA"],
    ])


@pytest.fixture
def state_file(tmp_path):
    root = mutate(mutate("A" * 30, 10, "C"), 20, "G")
    return write_state_file(tmp_path / "toy.state", {"Node1": root, "Node2": mutate(root, 10, "T")})


def test_read_in_branch_snps(branch_snps):
    d = cns_qc.read_in_branch_snps(branch_snps)
    assert d["Node1_Node2"] == [("10", "C->T", "TC")]
    assert d["Node2_A"] == [("10", "T->C", "")]
    assert d["no_such_branch"] == []


def test_get_seq_at_node(state_file):
    seq = cns_qc.get_seq_at_node(state_file, "Node1")
    assert len(seq) == 30 and seq[9] == "C" and seq[19] == "G"
    assert cns_qc.get_seq_at_node(state_file, "Node2")[9] == "T"
    assert cns_qc.get_seq_at_node(state_file, "missing") == ""


def test_get_path_to_root(toy_tree):
    assert cns_qc.get_path_to_root(toy_tree) == {
        "A": ["Node1_Node2", "Node2_A"],
        "B": ["Node1_Node2", "Node2_B"],
        "C": ["Node1_C"],
    }


def test_flag_reversions(toy_tree, branch_snps, state_file):
    from Bio.SeqRecord import SeqRecord
    from Bio.Seq import Seq
    ref_seq = Seq(mutate("A" * 30, 10, "C"))
    other_ref = Seq(mutate("A" * 30, 10, "G"))
    refs = cns_qc.load_assembly_refs([SeqRecord(ref_seq, id="ref1"), SeqRecord(other_ref, id="ref2")])

    paths = cns_qc.get_path_to_root(toy_tree)
    possible, branch_reversions, will_be_reverted = cns_qc.flag_reversions(
        paths, cns_qc.read_in_branch_snps(branch_snps), state_file, refs)

    assert dict(branch_reversions) == {"Node2_A": {"10C"}}
    assert dict(will_be_reverted) == {"Node1_Node2": {"10T"}}
    (rev,) = possible
    assert rev["taxon"] == "A"
    assert rev["original_branch"] == "Node1_Node2"
    assert rev["original_snp"] == "C->T"
    assert rev["reversion_branch"] == "Node2_A"
    assert rev["root_allele"] == "C"
    assert rev["reference_alleles"] == "ref1:C;ref2:G"
    assert rev["reversion_to"] == "ref1;Root"


def test_no_reversions_without_repeated_sites(toy_tree, state_file, tmp_path):
    snps = write_csv(tmp_path / "b.csv", ["parent", "child", "site", "snp", "dimer"],
                     [["Node1", "Node2", 10, "C->T", "TC"]])
    possible, branch_reversions, _ = cns_qc.flag_reversions(
        cns_qc.get_path_to_root(toy_tree), cns_qc.read_in_branch_snps(snps), state_file, {})
    assert possible == [] and dict(branch_reversions) == {}


def test_flag_convergence(toy_tree, branch_snps):
    convergence = cns_qc.flag_convergence(toy_tree, cns_qc.read_in_branch_snps(branch_snps))
    assert dict(convergence) == {"Node2_B": {"G20A"}, "Node1_C": {"G20A"}}


def test_reversion_is_not_convergence(toy_tree, tmp_path):
    # the same site changing on two branches but to different alleles isn't convergence
    snps = write_csv(tmp_path / "b.csv", ["parent", "child", "site", "snp", "dimer"],
                     [["Node2", "B", 20, "G->A", "GA"], ["Node1", "C", 20, "G->T", ""]])
    assert dict(cns_qc.flag_convergence(toy_tree, cns_qc.read_in_branch_snps(snps))) == {}


# ---------------------------------------------------------------------------
# N content screen
# ---------------------------------------------------------------------------

def test_check_flag_N_content(tmp_path):
    fasta = write_fasta(tmp_path / "in.fasta", {
        "good": "A" * 100,
        "borderline": "N" * 20 + "A" * 80,     # exactly 0.2 -> not flagged
        "bad": "N" * 21 + "A" * 79,
        "lowercase": "n" * 50 + "A" * 50,
    })
    out = tmp_path / "exclude.csv"
    cns_qc.check_flag_N_content(fasta, str(out), {})
    rows = read_csv(out)
    assert [r["name"] for r in rows] == ["bad", "lowercase"]
    assert rows[0]["note"] == "N content is 0.21"


def test_find_assembly_refs_from_file(tmp_path):
    refs_file = write_fasta(tmp_path / "refs.fasta", {"r1": "ACGT", "r2": "TTTT"})
    config = {}
    refs = cns_qc.find_assembly_refs(str(tmp_path), "refs.fasta", config)
    assert [r.id for r in refs] == ["r1", "r2"]
    assert config["assembly_references"] == ["r1", "r2"]


def test_find_assembly_refs_missing_file_exits(tmp_path):
    with pytest.raises(SystemExit):
        cns_qc.find_assembly_refs(str(tmp_path), "missing.fasta", {})
