"""Ancestral reconstruction helpers: tree labels, branch SNPs, amino acids, partition mask."""
import collections
import os

import pytest

from conftest import write_fasta, write_csv, read_csv, mutate, write_state_file, DATA_DIR
from squirrel.utils import reconstruction_functions as recon


# ---------------------------------------------------------------------------
# IQ-TREE options and node labels
# ---------------------------------------------------------------------------

@pytest.mark.parametrize("n,expected", [(3, ""), (4, "-B 1000"), (10, "-B 1000")])
def test_iqtree_bootstrap_option(tmp_path, n, expected):
    aln = write_fasta(tmp_path / "a.fasta", {f"s{i}": "ACGT" for i in range(n)})
    assert recon.iqtree_bootstrap_option(aln) == expected


@pytest.mark.parametrize("label,name,support", [
    ("Node3", "Node3", {}),
    ("Node3/100", "Node3", {"UFboot": 100.0}),
    ("Node3/98.2/100", "Node3", {"SH_aLRT": 98.2, "UFboot": 100.0}),
    ("100", None, {"UFboot": 100.0}),
    ("98.2/100", None, {"SH_aLRT": 98.2, "UFboot": 100.0}),
    ("Node3/abc", "Node3", {}),
])
def test_split_iqtree_node_label(label, name, support):
    assert recon.split_iqtree_node_label(label) == (name, support)


def test_split_tree_support_labels(tmp_path):
    intree = tmp_path / "in.tree"
    intree.write_text('((A:1,B:1)[&label="Node2/95"]:1,C:1)[&label="Node1"];')
    outtree = tmp_path / "out.tree"
    recon.split_tree_support_labels(str(intree), str(outtree))
    assert outtree.read_text() == '((A:1,B:1)[&label="Node2",UFboot=95]:1,C:1)[&label="Node1"];'


def test_split_tree_support_labels_support_only(tmp_path):
    intree = tmp_path / "in.tree"
    intree.write_text('((A:1,B:1)[&label="88.5/95"]:1,C:1);')
    outtree = tmp_path / "out.tree"
    recon.split_tree_support_labels(str(intree), str(outtree))
    assert outtree.read_text() == '((A:1,B:1)[&SH_aLRT=88.5,UFboot=95]:1,C:1);'


# ---------------------------------------------------------------------------
# node states -> varying sites -> branch SNPs (toy tree from conftest)
#
#        Node1           Node1->Node2: site 5 G->A (next base A -> dimer GA, APOBEC3)
#       /     \          Node2->A:     site 12 C->T (previous base T -> dimer TC, APOBEC3)
#    Node2     C         Node1->C:     site 20 A->G (non-APOBEC3)
#    /   \
#   A     B
# ---------------------------------------------------------------------------

ROOT = "ACGTGACGTATCAAAAAAAAAAAAAAAAAA"  # 30 bp; site 5 = G, 6 = A; site 11 = T, 12 = C


@pytest.fixture
def recon_files(tmp_path):
    node2 = mutate(ROOT, 5, "A")
    tip_a = mutate(node2, 12, "T")
    tip_b = node2
    tip_c = mutate(ROOT, 20, "G")
    state = write_state_file(tmp_path / "toy.state", {"Node1": ROOT, "Node2": node2})
    aln = write_fasta(tmp_path / "toy.aln.fasta", {"A": tip_a, "B": tip_b, "C": tip_c})
    return state, aln


def test_get_node_states_all_sites(recon_files):
    state, aln = recon_files
    states = recon.get_node_states_all_sites(state, aln)
    assert len(states) == 30
    assert dict(states["5"]) == {"Node1": "G", "Node2": "A", "A": "A", "B": "A", "C": "G"}


def test_get_node_states_treats_gaps_and_ambiguity_as_missing(tmp_path):
    state = write_state_file(tmp_path / "s.state", {"Node1": "A-"})
    aln = write_fasta(tmp_path / "a.fasta", {"t1": "N?", "t2": "-R"})
    states = recon.get_node_states_all_sites(state, aln)
    assert dict(states["1"]) == {"Node1": "A", "t1": "", "t2": ""}
    assert dict(states["2"]) == {"Node1": "", "t1": "", "t2": ""}


def test_branch_snps_from_toy_reconstruction(tmp_path, toy_tree, recon_files):
    state, aln = recon_files
    node_states = recon.get_node_states_all_sites(state, aln)
    diffs = tmp_path / "diffs.csv"
    recon.find_what_sites_vary_unambiguously(node_states, str(diffs))
    assert [r["site"] for r in read_csv(diffs)] == ["5", "12", "20"]

    node_states_diff = recon.load_unambiguous_varying_sites(str(diffs))
    out = tmp_path / "branch_snps.csv"
    recon.map_site_changes_to_branches(toy_tree, str(out), node_states, node_states_diff)
    rows = sorted((r["parent"], r["child"], r["site"], r["snp"], r["dimer"]) for r in read_csv(out))
    assert rows == [
        ("Node1", "C", "20", "A->G", ""),
        ("Node1", "Node2", "5", "G->A", "GA"),
        ("Node2", "A", "12", "C->T", "TC"),
    ]


def test_get_branch_snps_sites_finds_homoplasies(tmp_path):
    f = write_csv(tmp_path / "b.csv", ["parent", "child", "site", "snp", "dimer"],
                  [["Node1", "A", 5, "G->A", "GA"], ["Node1", "B", 5, "G->A", "GA"], ["Node1", "C", 9, "A->T", ""]])
    branch_snps, homoplasies = recon.get_branch_snps_sites(f)
    assert homoplasies == {5: 2}
    assert branch_snps[9] == [["Node1", "C", "A->T", ""]]


@pytest.mark.parametrize("snp,dimer,is_apobec", [
    ("G->A", "GA", True),
    ("C->T", "TC", True),
    ("G->A", "GG", False),
    ("C->T", "CC", False),
    ("A->G", "", False),
    ("T->C", "TT", False),
])
def test_get_branch_snps_apobec_classification(snp, dimer, is_apobec):
    s = ("10", snp, dimer)
    apo, non_apo = recon.get_branch_snps("b", {"b": [s]})
    assert (s in apo) is is_apobec
    assert (s in non_apo) is (not is_apobec)


def test_get_branch_snps_missing_branch():
    assert recon.get_branch_snps("missing", {}) == (set(), set())


# ---------------------------------------------------------------------------
# codon positions and amino acid consequences
# ---------------------------------------------------------------------------

@pytest.mark.parametrize("site,expected", [(1, 1), (2, 2), (3, 3), (4, 1), (9, 3)])
def test_get_aa_position_forward(site, expected):
    # gene starting at site 1
    assert recon.get_aa_position(site, 1) == expected


@pytest.mark.parametrize("site,expected", [(9, 1), (8, 2), (7, 3), (6, 1), (1, 3)])
def test_reverse_aa_position(site, expected):
    # gene spanning sites 1-9 on the reverse strand: codons read from site 9 down
    assert recon.reverse_aa_position(1, 10, site) == expected


@pytest.mark.parametrize("pos,index,codon", [(1, 4, [4, 5, 6]), (2, 5, [4, 5, 6]), (3, 6, [4, 5, 6])])
def test_get_codon_indexes(pos, index, codon):
    assert recon.get_codon_indexes(pos, index) == codon


@pytest.mark.parametrize("pos,index,codon", [(3, 4, [4, 5, 6]), (2, 5, [4, 5, 6]), (1, 6, [4, 5, 6])])
def test_get_codon_indexes_rev_strand(pos, index, codon):
    assert recon.get_codon_indexes_rev_strand(pos, index) == codon


@pytest.fixture(scope="module")
def grantham():
    return recon.get_grantham_scores(os.path.join(DATA_DIR, "grantham_score.txt"))


def test_grantham_scores_are_symmetric(grantham):
    assert grantham["SR"] == grantham["RS"] == 110
    assert grantham["KE"] == grantham["EK"]


@pytest.mark.parametrize("aa1,aa2,category,prediction", [
    ("K", "K", "synonymous", "NA"),
    ("K", "*", "nonsense", "NA"),
    ("K", "R", "nonsynonymous", "conservative"),
    ("S", "R", "nonsynonymous", "moderately radical"),
    ("W", "C", "nonsynonymous", "radical"),
])
def test_categorise_amino_acid_mutation(grantham, aa1, aa2, category, prediction):
    cat, score, pred = recon.categorise_amino_acid_mutation(aa1, aa2, grantham)
    assert cat == category
    assert pred == prediction


def _node_states_for(parent_seq, child_seq):
    states = collections.defaultdict(list)
    for i, (p, c) in enumerate(zip(parent_seq, child_seq), start=1):
        states[str(i)] += [("P", p), ("C", c)]
    return states


@pytest.fixture
def gene_files(tmp_path):
    genes = write_csv(tmp_path / "genes.csv", ["Reference", "Name", "Minimum", "Maximum", "Length", "Direction"],
                      [["ref", "fwd gene", 1, 9, 9, "forward"], ["ref", "rev gene", 13, 21, 9, "reverse"]])
    return genes


def run_aa_reconstruction(tmp_path, gene_files, parent, child, snps):
    branch_snps = write_csv(tmp_path / "branch.csv", ["parent", "child", "site", "snp", "dimer"],
                            [["P", "C", site, snp, dimer] for site, snp, dimer in snps])
    out = tmp_path / "aa.csv"
    recon.reconstruct_amino_acid_mutations(os.path.join(DATA_DIR, "grantham_score.txt"), gene_files,
                                           branch_snps, _node_states_for(parent, child), str(out))
    return {r["site"]: r for r in read_csv(out)}


#            fwd gene (1-9)  spacer   rev gene (13-21), reads as revcomp: ATG AAA TGA
PARENT = "ATGAAATGA" + "CCC" + "TCATTTCAT" + "GGG"


def test_forward_gene_nonsense(tmp_path, gene_files):
    child = mutate(PARENT, 4, "T")  # AAA -> TAA (K -> *)
    rows = run_aa_reconstruction(tmp_path, gene_files, PARENT, child, [(4, "A->T", "")])
    r = rows["4"]
    assert (r["gene"], r["direction"], r["aa_position"]) == ("fwd_gene_1", "forward", "1")
    assert (r["parent_codon"], r["child_codon"]) == ("AAA", "TAA")
    assert (r["parent_aa"], r["child_aa"], r["mutation_category"]) == ("K", "*", "nonsense")


def test_forward_gene_synonymous(tmp_path, gene_files):
    child = mutate(PARENT, 6, "G")  # AAA -> AAG (K -> K)
    r = run_aa_reconstruction(tmp_path, gene_files, PARENT, child, [(6, "A->G", "")])["6"]
    assert (r["aa_position"], r["child_codon"], r["mutation_category"]) == ("3", "AAG", "synonymous")


def test_reverse_gene_codon_is_reverse_complemented(tmp_path, gene_files):
    # rev gene sites 16-18 = TTT, read as AAA (K). site 17 T->C gives TCT -> AGA (R)
    child = mutate(PARENT, 17, "C")
    r = run_aa_reconstruction(tmp_path, gene_files, PARENT, child, [(17, "T->C", "")])["17"]
    assert (r["gene"], r["direction"], r["aa_position"]) == ("rev_gene_2", "reverse", "2")
    assert (r["parent_codon"], r["child_codon"]) == ("AAA", "AGA")
    assert (r["parent_aa"], r["child_aa"], r["mutation_category"]) == ("K", "R", "nonsynonymous")


def test_intergenic_and_apobec_annotation(tmp_path, gene_files):
    child = mutate(PARENT, 11, "T")
    r = run_aa_reconstruction(tmp_path, gene_files, PARENT, child, [(11, "C->T", "TC")])["11"]
    assert (r["gene"], r["mutation_category"], r["apobec"]) == ("NA", "intergenic", "True")


def test_gene_boundaries_from_package_data():
    genes = recon.get_gene_boundaries(os.path.join(DATA_DIR, "gene_boundaries.cladei.csv"))
    assert genes
    for (start, end), (name, length, direction) in genes.items():
        assert end - start == length, name
        assert direction in ("forward", "reverse")


# ---------------------------------------------------------------------------
# binary partition mask
# ---------------------------------------------------------------------------

def test_find_binary_partition_mask(tmp_path):
    # reference: GA at sites 1-2 (APOBEC3 G site at 1), TC at 4-5 (APOBEC3 C site at 5)
    ref = write_fasta(tmp_path / "ref.fasta", {"ref": "GATTCAAA"})
    branch = write_csv(tmp_path / "b.csv", ["parent", "child", "site", "snp", "dimer"],
                       [["Node1", "A", 8, "A->G", ""]])
    out = tmp_path / "mask.txt"
    recon.find_binary_partition_mask(branch, False, ref, str(out))
    assert out.read_text() == "10001000\n"

    recon.find_binary_partition_mask(branch, True, ref, str(out))
    assert out.read_text() == "10002000\n"


def test_binary_partition_mask_non_apobec_snp_at_target_site(tmp_path):
    # a non-APOBEC3 mutation at the G of a GA dimer removes it from the APOBEC3 partition
    ref = write_fasta(tmp_path / "ref.fasta", {"ref": "GATTCAAA"})
    branch = write_csv(tmp_path / "b.csv", ["parent", "child", "site", "snp", "dimer"],
                       [["Node1", "A", 1, "G->T", ""]])
    out = tmp_path / "mask.txt"
    recon.find_binary_partition_mask(branch, False, ref, str(out))
    assert out.read_text() == "00001000\n"


def test_binary_partition_mask_length_matches_reference(tmp_path):
    ref_path = os.path.join(DATA_DIR, "NC_063383.fasta")
    branch = write_csv(tmp_path / "b.csv", ["parent", "child", "site", "snp", "dimer"], [])
    out = tmp_path / "mask.txt"
    recon.find_binary_partition_mask(branch, False, ref_path, str(out))
    from Bio import SeqIO
    assert len(out.read_text().strip()) == len(SeqIO.read(ref_path, "fasta"))


def test_get_fig_height(tmp_path):
    small = write_fasta(tmp_path / "s.fasta", {f"s{i}": "A" for i in range(4)})
    big = write_fasta(tmp_path / "b.fasta", {f"s{i}": "A" for i in range(100)})
    assert recon.get_fig_height(small) == 15
    assert recon.get_fig_height(big) == 50
