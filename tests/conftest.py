"""
Shared fixtures and helpers for the squirrel test suite.

Unit tests build small toy files in pytest's tmp_path. Integration tests
(marked `integration`) run the real pipeline on the sequences in `test/` and
are skipped automatically if the external tools they need are not installed.
"""
import os
import shutil
import subprocess
import sys

import pytest

REPO_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
EXAMPLE_DIR = os.path.join(REPO_ROOT, "test")
DATA_DIR = os.path.join(REPO_ROOT, "squirrel", "data")


# ---------------------------------------------------------------------------
# helpers
# ---------------------------------------------------------------------------

def write_fasta(path, records):
    """records: dict of id -> sequence (or list of (id, seq) tuples)."""
    items = records.items() if isinstance(records, dict) else records
    with open(path, "w") as fw:
        for name, seq in items:
            fw.write(f">{name}\n{seq}\n")
    return str(path)


def read_fasta(path):
    from Bio import SeqIO
    return {r.id: str(r.seq) for r in SeqIO.parse(str(path), "fasta")}


def write_csv(path, header, rows):
    import csv
    with open(path, "w") as fw:
        writer = csv.writer(fw, lineterminator="\n")
        writer.writerow(header)
        for row in rows:
            writer.writerow(row)
    return str(path)


def read_csv(path):
    import csv
    with open(path) as f:
        return list(csv.DictReader(f))


def mutate(seq, site, base):
    """Return seq with the 1-based position `site` replaced by `base`."""
    return seq[:site - 1] + base + seq[site:]


def write_state_file(path, node_seqs):
    """Write an IQ-TREE style .state file for a dict of node name -> sequence."""
    with open(path, "w") as fw:
        fw.write("# Ancestral state reconstruction for all nodes in toy.treefile\n")
        fw.write("Node\tSite\tState\tp_A\tp_C\tp_G\tp_T\n")
        for node, seq in node_seqs.items():
            for i, state in enumerate(seq, start=1):
                fw.write(f"{node}\t{i}\t{state}\t0.25\t0.25\t0.25\t0.25\n")
    return str(path)


# A toy rooted tree in the jclusterfunk/squirrel nexus format:
#
#        Node1
#       /     \
#    Node2     C
#    /   \
#   A     B
TOY_NEXUS_TREE = (
    "#NEXUS\nbegin trees;\n"
    '\ttree tree_1 = [&R] ((A:0.1,B:0.1)[&label="Node2",UFboot=100]:0.1,C:0.1)[&label="Node1"];\n'
    "end;\n"
)


@pytest.fixture
def toy_tree(tmp_path):
    path = tmp_path / "toy.tree"
    path.write_text(TOY_NEXUS_TREE)
    return str(path)


# ---------------------------------------------------------------------------
# external tool availability
# ---------------------------------------------------------------------------

def tool_available(*names):
    return all(shutil.which(n) for n in names)


HAS_ALIGNMENT_TOOLS = tool_available("minimap2", "gofasta")
HAS_PHYLO_TOOLS = HAS_ALIGNMENT_TOOLS and (tool_available("iqtree3") or tool_available("iqtree2") or tool_available("iqtree")) and tool_available("jclusterfunk")

requires_alignment_tools = pytest.mark.skipif(
    not HAS_ALIGNMENT_TOOLS, reason="minimap2/gofasta not installed")
requires_phylo_tools = pytest.mark.skipif(
    not HAS_PHYLO_TOOLS, reason="minimap2/gofasta/iqtree/jclusterfunk not installed")


def run_squirrel(args, cwd):
    """
    Run the squirrel CLI from this repository's source in a subprocess
    (so sys.exit calls and snakemake don't affect the test process).
    """
    env = dict(os.environ)
    env["PYTHONPATH"] = REPO_ROOT + os.pathsep + env.get("PYTHONPATH", "")
    cmd = [sys.executable, "-c",
           "import sys; from squirrel.command import main; main(sys.argv[1:])"] + list(args)
    return subprocess.run(cmd, cwd=str(cwd), env=env, capture_output=True, text=True)
