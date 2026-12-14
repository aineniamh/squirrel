"""gofasta toMultiAlign command for gofasta 1.x and 2.x."""
import shutil

import pytest

from squirrel.utils import gofasta


@pytest.mark.parametrize("output,version", [
    ("gofasta version 1.2.3\n", (1, 2, 3)),
    ("gofasta version 2.0.0", (2, 0, 0)),
    ("gofasta version 2.1", (2, 1, 0)),
])
def test_parse_gofasta_version(output, version):
    assert gofasta.parse_gofasta_version(output) == version


def test_parse_gofasta_version_garbage():
    with pytest.raises(ValueError):
        gofasta.parse_gofasta_version("command not found")


def test_command_for_gofasta_1():
    cmd = gofasta.to_multi_align_command("in.sam", "out.fasta", "ref.fasta", 0, 190788, 4, version=(1, 2, 3))
    assert cmd == ("gofasta sam toMultiAlign -s in.sam -t 4 --reference ref.fasta "
                   "--trimstart 0 --trimend 190788 --trim --pad -o out.fasta")


def test_command_for_gofasta_2_converts_to_one_based():
    cmd = gofasta.to_multi_align_command("in.sam", "out.fasta", "ref.fasta", 0, 190788, 4, version=(2, 0, 0))
    assert cmd == "gofasta sam toMultiAlign -s in.sam -T 4 --start 1 --end 190788 --pad -o out.fasta"
    assert "--reference" not in cmd and "--trim " not in cmd


def test_command_quotes_paths_with_spaces():
    cmd = gofasta.to_multi_align_command("my dir/in.sam", "out dir/o.fasta", "r.fasta", 0, 10, 1, version=(2, 0, 0))
    assert "-s 'my dir/in.sam'" in cmd and "-o 'out dir/o.fasta'" in cmd


@pytest.mark.skipif(not shutil.which("gofasta"), reason="gofasta not installed")
def test_installed_gofasta_version_is_detected():
    gofasta.get_gofasta_version.cache_clear()
    assert gofasta.get_gofasta_version()[0] in (1, 2)
