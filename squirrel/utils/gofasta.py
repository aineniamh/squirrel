#!/usr/bin/env python3
"""
Building the `gofasta sam toMultiAlign` command for whichever gofasta is installed.

gofasta 2.0 changed the toMultiAlign interface:
  1.x: -t THREADS --reference REF --trimstart S --trimend E --trim --pad
       (trimstart/trimend are 0-based, half-open)
  2.x: -T THREADS --start S --end E --pad
       (start/end are 1-based, inclusive; no reference needed)
Both produce identical alignments for the same trimming coordinates.
"""
import functools
import re
import shlex
import subprocess


def parse_gofasta_version(version_output):
    """Parse `gofasta --version` output (e.g. 'gofasta version 1.2.3') into a tuple of ints."""
    match = re.search(r"(\d+)\.(\d+)(?:\.(\d+))?", version_output)
    if not match:
        raise ValueError(f"Could not parse gofasta version from: {version_output!r}")
    return tuple(int(i) if i else 0 for i in match.groups())


@functools.lru_cache(maxsize=None)
def get_gofasta_version(executable="gofasta"):
    result = subprocess.run([executable, "--version"], capture_output=True, text=True)
    return parse_gofasta_version(result.stdout + result.stderr)


def to_multi_align_command(samfile, outfile, reference, trim_start, trim_end, threads, version=None):
    """
    Returns the shell command (as a string) converting a SAM file to a padded,
    trimmed alignment. trim_start and trim_end are 0-based, half-open, as used
    throughout squirrel's config (e.g. trim_start=0, trim_end=KEY_TRIM_END).
    """
    if version is None:
        version = get_gofasta_version()

    q = shlex.quote
    if version[0] >= 2:
        return (f"gofasta sam toMultiAlign -s {q(samfile)} -T {int(threads)} "
                f"--start {int(trim_start) + 1} --end {int(trim_end)} --pad -o {q(outfile)}")
    return (f"gofasta sam toMultiAlign -s {q(samfile)} -t {int(threads)} --reference {q(reference)} "
            f"--trimstart {int(trim_start)} --trimend {int(trim_end)} --trim --pad -o {q(outfile)}")
