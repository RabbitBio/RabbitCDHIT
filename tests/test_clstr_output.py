#!/usr/bin/env python3
"""Check the native .clstr writer. Run with Python 3 on at least 4 available CPUs.

    python3 tests/test_clstr_output.py [extracted-package-or-build-directory]

A source build requires its matching mpirun in PATH. A binary package uses its
own launcher. The source tree provides the seven-protein fixture.
"""
import json
import os
from pathlib import Path
import re
import subprocess
import sys
import tempfile


def read_fasta(path):
    sequences = {}
    name = None
    for line in path.read_text().splitlines():
        if line.startswith(">"):
            name = line[1:].split()[0]
            assert name not in sequences, (path, name)
            sequences[name] = ""
        elif line.strip():
            sequences[name] += line.strip()
    return sequences


def check_clusters(prefix, sequences, expected):
    members = {}
    representatives = {}
    for line in prefix.with_suffix(".clstr").read_text().splitlines():
        if line.startswith(">Cluster "):
            header = ">Cluster {}".format(len(members))
            assert line == header, "expected {!r}, found {!r}".format(header, line)
            cluster = len(members)
            members[cluster] = []
            continue
        match = re.fullmatch(r"(\d+)\s+(\d+)aa, >([^ ]+)\.\.\. (.*)", line)
        assert match is not None, "invalid .clstr record: {!r}".format(line)
        index, length, name, detail = match.groups()
        assert int(index) == len(members[cluster]), "non-consecutive member index in " + line
        assert int(length) == len(sequences[name]), line
        members[cluster].append(name)
        if detail == "*":
            assert cluster not in representatives, "extra representative in " + line
            representatives[cluster] = name
    assert len(members) == len(expected), members
    for cluster, names in members.items():
        representative = representatives[cluster]
        assert sorted(names) == sorted(expected[representative]), (representative, names)
    observed_fasta = read_fasta(prefix.with_suffix(".txt"))
    assert observed_fasta == {name: sequences[name] for name in expected}, observed_fasta


def run_case(bin_dir, launcher, input_path, expected, threads, work):
    work.mkdir()
    pre = work / "preprocessed"
    subprocess.run([
        str(bin_dir / "cdhit-preprocess"), "-i", str(input_path), "-N", "1",
        "-NT", str(2 * threads), "-T", "1", "-ST", str(threads), "-nT", str(threads),
        "-tmp", str(work / "sort"), "-pre_out", str(pre),
    ], cwd=str(work), check=True)
    config = json.loads((pre / "info.json").read_text())["info"]
    assert (config["total_mpi_num"], config["threads_per_rank"]) == (2, threads), config
    prefix = work / "clusters"
    # Place several OpenMP threads in each rank, including with MPI launchers
    # that bind individual ranks to one core by default.
    mpi_env = dict(os.environ, OMPI_MCA_hwloc_base_binding_policy="none", I_MPI_PIN="0")
    run = subprocess.run(launcher + [
        "-np", "2", str(bin_dir / "cdhit-mpi"), "-i", str(pre), "-o", str(prefix),
        "-T", str(threads), "-c", "0.9", "-fo", "1", "-g", "1",
    ], cwd=str(work), env=mpi_env, stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
        universal_newlines=True, timeout=90)
    assert run.returncode == 0, run.stdout
    assert "Warning: total number of CPUs in the system" not in run.stdout, run.stdout
    check_clusters(prefix, read_fasta(input_path), expected)


def main():
    if len(os.sched_getaffinity(0)) < 4:
        sys.exit("Need at least four available logical CPUs to exercise this regression")
    source_root = Path(__file__).resolve().parents[1]
    root = Path(sys.argv[1]).resolve() if len(sys.argv) == 2 else source_root
    fixture = source_root / "examples" / "proteins.fa"
    bin_dir = root / "bin" if (root / "bin" / "cdhit-mpi").exists() else root
    if (bin_dir / "mpirun").exists():
        launcher = [str(bin_dir / "mpirun"), "-rmk", "user", "-launcher", "fork",
                    "-hosts", "127.0.0.1", "-localhost", "127.0.0.1", "-iface", "lo"]
    else:
        launcher = ["mpirun"]
    expected = {
        "a_ref": ["a_ref", "a_duplicate", "a_variant"],
        "b_ref": ["b_ref", "b_duplicate", "b_variant"],
        "c_ref": ["c_ref"],
    }
    with tempfile.TemporaryDirectory() as temp:
        work = Path(temp)
        run_case(bin_dir, launcher, fixture, expected, 1, work / "serial-writer")
        run_case(bin_dir, launcher, fixture, expected, 4, work / "parallel-writer")
        # A group spanning every proposed split and fewer records than threads.
        sequence = read_fasta(fixture)["a_ref"]
        identical = work / "identical.fa"
        identical.write_text(">first\n{}\n>copy\n{}\n".format(sequence, sequence))
        run_case(bin_dir, launcher, identical, {"first": ["first", "copy"]},
                 4, work / "single-cluster")
    print("PASS: native .clstr headers, member indices, memberships and representatives")


if __name__ == "__main__":
    main()
