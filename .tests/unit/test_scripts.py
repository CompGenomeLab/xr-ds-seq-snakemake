"""
Unit tests of the workflow's own scripts. Each script is run the way the
rules run it, on small inputs whose expected output is worked out by hand.

    pytest .tests/unit
"""

import shutil
import subprocess
import sys
from pathlib import Path

import pytest

SCRIPTS = Path(__file__).resolve().parents[2] / "workflow" / "scripts"

PYRIMIDINE_DIMER = ".{4}(c|t|C|T){2}.{4}"
GUANINE_DIMER = ".{4}(g|G){2}.{4}"


def run_python(script, *args):
    return subprocess.run(
        [sys.executable, str(SCRIPTS / script), *map(str, args)],
        capture_output=True, text=True,
    )


def write(path, text):
    path.write_text(text)
    return path


################### idx2ron.py #################################################

def test_idx2ron_converts_fai_to_ron(tmp_path):
    fai = write(tmp_path / "genome.fa.fai",
                "chr1\t1000\t6\t60\t61\nchr2\t500\t1030\t60\t61\n")
    ron = tmp_path / "genome.ron"

    result = run_python("idx2ron.py", "-i", fai, "-o", ron)

    assert result.returncode == 0, result.stderr
    assert ron.read_text() == (
        "[\n"
        '(name: "chr1", start: 0, end: 1000),\n'
        '(name: "chr2", start: 0, end: 500),\n'
        "]"
    )


def test_idx2ron_fails_on_non_numeric_length(tmp_path):
    fai = write(tmp_path / "genome.fa.fai", "chr1\tlong\t6\t60\t61\n")

    result = run_python("idx2ron.py", "-i", fai, "-o", tmp_path / "genome.ron")

    assert result.returncode != 0


################### fa2bedByChoosingReadMotifs.py ##############################

# Headers in the format of `bedtools getfasta -s`.
READS = (
    ">chr1:100-110(+)\nAAAATTAAAA\n"
    ">chr1:200-210(-)\nAAAACTAAAA\n"
    ">chr2:300-310(+)\nAAAAGGAAAA\n"
    ">chr2:400-410(+)\nAAAAAAAAAA\n"
)


@pytest.mark.parametrize("motif, expected", [
    (PYRIMIDINE_DIMER, [
        "chr1\t100\t110\t.\t.\t+",
        "chr1\t200\t210\t.\t.\t-",
    ]),
    (GUANINE_DIMER, [
        "chr2\t300\t310\t.\t.\t+",
    ]),
    (".{10}", [
        "chr1\t100\t110\t.\t.\t+",
        "chr1\t200\t210\t.\t.\t-",
        "chr2\t300\t310\t.\t.\t+",
        "chr2\t400\t410\t.\t.\t+",
    ]),
], ids=["pyrimidine", "guanine", "any"])
def test_fa2bed_keeps_reads_with_motif(tmp_path, motif, expected):
    fasta = write(tmp_path / "reads.fa", READS)
    bed = tmp_path / "reads.bed"

    result = run_python("fa2bedByChoosingReadMotifs.py",
                        "-i", fasta, "-o", bed, "-r", motif)

    assert result.returncode == 0, result.stderr
    assert bed.read_text().splitlines() == expected


def test_fa2bed_reads_records_across_buffer_boundaries(tmp_path):
    # The script reads the fasta in 400 KB chunks; enough records to span
    # several chunks must all be seen.
    n = 30000
    fasta = write(tmp_path / "reads.fa", "".join(
        f">chr1:{i}-{i + 10}(+)\nAAAATTAAAA\n" for i in range(n)))
    bed = tmp_path / "reads.bed"

    result = run_python("fa2bedByChoosingReadMotifs.py",
                        "-i", fasta, "-o", bed, "-r", PYRIMIDINE_DIMER)

    assert result.returncode == 0, result.stderr
    assert len(bed.read_text().splitlines()) == n


################### fa2kmerAbundanceTable.py ###################################

def read_table(path):
    lines = path.read_text().splitlines()
    header = lines[0].split("\t")
    rows = {line.split("\t")[0]: [int(x) for x in line.split("\t")[1:]]
            for line in lines[1:]}
    return header, rows


def test_kmer_table_counts_dinucleotides_by_position(tmp_path):
    fasta = write(tmp_path / "reads.fa", ">r1\nACGT\n>r2\nAAGT\n")
    table = tmp_path / "table.txt"

    result = run_python("fa2kmerAbundanceTable.py",
                        "-i", fasta, "-o", table, "-k", 2)

    assert result.returncode == 0, result.stderr
    header, rows = read_table(table)
    assert header == ["kmer", "1", "2", "3"]
    assert len(rows) == 16
    assert rows["AA"] == [1, 0, 0]
    assert rows["AC"] == [1, 0, 0]
    assert rows["AG"] == [0, 1, 0]
    assert rows["CG"] == [0, 1, 0]
    assert rows["GT"] == [0, 0, 2]
    assert sum(map(sum, rows.values())) == 6


def test_kmer_table_counts_nucleotides(tmp_path):
    fasta = write(tmp_path / "reads.fa", ">r1\nACGT\n>r2\nAAGT\n")
    table = tmp_path / "table.txt"

    result = run_python("fa2kmerAbundanceTable.py",
                        "-i", fasta, "-o", table, "-k", 1)

    assert result.returncode == 0, result.stderr
    header, rows = read_table(table)
    assert header == ["kmer", "1", "2", "3", "4"]
    assert rows == {
        "A": [2, 1, 0, 0],
        "C": [0, 1, 0, 0],
        "G": [0, 0, 2, 0],
        "T": [0, 0, 0, 2],
    }


def test_kmer_table_skips_ambiguous_bases(tmp_path):
    fasta = write(tmp_path / "reads.fa", ">r1\nANGT\n")
    table = tmp_path / "table.txt"

    result = run_python("fa2kmerAbundanceTable.py",
                        "-i", fasta, "-o", table, "-k", 2)

    assert result.returncode == 0, result.stderr
    _, rows = read_table(table)
    assert rows["GT"] == [0, 0, 1]
    assert sum(map(sum, rows.values())) == 1


################### filter_bed.sh ##############################################

BED = (
    "chr1\t100\t110\tr1\t0\t+\n"
    "chr1\t500\t510\tr2\t0\t-\n"
    "chrM\t100\t110\tr3\t0\t+\n"
)


def run_filter(tmp_path, regex, mappability=None):
    bed = write(tmp_path / "in.bed", BED)
    out = tmp_path / "out.bed"
    args = ["bash", str(SCRIPTS / "filter_bed.sh"), str(bed), str(out), regex]
    if mappability:
        args.append(str(mappability))
    result = subprocess.run(args, capture_output=True, text=True)
    return result, out


def test_filter_bed_keeps_lines_matching_regex(tmp_path):
    result, out = run_filter(tmp_path, "^chr[0-9]")

    assert result.returncode == 0, result.stderr
    assert [l.split("\t")[3] for l in out.read_text().splitlines()] == ["r1", "r2"]


def test_filter_bed_regex_keeping_everything(tmp_path):
    result, out = run_filter(tmp_path, "^")

    assert result.returncode == 0, result.stderr
    assert out.read_text() == BED


@pytest.mark.skipif(shutil.which("bedtools") is None, reason="needs bedtools")
def test_filter_bed_keeps_reads_fully_inside_mappable_regions(tmp_path):
    # r1 lies fully inside, r2 only partly.
    mappability = write(tmp_path / "map.bed", "chr1\t90\t120\nchr1\t505\t600\n")

    result, out = run_filter(tmp_path, "^", mappability)

    assert result.returncode == 0, result.stderr
    assert [l.split("\t")[3] for l in out.read_text().splitlines()] == ["r1"]
