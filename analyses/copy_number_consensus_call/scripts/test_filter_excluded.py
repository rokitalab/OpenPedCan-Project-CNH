"""Tests of filter_excluded.sh, with the module's own region files (#211).

From the module directory (needs bedtools):

    python3 -m pytest scripts/test_filter_excluded.py
"""

import os
import shutil
import subprocess

import pytest

MODULE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))

pytestmark = pytest.mark.skipif(shutil.which("bedtools") is None, reason="bedtools is not installed")


def filter_excluded(tmp_path, *cnvs):
    ## run the script on (chrom, start, end) deletions; return its rows
    path, out = tmp_path / "cnvs.bed", tmp_path / "filtered.bed"
    path.write_text("".join(f"{c}\t{s}\t{e}\t{e - s + 1}\t1\tNA\t-0.5\tDEL\n" for c, s, e in cnvs))
    subprocess.run(["bash", "scripts/filter_excluded.sh", str(path), str(out), "3000"],
                   check=True, cwd=MODULE)
    return [line.split("\t") for line in out.read_text().splitlines()]


def test_loss_from_the_immunoglobulin_region_keeps_smarcb1(tmp_path):
    # GATK's SMARCB1 loss of the ATRT BS_R5G3QP11, 52% in excluded regions: the
    # immunoglobulin lambda region (21990603-22947816) is cut out of it
    rows = filter_excluded(tmp_path, ("chr22", 21854787, 23956733))
    assert [(int(r[1]), int(r[2])) for r in rows] == [(21854787, 21990603), (22947816, 23956733)]
    assert [int(r[3]) for r in rows] == [int(r[2]) - int(r[1]) + 1 for r in rows]
    assert all(r[4:] == ["1", "NA", "-0.5", "DEL"] for r in rows)


def test_call_below_the_limit_is_not_cut(tmp_path):
    rows = filter_excluded(tmp_path, ("chr22", 21564222, 23937288))
    assert [(int(r[1]), int(r[2])) for r in rows] == [(21564222, 23937288)]


def test_calls_in_excluded_regions_are_removed(tmp_path):
    # inside the immunoglobulin region; a piece under the size cutoff; a segmental
    # duplication
    assert filter_excluded(tmp_path, ("chr22", 22000000, 22500000), ("chr22", 22900000, 22950000),
                           ("chr22", 21151091, 21443089)) == []


def test_every_immune_gene_region_is_excluded(tmp_path):
    # calls inside T-cell receptor beta and gamma, the distal immunoglobulin kappa
    # V genes, T-cell receptor alpha and immunoglobulin heavy
    assert filter_excluded(tmp_path, ("chr7", 142300000, 142800000), ("chr7", 38250000, 38350000),
                           ("chr2", 89400000, 90200000), ("chr14", 21700000, 22500000),
                           ("chr14", 105600000, 106800000)) == []


def test_region_files_agree():
    # cnv_excluded_regions.bed is prebuilt: it has to cover every region that
    # filter_excluded.sh cuts out
    def read(name):
        with open(os.path.join(MODULE, "ref", name)) as bed:
            return [(f[0], int(f[1]), int(f[2])) for f in (line.split("\t") for line in bed)]
    excluded = read("cnv_excluded_regions.bed")
    for chrom, start, end in read("immunoglobulin_regions.bed"):
        assert any(c == chrom and s <= start and e >= end for c, s, e in excluded)


def test_no_calls(tmp_path):
    assert filter_excluded(tmp_path) == []
