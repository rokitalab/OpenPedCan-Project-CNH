"""Tests of split_focal_cn.py (#211).

From the module directory:

    python3 -m pytest scripts/test_split_focal_cn.py
"""

import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

from split_focal_cn import split_call  # noqa: E402


def split(cnv_type, start, end, cnvkit, freec, chrom="chr2", ploidy=2, third=None,
          missing=(), third_caller="gatk"):
    """(start, end, CNVkit cell, Control-FREEC cell) of each row"""
    third = third or f"{start}:{end}:NA:0.5"
    fields = [chrom, str(start), str(end), third, cnvkit, freec, cnv_type, "BS_1"]
    rows = split_call(fields, ploidy, 3000, missing, third_caller)
    assert all(r[0] == chrom and r[6:] == [cnv_type, "BS_1"] for r in rows)
    # the rows cover the call without gaps
    assert [r[1] for r in rows] + [str(end)] == [str(start)] + [r[2] for r in rows]
    return [(int(r[1]), int(r[2]), r[4], r[5]) for r in rows]


def regions(rows):
    return [r[:2] for r in rows]


# MYCN in BS_4WSW3X49: 388 copies in CNVkit and 462 in Control-FREEC, in a 72.5 Mb gain
MYCN_CNVKIT = "11751:15491713:3:0.52,15491713:16769068:388:7.59708,16769068:72531810:3:0.53"
MYCN_FREEC = "11751:15491655:3:NA,15491655:16768447:462:NA,16768447:72531810:3:NA"


def test_amplification_in_a_long_gain():
    rows = split("DUP", 11751, 72531810, MYCN_CNVKIT, MYCN_FREEC)
    assert regions(rows) == [(11751, 15491713), (15491713, 16768447), (16768447, 72531810)]
    # the segments are cut at the ends of the part
    assert rows[1][2:] == ("15491713:16768447:388:7.59708", "15491713:16768447:462:NA")
    assert rows[2][2] == "16768447:16769068:388:7.59708,16769068:72531810:3:0.53"


def test_deep_deletion_in_a_long_loss():
    cells = "0:21000000:1:-0.8,21000000:23000000:0:-4,23000000:39000000:1:-0.8"
    assert regions(split("DEL", 0, 39000000, cells, cells, "chr9")) == [
        (0, 21000000), (21000000, 23000000), (23000000, 39000000)]
    # not on chrY
    assert len(split("DEL", 0, 39000000, cells, cells, "chrY")) == 1


def test_both_callers_are_needed():
    gain = "11751:72531810:3:0.5"
    assert len(split("DUP", 11751, 72531810, MYCN_CNVKIT, gain)) == 1
    assert len(split("DUP", 11751, 72531810, gain, MYCN_FREEC)) == 1
    assert len(split("DUP", 11751, 72531810, "NULL", MYCN_FREEC)) == 1


def test_gatk_votes_only_for_a_missing_caller():
    # MYCN in BS_2X9EVKZ0: 259 copies in CNVkit, no Control-FREEC calls (over the limit)
    cnvkit = "13603660:15934700:3:0.5,15934701:16170739:259:7.01,16170740:16224551:137:6"
    gatk = "13603660:15934423:NA:0.6,15934424:16006423:NA:7.01,16006424:16224551:NA:0.6"
    call = ("DUP", 13603660, 16224551, cnvkit, "NULL")
    assert regions(split(*call, ploidy=4, third=gatk, missing={"freec"})) == [
        (13603660, 15934701), (15934701, 16006423), (16006423, 16224551)]
    # Manta has no vote, nor GATK when the tumor has both other callers
    assert len(split(*call, third=gatk, missing={"freec"}, third_caller="manta")) == 1
    assert len(split(*call, third=gatk)) == 1
    # GATK has a gain only
    assert len(split(*call, missing={"freec"})) == 1
    # one caller is left
    assert len(split(*call, third=gatk, missing={"freec", "cnvkit"})) == 1


def test_gatk_deep_deletion():
    freec = "0:21000000:1:NA,21000000:23000000:0:NA,23000000:39000000:1:NA"
    for log2, chrom, n in (("-3", "chr9", 3), ("-1.5", "chr9", 1), ("-3", "chrX", 1)):
        gatk = f"0:21000000:NA:-0.8,21000000:23000000:NA:{log2},23000000:39000000:NA:-0.8"
        assert len(split("DEL", 0, 39000000, "NULL", freec, chrom, third=gatk, missing={"cnvkit"})) == n


def test_amplification_is_relative_to_the_ploidy():
    cells = "0:1000000:4:0.5,1000000:2000000:6:1.5,2000000:9000000:4:0.5"
    assert len(split("DUP", 0, 9000000, cells, cells, ploidy=2)) == 3
    assert len(split("DUP", 0, 9000000, cells, cells, ploidy=3)) == 1
    # not on the sex chromosomes, or without a ploidy
    assert len(split("DUP", 0, 9000000, cells, cells, "chrX")) == 1
    assert len(split("DUP", 0, 9000000, cells, cells, ploidy=None)) == 1


def test_a_call_that_is_focal_as_a_whole_is_not_split():
    # the rest is under the size cutoff on one side, and has one caller on the other
    cnvkit, freec = "0:1000000:0:-4", "2000:500000:0:NA"
    row = split("DEL", 0, 1000000, cnvkit, freec, third="0:1000:NA:-4")
    assert row == [(0, 1000000, cnvkit, freec)]


def test_close_and_small_parts():
    # two amplified parts 8 kb apart are one part; a part of 3 kb is not split off
    cells = "0:100000:3:0.5,100000:200000:20:3,200000:208000:3:0.5,208000:300000:20:3,300000:900000:3:0.5"
    assert regions(split("DUP", 0, 900000, cells, cells)) == [(0, 100000), (100000, 300000), (300000, 900000)]
    cells = "0:100000:3:0.5,100000:103000:20:3,103000:900000:3:0.5"
    assert len(split("DUP", 0, 900000, cells, cells)) == 1


def test_a_focal_part_that_fills_the_call_drops_its_neighbors():
    # CDKN2A in BS_A79S84KJ: the 23 Mb segment that starts at the end of the call
    # must not set its copy number
    cnvkit = "10001:21766526:1:-0.6,21766527:22348612:0:-20.7,22348613:45514339:1:-0.5"
    gatk = "21766514:22348713:NA:-29"
    rows = split("DEL", 21766514, 22348713, cnvkit, "NULL", chrom="chr9", third=gatk, missing={"freec"})
    assert regions(rows) == [(21766514, 22348713)]
    lengths = {s.split(":")[2]: int(s.split(":")[1]) - int(s.split(":")[0]) for s in rows[0][2].split(",")}
    assert lengths["0"] > lengths["1"]
