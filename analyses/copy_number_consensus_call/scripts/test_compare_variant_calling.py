"""Tests of the pair comparison in compare_variant_calling_updated.py (#211).

A consensus CNV covers only the regions that both callers of a pair cover.
Runs the script on small synthetic inputs. From the module directory:

    python3 -m pytest scripts/test_compare_variant_calling.py
"""

import os
import subprocess
import sys

SCRIPT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "compare_variant_calling_updated.py")
MB = 1000000


def compare(tmp_path, **callers):
    ## run the script on {caller: [(start, end), ...]} (chr1 deletions) and
    ## return the consensus rows of each pair
    argv = [sys.executable, SCRIPT, "--sample", "S1"]
    for caller in ("gatk", "cnvkit", "freec"):
        path = tmp_path / (caller + ".bed")
        path.write_text("".join(
            f"chr1\t{s}\t{e}\t{s}:{e}:1:-1,\tDEL\n" for s, e in callers.get(caller, [])))
        argv += ["--" + caller, str(path)]
    pairs = ("gatk_cnvkit", "gatk_freec", "cnvkit_freec")
    for pair in pairs:
        argv += ["--" + pair, str(tmp_path / pair)]
    subprocess.run(argv, check=True)
    return {pair: [line.split("\t") for line in (tmp_path / pair).read_text().splitlines()]
            for pair in pairs}


def intervals(rows):
    return [(int(r[1]), int(r[2])) for r in rows]


def test_long_call_does_not_bridge_small_calls(tmp_path):
    small = [(20 * MB, 21 * MB), (60 * MB, 61 * MB), (140 * MB, 141 * MB)]
    rows = compare(tmp_path, gatk=[(10 * MB, 170 * MB)], cnvkit=small)["gatk_cnvkit"]
    assert intervals(rows) == small
    # each row has the long call and only its own small call; NULL for freec
    for row, (s, e) in zip(rows, small):
        assert row[3] == f"{10 * MB}:{170 * MB}:1:-1"
        assert row[4] == f"{s}:{e}:1:-1"
        assert row[5:9] == ["NULL", "DEL", "S1", "gatk_cnvkit"]


def test_same_regions_whichever_caller_is_long(tmp_path):
    small = [(20 * MB, 21 * MB), (60 * MB, 61 * MB)]
    rows = compare(tmp_path, cnvkit=small, freec=[(10 * MB, 170 * MB)])["cnvkit_freec"]
    assert intervals(rows) == small
    assert rows[0][3] == "NULL"


def test_reciprocal_overlap_gives_the_common_region(tmp_path):
    rows = compare(tmp_path, gatk=[(0, 10 * MB)], freec=[(4 * MB, 14 * MB)])["gatk_freec"]
    assert intervals(rows) == [(4 * MB, 10 * MB)]


def test_pairs_below_the_overlap_limits_give_no_call(tmp_path):
    # 40% of each covered; CNVs that only touch
    out = compare(tmp_path, gatk=[(0, 10 * MB)], cnvkit=[(6 * MB, 16 * MB)], freec=[(10 * MB, 11 * MB)])
    assert out["gatk_cnvkit"] == []
    assert out["gatk_freec"] == []


def test_contained_call_is_kept_when_its_neighbor_runs_far_beyond(tmp_path):
    # the SMARCB1 region of BS_3V7ZNBTG: together the CNVkit calls are 25%
    # covered, the first two alone completely; the third (6% of it) is not kept
    inside = [(18949875, 21132049), (21564222, 23937288)]
    rows = compare(tmp_path, gatk=[(16917764, 25244782)],
                   cnvkit=inside + [(24015777, 42503218)])["gatk_cnvkit"]
    assert intervals(rows) == inside
