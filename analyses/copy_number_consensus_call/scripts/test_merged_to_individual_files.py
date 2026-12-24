"""Regression tests of the --maxcnvs limit of merged_to_individual_files.py (#208).

Manta is counted as DEL/DUP events (distinct AnnotSV_ID whose SV_type contains
DEL or DUP), the other callers as rows. Runs the script on small synthetic
inputs. From the module directory:

    python3 -m pytest scripts/test_merged_to_individual_files.py
"""

import os
import subprocess
import sys

import pandas as pd
import pytest
import yaml

SCRIPT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "merged_to_individual_files.py")
MAXCNVS = 2500


## The first 17 columns of the release Manta table, in order (manta_filter of
## run_consensus.py reads columns 2-6, 12 and 17 by number), then the tumor ID
MANTA_COLUMNS = [
    "AnnotSV_ID", "SV_chrom", "SV_start", "SV_end", "SV_length", "SV_type",
    "Samples_ID", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO", "FORMAT",
    "Normal", "Tumor", "Annotation_mode", "Kids.First.Biospecimen.ID.Tumor",
]


def manta_rows(tumor, sv_type, n_events, split_per_event=0, start_id=0):
    ## n_events SVs of one type, each with one "full" row and split_per_event
    ## "split" rows (one per gene), as in the AnnotSV table
    rows = []
    for i in range(start_id, start_id + n_events):
        for mode in ["full"] + ["split"] * split_per_event:
            row = dict.fromkeys(MANTA_COLUMNS, ".")
            row.update({
                "AnnotSV_ID": f"{tumor}_{sv_type}_{i}",
                "SV_chrom": "1",
                "SV_start": str(10000 * i + 1),
                "SV_end": str(10000 * i + 5001),
                "SV_length": "5000",
                "SV_type": sv_type,
                "FILTER": "PASS",
                "Annotation_mode": mode,
                "Kids.First.Biospecimen.ID.Tumor": tumor,
            })
            rows.append(row)
    return rows


@pytest.fixture(scope="module")
def run(tmp_path_factory):
    d = tmp_path_factory.mktemp("maxcnvs")
    manta_tumors = {
        # ~100 DEL/DUP events, each with 3 split rows, plus 3,000 BND rows: kept
        "T_SPLIT": manta_rows("T_SPLIT", "DEL", 50, 3)
        + manta_rows("T_SPLIT", "DUP", 50, 3)
        + manta_rows("T_SPLIT", "BND", 3000),
        # exactly 2,500 DEL/DUP events: kept (<=)
        "T_2500": manta_rows("T_2500", "DEL", 1250) + manta_rows("T_2500", "DUP", 1250),
        # 2,501: dropped
        "T_2501": manta_rows("T_2501", "DEL", 1251) + manta_rows("T_2501", "DUP", 1250),
        # DUP:TANDEM counts as a duplication: 2,500 DEL + 1 DUP:TANDEM is dropped
        "T_TANDEM": manta_rows("T_TANDEM", "DEL", 2500) + manta_rows("T_TANDEM", "DUP:TANDEM", 1),
        # BND only: rows but no DEL/DUP event, so uncalled
        "T_BND": manta_rows("T_BND", "BND", 3000),
        # no Manta rows: uncalled
        "T_NONE": [],
    }
    gatk_tumors = {"G_OK": 10, "G_OVER": MAXCNVS + 1}
    tumors = list(manta_tumors) + list(gatk_tumors)

    pd.DataFrame({
        "Kids_First_Biospecimen_ID": tumors,
        "Kids_First_Participant_ID": [f"PT_{t}" for t in tumors],
        "experimental_strategy": "WGS",
        "sample_type": "Tumor",
        "germline_sex_estimate": "Female",
        "reported_gender": "Female",
        # none for the last tumor; "3.0" as written from a column with missing values
        "tumor_ploidy": ["3.0"] + ["2"] * (len(tumors) - 2) + [""],
    }).to_csv(d / "histologies.tsv", sep="\t", index=False)

    pd.DataFrame(
        [r for rows in manta_tumors.values() for r in rows], columns=MANTA_COLUMNS
    ).to_csv(d / "manta.tsv", sep="\t", index=False)

    pd.DataFrame([
        {"BS_ID": t, "chrom": "chr1", "start": str(i * 10000), "end": str(i * 10000 + 5000)}
        for t, n in gatk_tumors.items() for i in range(n)
    ]).to_csv(d / "gatk.tsv", sep="\t", index=False)

    pd.DataFrame({
        "ID": tumors, "chrom": "chr1", "loc.start": "1", "loc.end": "100000",
        "seg.mean": "0.5", "copy.num": "3",
    }).to_csv(d / "cnvkit.tsv", sep="\t", index=False)

    pd.DataFrame({"Kids_First_Biospecimen_ID": tumors, "chr": "chr1"}).to_csv(
        d / "freec.tsv", sep="\t", index=False
    )

    subprocess.run(
        [sys.executable, SCRIPT,
         "--gatk", str(d / "gatk.tsv"), "--manta", str(d / "manta.tsv"),
         "--cnvkit", str(d / "cnvkit.tsv"), "--freec", str(d / "freec.tsv"),
         "--histologies", str(d / "histologies.tsv"),
         "--config", str(d / "config.yaml"), "--scratch", str(d / "scratch"),
         "--uncalled", str(d / "uncalled.tsv"), "--maxcnvs", str(MAXCNVS)],
        check=True,
    )
    uncalled = pd.read_csv(d / "uncalled.tsv", sep="\t")
    return {
        "uncalled": set(zip(uncalled["sample"], uncalled["caller"])),
        "manta_dir": d / "scratch" / "manta_manta",
        "manta_tumors": manta_tumors,
        "tumors": tumors,
        "config": yaml.safe_load((d / "config.yaml").read_text()),
    }


def manta_file_rows(run, tumor):
    path = run["manta_dir"] / f"{tumor}.manta"
    return 0 if os.path.getsize(path) == 0 else len(pd.read_csv(path, sep="\t"))


@pytest.mark.parametrize("tumor", ["T_SPLIT", "T_2500"])
def test_kept_with_all_rows(run, tumor):
    assert (tumor, "manta") not in run["uncalled"]
    # all of the tumor's rows (every SV type, full and split) are written
    assert manta_file_rows(run, tumor) == len(run["manta_tumors"][tumor])


@pytest.mark.parametrize("tumor", ["T_2501", "T_TANDEM"])
def test_over_limit_dropped(run, tumor):
    assert (tumor, "manta") in run["uncalled"]
    assert manta_file_rows(run, tumor) == 0


@pytest.mark.parametrize("tumor", ["T_NONE", "T_BND"])
def test_no_cnvs_uncalled(run, tumor):
    assert (tumor, "manta") in run["uncalled"]
    assert manta_file_rows(run, tumor) == 0


def test_other_callers_counted_by_row(run):
    assert ("G_OVER", "gatk") in run["uncalled"]
    assert ("G_OK", "gatk") not in run["uncalled"]


def test_ploidy_in_the_config(run):
    ploidy = run["config"]["ploidy"]
    assert ploidy[run["tumors"][0]] == 3
    assert set(run["tumors"]) - set(ploidy) == {run["tumors"][-1]}
