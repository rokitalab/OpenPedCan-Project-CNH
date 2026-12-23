################
# This script splits the merged CNV files of CNVkit, Control-FREEC and a third
# caller into one file per caller and sample, writes the config file of
# run_consensus.py (the samples and their third caller) and the table of sample-caller pairs that are not used (no calls or too many
# calls).
#
# The third caller of each WGS tumor is GATK when the tumor has GATK calls,
# and Manta (DEL and DUP structural variants) otherwise, so that each tumor
# gets one consensus call.
#
# Male chrX (#195): the CNVkit copy numbers of male tumors (the participant's
# WGS germline sex estimate or, without one, reported gender; never a WXS or
# panel estimate; as in 01 and 02 of focal-cn-file-preparation)
# are corrected here as in 01-add-ploidy-cnvkit.Rmd of that module (#191): the
# KFDRC tasks halved them on chrX, so a normal male X had copy number 0. Outside
# the pseudoautosomal regions the copy number is round(2 * 2^log2), so a normal
# male X is 1; in them it is CNVkit's threshold call without the halving. chrY
# is left as it is (a normal male Y is 1). The config lists the male tumors, so
# that run_consensus.py tests their chrX and chrY CNVkit calls against 1 copy.
################

import argparse
import os

import numpy as np
import pandas as pd

## Define the callers and the extension to give the intermediate files
extensions = {
    "gatk": ".gatk",
    "manta": ".manta",
    "cnvkit": ".cnvkit",
    "freec": ".freec",
}

## Define the column that holds the sample ID in each of the merged files
id_headers = {
    "gatk": "BS_ID",
    "manta": "Kids.First.Biospecimen.ID.Tumor",
    "cnvkit": "ID",
    "freec": "Kids_First_Biospecimen_ID",
}

parser = argparse.ArgumentParser(
    description="""This script splits CNV files
                                                into one file per caller and sample,
                                                and writes the config file of run_consensus.py
                                                to the specified filename."""
)
parser.add_argument("--gatk", required=True, help="path to the gatk file")
parser.add_argument("--manta", required=True, help="path to the manta file")
parser.add_argument("--cnvkit", required=True, help="path to the cnvkit file")
parser.add_argument("--freec", required=True, help="path to the freec file")
parser.add_argument("--histologies", required=True, help="path to the histology file")
parser.add_argument("--config", required=True, help="path for the config file of run_consensus.py")
parser.add_argument("--scratch", required=True, help="directory for scratch files")
parser.add_argument(
    "--uncalled",
    required=True,
    help="path for the table of sample-caller outputs removed and not called for too many CNVs",
)
parser.add_argument(
    "--maxcnvs",
    type=int,
    default=2500,
    help="sample-caller pairs with more than this many CNVs (default 2500) are "
    "set to blank; Manta is counted as DEL/DUP events (distinct AnnotSV_ID), "
    "the other callers as rows",
)
parser.add_argument("--cnvsize", default=3000, help="cnv cutoff size in base pairs")
parser.add_argument("--freecp", default=0.01, help="p-value cutoff for freec")
parser.add_argument(
    "--chunksize",
    type=int,
    default=500000,
    help="number of rows of the manta file to read at a time",
)

args = parser.parse_args()
scratch_d = args.scratch

# Read histology file and get the WGS tumors
histologies = pd.read_csv(args.histologies, sep="\t", dtype=str)
WGS_all_samples = set(
    histologies[
        (histologies["experimental_strategy"] == "WGS")
        & (histologies["sample_type"] == "Tumor")
    ]["Kids_First_Biospecimen_ID"]
)
print(f"{len(WGS_all_samples)} WGS tumors in the histologies file")

def tumor_sex(histologies):
    ## The sex used for chrX and chrY, as fill_germline_sex() in
    ## focal-cn-file-preparation/util/germline-sex.R (change both together):
    ## only a germline sex estimate made from WGS is used. A tumor takes the
    ## estimate of a WGS sample (tumor or normal) of the same participant or,
    ## if there is none, reported_gender; a WXS or panel estimate is not used
    sex = histologies["germline_sex_estimate"]
    wgs_sex = histologies[
        (histologies["experimental_strategy"] == "WGS")
        & sex.isin(["Male", "Female"])
    ][["Kids_First_Participant_ID", "germline_sex_estimate"]].drop_duplicates()
    # one estimate per participant (the WGS samples must agree)
    assert not wgs_sex["Kids_First_Participant_ID"].duplicated().any()
    wgs_sex = histologies["Kids_First_Participant_ID"].map(
        wgs_sex.set_index("Kids_First_Participant_ID")["germline_sex_estimate"]
    )
    reported = histologies["reported_gender"].where(
        histologies["reported_gender"].isin(["Male", "Female"])
    )
    filled = sex.where(
        histologies["sample_type"] != "Tumor", wgs_sex.fillna(reported)
    )
    return dict(zip(histologies["Kids_First_Biospecimen_ID"], filled))


# The male WGS tumors (with the fallback above; other tumors are unchanged)
sex_of = tumor_sex(histologies)
male_samples = {s for s in WGS_all_samples if sex_of.get(s) == "Male"}
print(
    f"{len(male_samples)} male WGS tumors, "
    f"{sum(histologies.set_index('Kids_First_Biospecimen_ID').loc[sorted(male_samples), 'germline_sex_estimate'] != 'Male')}"
    " of them by the fallback"
)

# hg38 chrX pseudoautosomal regions (1-based ends of PAR1 and start of PAR2)
PAR1_END = 2781479
PAR2_START = 155701383


def cnvkit_threshold(log2):
    ## CNVkit's default threshold call (call -m threshold) for 2 copies
    return np.select(
        [log2 <= -1.1, log2 <= -0.25, log2 <= 0.2, log2 <= 0.7],
        [0, 1, 2, 3],
        default=np.ceil(2 * 2 ** log2),
    )


def correct_male_chrx(cnvkit_df):
    ## the copy number of male chrX, as in 01-add-ploidy-cnvkit.Rmd: a segment
    ## is outside the pseudoautosomal regions if its midpoint is
    log2 = cnvkit_df["seg.mean"].astype(float)
    mid = (cnvkit_df["loc.start"].astype(int) + cnvkit_df["loc.end"].astype(int)) / 2
    male_x = cnvkit_df["ID"].isin(male_samples) & (cnvkit_df["chrom"] == "chrX")
    non_par = male_x & (mid > PAR1_END) & (mid < PAR2_START)
    par = male_x & ~non_par
    # np.round rounds half to even, as R's round() in 01
    new = cnvkit_df["copy.num"].copy()
    new[non_par] = np.round(2 * 2 ** log2[non_par]).astype(int).astype(str)
    new[par] = cnvkit_threshold(log2[par]).astype(int).astype(str)
    changed = (new != cnvkit_df["copy.num"]).sum()
    print(f"CNVkit male chrX: {male_x.sum()} segments, {changed} copy numbers changed")
    cnvkit_df = cnvkit_df.copy()
    cnvkit_df["copy.num"] = new
    return cnvkit_df

# Read the copy number files and get the samples of each
caller_dfs = {}
samples = {}
for caller in ["gatk", "cnvkit", "freec"]:
    # use vars() to access args Namespace as dictionary
    my_df = pd.read_csv(vars(args)[caller], delimiter="\t", dtype=str)
    if caller == "cnvkit":
        my_df = correct_male_chrx(my_df)
    caller_dfs[caller] = my_df
    samples[caller] = set(my_df[id_headers[caller]])

# Read the manta file in chunks (it is large) and keep the rows of the WGS
# tumors without GATK calls, the only ones that use it
manta_wanted = WGS_all_samples - samples["gatk"]
samples["manta"] = set()
manta_chunks = []
for chunk in pd.read_csv(
    args.manta, delimiter="\t", dtype=str, chunksize=args.chunksize
):
    chunk_ids = chunk[id_headers["manta"]]
    samples["manta"].update(chunk_ids)
    manta_chunks.append(chunk[chunk_ids.isin(manta_wanted)])
caller_dfs["manta"] = pd.concat(manta_chunks)

## manta_filter of run_consensus.py reads the Manta columns by number (awk)
manta_columns = {2: "SV_chrom", 3: "SV_start", 4: "SV_end", 5: "SV_length",
                 6: "SV_type", 12: "FILTER", 17: "Annotation_mode"}
found_columns = dict(enumerate(caller_dfs["manta"].columns, start=1))
for number, name in manta_columns.items():
    assert found_columns.get(number) == name, (
        f"Manta column {number} is {found_columns.get(number, 'missing')}, "
        f"not {name}, as manta_filter in run_consensus.py expects"
    )

## Any sample with calls from any caller; a caller without calls for a sample
## gets an empty file for it
all_samples = set().union(*samples.values())

## Intersect WGS tumors with all_samples to run cnv consensus
WGS_all_samples_to_run = sorted(WGS_all_samples.intersection(all_samples))

## The third caller of each sample: GATK where there are GATK calls,
## otherwise Manta
third_caller = {
    sample: "gatk" if sample in samples["gatk"] else "manta"
    for sample in WGS_all_samples_to_run
}
n_manta = sum(caller == "manta" for caller in third_caller.values())
print(
    f"{len(WGS_all_samples_to_run)} WGS tumors to run: "
    f"{len(WGS_all_samples_to_run) - n_manta} with GATK, {n_manta} with Manta"
)

## Group the rows by sample once (in place of a search per sample)
caller_groups = {
    caller: dict(tuple(my_df.groupby(id_headers[caller], sort=False)))
    for caller, my_df in caller_dfs.items()
}

## Define and create the directories of the per sample files
out_dirs = {}
for caller in extensions.keys():
    my_dir = os.path.join(scratch_d, "_".join([caller, caller]))
    if not os.path.exists(my_dir):
        os.makedirs(my_dir)
    out_dirs[caller] = my_dir

def n_cnvs(caller, export):
    ## The number of CNVs of a sample's rows, compared with --maxcnvs (#208).
    ## CNVkit, Control-FREEC and GATK have one row per CNV. The Manta table is
    ## AnnotSV output: one "full" row per SV and one "split" row per gene it
    ## overlaps, and every SV type. So Manta counts its DEL and DUP events: the
    ## distinct AnnotSV_ID whose SV_type contains DEL or DUP (the substring,
    ## case-sensitive match of manta_filter in run_consensus.py; an empty
    ## SV_type is no match). Like the other callers, the count is taken before
    ## the caller's own filters (PASS and length)
    if caller != "manta":
        return export.shape[0]
    del_dup = export["SV_type"].str.contains("DEL|DUP", regex=True, na=False)
    return export.loc[del_dup, "AnnotSV_ID"].nunique()


bad_calls = []

## Loop through each sample and write a file of the sample's calls for
## CNVkit, Control-FREEC and its third caller
for sample in WGS_all_samples_to_run:
    for caller in ["cnvkit", "freec", third_caller[sample]]:
        # find the sample's rows; an empty table (with the header) if none
        export = caller_groups[caller].get(sample, caller_dfs[caller].iloc[0:0])

        ## Write all of the sample's rows if it has at least one and no more
        ## than maxcnvs CNVs (for Manta, DEL/DUP events: other SV types alone
        ## are not CNV calls); otherwise an empty file, and the pair goes in
        ## the bad_calls list
        with open(
            os.path.join(out_dirs[caller], sample + extensions[caller]), "w"
        ) as file_out:
            if 0 < n_cnvs(caller, export) <= args.maxcnvs:
                export.to_csv(file_out, sep="\t", index=False)
            else:
                bad_calls.append(sample + "\t" + caller + "\n")

## Make the config file of run_consensus.py. Write all of the sample names, each
## with its third caller, into the config file
with open(args.config, "w") as file:
    file.write("samples:" + "\n")
    for sample in WGS_all_samples_to_run:
        file.write("  " + str(sample) + ": " + third_caller[sample] + "\n")

    ## The male tumors: their chrX and chrY CNVkit calls are tested against
    ## 1 copy
    file.write("male:" + "\n")
    for sample in WGS_all_samples_to_run:
        if sample in male_samples:
            file.write("  - " + str(sample) + "\n")

    ## The tumor ploidy, for the amplifications of split_focal_cn.py
    ploidy_of = histologies.drop_duplicates("Kids_First_Biospecimen_ID").set_index(
        "Kids_First_Biospecimen_ID"
    )["tumor_ploidy"]
    file.write("ploidy:" + "\n")
    for sample in WGS_all_samples_to_run:
        if pd.notna(ploidy_of[sample]):
            file.write("  " + str(sample) + ": " + str(int(float(ploidy_of[sample]))) + "\n")

    ## Define the extension for the config file
    for caller in extensions.keys():
        file.write(caller + "_ext: " + extensions[caller] + "\n")

    ## Define location for python scripts and scratch
    file.write("scripts: " + os.path.dirname(os.path.realpath(__file__)) + "\n")
    file.write("scratch: " + scratch_d + "\n")

    ## Define the size cutoff and freec's pval cut off.
    file.write("size_cutoff: " + str(args.cnvsize) + "\n")
    file.write("freec_pval: " + str(args.freecp) + "\n")

## Write out the bad calls file
bad_calls.sort()
with open(args.uncalled, "w") as file:
    file.write("sample\tcaller\n")
    file.writelines(bad_calls)
