################
# This script splits the merged CNV files of CNVkit, Control-FREEC and a third
# caller into one file per caller and sample, writes the config file of
# run_consensus.py (the samples and their third caller) and the table of sample-caller pairs that are not used (no calls or too many
# calls).
#
# The third caller of each WGS tumor is GATK when the tumor has GATK calls,
# and Manta (DEL and DUP structural variants) otherwise, so that each tumor
# gets one consensus call.
################

import argparse
import os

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
    help="samples with more than 2500 cnvs are set to blank",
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

# Read the copy number files and get the samples of each
caller_dfs = {}
samples = {}
for caller in ["gatk", "cnvkit", "freec"]:
    # use vars() to access args Namespace as dictionary
    my_df = pd.read_csv(vars(args)[caller], delimiter="\t", dtype=str)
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

bad_calls = []

## Loop through each sample and write a file of the sample's calls for
## CNVkit, Control-FREEC and its third caller
for sample in WGS_all_samples_to_run:
    for caller in ["cnvkit", "freec", third_caller[sample]]:
        # find the sample's rows; an empty table (with the header) if none
        export = caller_groups[caller].get(sample, caller_dfs[caller].iloc[0:0])

        ## Write cnvs to file if less than maxcnvs / otherwise empty file and add to bad_calls list
        with open(
            os.path.join(out_dirs[caller], sample + extensions[caller]), "w"
        ) as file_out:
            if export.shape[0] <= args.maxcnvs and export.shape[0] > 0:
                export.to_csv(file_out, sep="\t", index=False)
            else:
                bad_calls.append(sample + "\t" + caller + "\n")

## Make the config file of run_consensus.py. Write all of the sample names, each
## with its third caller, into the config file
with open(args.config, "w") as file:
    file.write("samples:" + "\n")
    for sample in WGS_all_samples_to_run:
        file.write("  " + str(sample) + ": " + third_caller[sample] + "\n")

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
