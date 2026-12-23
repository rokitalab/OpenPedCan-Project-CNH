################
# Run the copy number consensus of every sample in the config file written by
# merged_to_individual_files.py (this replaces the former Snakemake pipeline).
#
# Each sample's steps run in one worker, in order, with the same commands as
# the former Snakefile rules (awk, sort and bedtools) and the same Python
# scripts, run in the worker's interpreter (runpy) in place of a new Python
# process for every call. Samples run in parallel (one worker per core), then
# all samples are combined as before:
#   per sample: filter each caller's calls (freec_filter, cnvkit_filter, and
#     gatk_filter or manta_filter) -> remove calls in excluded regions
#     (filter_excluded) -> merge calls within 10 kb (first_merge) -> restructure
#     columns (restructure_column) -> pairwise consensus (compare_cnv_methods)
#     -> merge pairs (combine_merge_paired_cnv) -> resolve dups inside dels
#     and vice versa (remove_inset_calls) -> neutral regions (neutral_regions)
#   all samples: results/cnv_neutral.bed (merge_neutral),
#     results/cnv_consensus.tsv.gz (merge_all, clean_output) and
#     results/cnv-consensus.seg.gz (make_segfile)
# The intermediate files keep their names and places in the scratch directory.
#
# Usage (from the module directory):
#   python3 scripts/run_consensus.py --config <consensus_config.yaml> [--cores N]
################

import argparse
import contextlib
import gzip
import multiprocessing
import os
import runpy
import subprocess
import sys

import yaml

parser = argparse.ArgumentParser(description="Run the copy number consensus of each sample")
parser.add_argument("--config", required=True,
                    help="config file written by merged_to_individual_files.py")
parser.add_argument("--cores", type=int, default=os.cpu_count(),
                    help="number of samples to run at a time (default: all cores)")
args = parser.parse_args()

with open(args.config) as f:
    config = yaml.safe_load(f)

samples = list(config["samples"])  # the config order (sorted)
third_caller = config["samples"]
male = set(config.get("male") or [])
scratch_loc = config["scratch"] + "/"
scripts = config["scripts"]
SIZE_CUTOFF = str(config["size_cutoff"])
FREEC_PVAL = str(config["freec_pval"])
interim = scratch_loc + "interim/"
endpoints = scratch_loc + "endpoints/"


def sh(command):
    ## run a command as Snakemake did: bash in strict mode
    subprocess.run("set -euo pipefail; " + command, shell=True, check=True,
                   executable="/bin/bash")


def check_two_callers(path):
    ## every consensus call must have segments of two or more callers inside it
    ## (columns 4-6: "NULL" or empty when a caller has none) (#211)
    with gzip.open(path, "rt") as f:
        next(f)
        for line in f:
            fields = line.rstrip("\n").split("\t")
            if sum(calls not in ("", "NULL") for calls in fields[3:6]) < 2:
                raise ValueError("Consensus call with fewer than two callers: " + line)


def run_script(script, argv, stdout_file=None):
    ## run one of the module's Python scripts in this interpreter, with the
    ## given command line arguments (and its standard output to a file)
    sys.argv = [script] + argv
    path = os.path.join(scripts, script)
    if stdout_file is None:
        runpy.run_path(path, run_name="__main__")
    else:
        with open(stdout_file, "w") as out, contextlib.redirect_stdout(out):
            runpy.run_path(path, run_name="__main__")
            sys.stdout.flush()


#########################      FILTER STEP FOR THE CALL METHODS ####################################
## The end result of each filter has 8 columns
## | chr# | start | end | CNV_length | copy_numbers | pval | seg.mean | CNV type |

def freec_filter(sample):
    ## column 6 is loss/gain; keep the calls longer than SIZE_CUTOFF with a
    ## p-value below FREEC_PVAL; sort; tab-separate
    events = scratch_loc + "freec_freec/" + sample + str(config["freec_ext"])
    for word, cnv_type, dupdel in (("loss", "DEL", "del"), ("gain", "DUP", "dup")):
        sh("awk '$6~/" + word + "/ {print \"chr\"$2,$3,$4,($4-$3 + 1),$5,$9,\"NA\",\"" + cnv_type + "\"}' " + events +
           " | awk '{if ($4 > " + SIZE_CUTOFF + " && $6 < " + FREEC_PVAL + "){print}}' "
           " | sort -k1,1 -k2,2n "
           " | tr [:blank:] '\t' > " + interim + sample + ".freec." + dupdel + ".bed")


def cnvkit_filter(sample):
    ## column 7 is the copy number (< 2 loss, > 2 gain); NA for the p-value;
    ## keep the calls longer than SIZE_CUTOFF; sort; tab-separate.
    ## In male tumors chrX and chrY have 1 copy (#195): there the test is
    ## against 1 (merged_to_individual_files.py corrected the chrX copy number)
    events = scratch_loc + "cnvkit_cnvkit/" + sample + str(config["cnvkit_ext"])
    if sample in male:
        tests = (("$7<(($2==\"chrX\"||$2==\"chrY\")?1:2)", "DEL", "del"),
                 ("$7>(($2==\"chrX\"||$2==\"chrY\")?1:2)", "DUP", "dup"))
    else:
        tests = (("$7<2", "DEL", "del"), ("$7>2", "DUP", "dup"))
    for test, cnv_type, dupdel in tests:
        sh("awk '" + test + " {print $2,$3,$4,($4-$3 + 1),$7,\"NA\",$6,\"" + cnv_type + "\"}' " + events +
           " | awk '{if ($4 > " + SIZE_CUTOFF + "){print}}' "
           " | sort -k1,1 -k2,2n "
           " | tr [:blank:] '\t' > " + interim + sample + ".cnvkit." + dupdel + ".bed")


def gatk_filter(sample):
    ## column 7 is -/+ (loss/gain); NA for copy number and p-value; keep the
    ## calls longer than SIZE_CUTOFF; sort; tab-separate
    events = scratch_loc + "gatk_gatk/" + sample + str(config["gatk_ext"])
    for test, cnv_type, dupdel in (("$7~/\\-/", "DEL", "del"), ("$7~/\\+/", "DUP", "dup")):
        sh("awk '" + test + " {print $2,$3,$4,($4-$3 + 1),\"NA\",\"NA\",$6,\"" + cnv_type + "\"}' " + events +
           " | awk '{if ($4 > " + SIZE_CUTOFF + "){print}}' "
           " | sort -k1,1 -k2,2n "
           " | tr [:blank:] '\t' > " + interim + sample + ".gatk." + dupdel + ".bed")


def manta_filter(sample):
    ## column 6 is the SV type (DEL/DUP); keep the calls that PASS all filters
    ## (column 12) and are longer than SIZE_CUTOFF (column 5, the SV length);
    ## NA for copy number, p-value and seg.mean; sort; tab-separate.
    ## Only the "full" AnnotSV row of each SV (column 17, Annotation_mode): the
    ## "split" rows, one per overlapped gene, repeat the SV (#208). The column
    ## numbers are checked in merged_to_individual_files.py
    events = scratch_loc + "manta_manta/" + sample + str(config["manta_ext"])
    for cnv_type, dupdel in (("DEL", "del"), ("DUP", "dup")):
        sh("awk -F'\\t' '$17 == \"full\" && $6~/" + cnv_type + "/ {len=($5<0)?-$5:$5; if (len > " + SIZE_CUTOFF +
           " && $12 == \"PASS\") {print \"chr\"$2,$3,$4,len,\"NA\",\"NA\",\"NA\",$6}}' " + events +
           " | sort -k1,1 -k2,2n "
           " | tr [:blank:] '\t' > " + interim + sample + ".manta." + dupdel + ".bed")


CALLER_FILTERS = {"freec": freec_filter, "cnvkit": cnvkit_filter,
                  "gatk": gatk_filter, "manta": manta_filter}


def filter_merge_restructure(sample, caller, dupdel):
    base = interim + sample + "." + caller + "." + dupdel
    ## filter_excluded: remove the calls that overlap the excluded regions by
    ## 50% or more, but keep their pieces outside the immunoglobulin, T-cell
    ## receptor and HLA regions
    sh("bash " + os.path.join(scripts, "filter_excluded.sh") + " " + base + ".bed " +
       base + ".filtered.bed " + SIZE_CUTOFF)
    ## first_merge: merge the calls within 10,000 bp, keeping columns 2 (start),
    ## 3 (end), 5 (copy number), 7 (seg.mean) and 8 (CNV type)
    sh("if [ -s " + base + ".filtered.bed ]; then "
       "sort -k1,1 -k2,2n " + base + ".filtered.bed"
       " | bedtools merge -i stdin -d 10000 -c 2,3,5,7,8 -o collapse,collapse,collapse,collapse,distinct"
       " > " + base + ".filtered2.bed; "
       "else touch " + base + ".filtered2.bed; fi")
    ## restructure_column
    run_script("restructure_column.py", ["--file", base + ".filtered2.bed"],
               stdout_file=base + ".filtered3.bed")


def run_sample(sample):
    third = third_caller[sample]
    callers = ["cnvkit", "freec", third]
    for caller in callers:
        CALLER_FILTERS[caller](sample)
        for dupdel in ("del", "dup"):
            filter_merge_restructure(sample, caller, dupdel)

    for dupdel in ("dup", "del"):
        s = interim + sample + "."
        ## compare_cnv_methods: the third caller (GATK or Manta) takes the
        ## "gatk" place of the script
        run_script("compare_variant_calling_updated.py",
                   ["--gatk", s + third + "." + dupdel + ".filtered3.bed",
                    "--cnvkit", s + "cnvkit." + dupdel + ".filtered3.bed",
                    "--freec", s + "freec." + dupdel + ".filtered3.bed",
                    "--gatk_cnvkit", s + "third_cnvkit." + dupdel + ".bed",
                    "--gatk_freec", s + "third_freec." + dupdel + ".bed",
                    "--cnvkit_freec", s + "cnvkit_freec." + dupdel + ".bed",
                    "--sample", sample])
        ## combine_merge_paired_cnv: merge the three pairs (non-empty files),
        ## collapsing columns 4-6 (the calls of each caller) and 9 (file
        ## names), distinct for 7 (CNV type) and 8 (sample)
        pairs = [s + p + "." + dupdel + ".bed" for p in ("third_cnvkit", "third_freec", "cnvkit_freec")]
        non_empty = [p for p in pairs if os.path.getsize(p) > 0]
        merged = s + dupdel + ".merged.bed"
        if non_empty:
            sh("cat " + " ".join(non_empty) +
               " | sort -k1,1 -k2,2n"
               " | bedtools merge -c 4,5,6,7,8,9 -o collapse,collapse,collapse,distinct,distinct,collapse"
               " > " + merged)
        else:
            open(merged, "w").close()

    ## remove_inset_calls: split dups at dels inside them and vice versa
    dup_in = interim + sample + ".dup.merged.bed"
    del_in = interim + sample + ".del.merged.bed"
    dup_out = endpoints + sample + ".dup.merged.final.bed"
    del_out = endpoints + sample + ".del.merged.final.bed"
    dupdel_diff = interim + sample + ".dup-del.bed"
    deldup_diff = interim + sample + ".del-dup.bed"
    deldup_intersect = interim + sample + ".deldup_intersect.bed"
    del_intersect = interim + sample + ".del_intersect.bed"
    dup_intersect = interim + sample + ".dup_intersect.bed"
    side = [dupdel_diff, deldup_diff, deldup_intersect, del_intersect, dup_intersect]
    if os.path.getsize(dup_in) > 0 and os.path.getsize(del_in) > 0:
        sh("bedtools subtract -a " + dup_in + " -b " + del_in + " > " + dupdel_diff + "; "
           "bedtools subtract -a " + del_in + " -b " + dup_in + " > " + deldup_diff + "; "
           "bedtools intersect -a " + dup_in + " -b " + del_in + " > " + deldup_intersect + "; "
           "bedtools intersect -f 1 -r -a " + dup_in + " -b " + deldup_intersect + " > " + dup_intersect + "; "
           "bedtools intersect -f 1 -r -a " + del_in + " -b " + deldup_intersect + " > " + del_intersect + "; "
           "cat " + dupdel_diff + " " + dup_intersect + " > " + dup_out + "; "
           "cat " + deldup_diff + " " + del_intersect + " > " + del_out)
    else:
        ## only dups, only dels, or neither: copy the non-empty one
        for src, dest in ((dup_in, dup_out), (del_in, del_out)):
            if os.path.getsize(src) > 0:
                sh("cp " + src + " " + dest)
            else:
                open(dest, "w").close()
        for f in side:
            open(f, "w").close()

    ## neutral_regions: the callable regions without a dup or del call, with
    ## the sample name
    sh("bedtools subtract -a ref/cnv_callable.bed -b " + dup_out +
       " | bedtools subtract -a stdin -b " + del_out +
       " | sed 's/$/\t" + sample + "/' > " + endpoints + sample + ".neutral.bed")
    return sample


if __name__ == "__main__":
    os.makedirs(interim, exist_ok=True)
    os.makedirs(endpoints, exist_ok=True)
    os.makedirs("results", exist_ok=True)

    ## the excluded and callable regions (generate_excluded and
    ## generate_callable), when they are missing
    if not os.path.exists("ref/cnv_excluded_regions.bed"):
        sh("cat ref/telomeres.bed ref/centromeres.bed ref/heterochromatin.bed "
           "ref/immunoglobulin_regions.bed ref/segmental_dups.bed"
           " | cut -f 1-3 | sort -k1,1 -k2,2n | bedtools merge > ref/cnv_excluded_regions.bed")
    if not os.path.exists("ref/cnv_callable.bed"):
        sh("awk '($3-$2) >= 200000' ref/cnv_excluded_regions.bed "
           "| bedtools complement -i stdin -g ref/hg38.chrom.sizes "
           "| grep -v '_' | grep -v 'chrM' > ref/cnv_callable.bed")

    ## the samples, one worker per core
    done = 0
    with multiprocessing.Pool(args.cores) as pool:
        for _ in pool.imap_unordered(run_sample, samples, chunksize=4):
            done += 1
            if done % 250 == 0 or done == len(samples):
                print(f"{done} of {len(samples)} samples done", flush=True)

    ## merge_neutral: the neutral regions of all samples, in the config order
    with open(scratch_loc + "neutral_files.txt", "w") as f:
        f.writelines(endpoints + s + ".neutral.bed\n" for s in samples)
    sh("xargs -a " + scratch_loc + "neutral_files.txt cat > results/cnv_neutral.bed")

    ## merge_all: a header, then columns 1-8 of the dup and del calls of each
    ## sample, in the config order
    with open(scratch_loc + "final_files.txt", "w") as f:
        f.writelines(endpoints + s + "." + d + ".merged.final.bed\n"
                     for s in samples for d in ("dup", "del"))
    combined = endpoints + "all_CNVs_combined.tsv"
    with open(combined, "w") as f:
        f.write("chrom\tstart\tend\tgatk_or_manta_CNVs\tcnvkit_CNVs\tfreec_CNVs\tCNV_type\tBiospecimen\n")
    sh("xargs -a " + scratch_loc + "final_files.txt cut -f 1-8 >> " + combined)

    ## clean_output, then give the focal amplifications and deep deletions
    ## inside a longer call their own call (#211)
    sh("python3 " + os.path.join(scripts, "remove_dup_NULL_overlap_entries.py") +
       " --file " + combined +
       " | python3 " + os.path.join(scripts, "split_focal_cn.py") + " --config " + args.config +
       " --uncalled results/uncalled_samples.tsv"
       " | gzip -n > results/cnv_consensus.tsv.gz")
    check_two_callers("results/cnv_consensus.tsv.gz")

    ## make_segfile
    sh("Rscript " + os.path.join(scripts, "bed_to_segfile.R") +
       " -i results/cnv_consensus.tsv.gz"
       " -n results/cnv_neutral.bed"
       " -u results/uncalled_samples.tsv"
       " -o results/cnv-consensus.seg.gz")
