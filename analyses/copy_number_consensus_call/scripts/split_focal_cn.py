"""Give focal amplifications and deep deletions inside a longer consensus call
their own call (#211)

A consensus call gets one copy number, the median over its length, so MYCN with
400 copies inside a 72 Mb gain was a gain, and CDKN2A with 0 copies inside a 9p
loss was a loss. Where CNVkit and Control-FREEC both have the extreme copy
number, that part of the call is split off:

- DUP on an autosome: more than 2 * the normal copy number (the amplification of
  04-prepare-cn-file.R in focal-cn-file-preparation): CNVkit > 4 (its copy
  numbers are on a diploid scale) and Control-FREEC > 2 * tumor ploidy
- DEL, not on chrY: 0 copies in both. chrY is left out: its 0 copy segments are
  mostly in its repeated regions

GATK has the second vote when the tumor has no CNVkit or no Control-FREEC calls
(--uncalled, mostly tumors over the --maxcnvs limit), never in place of a caller
that the tumor has. It has no copy numbers, so its log2 ratio is used: above 1
(more than twice the normal copy number) for an amplification, below -2 for a
deep deletion, on the autosomes. Where a tumor has all three callers,
Control-FREEC confirms 80% of the amplified parts of CNVkit and GATK, and CNVkit
98% of those of Control-FREEC and GATK. Deep deletions agree less, hence the
stricter limit. Manta has neither, so it has no vote.

Many deep deletions under 100 kb are at common
germline deletions, where the tumor lost the other copy (chr8:39.4 Mb, LILRA3,
APOBEC3B); GATK does not show these.

Parts up to MERGE_DISTANCE apart are one part (as the calls of one caller), and
a part has to be longer than the size cutoff. What is left of the call on each
side is a call too, unless it is not longer than the size cutoff or has fewer
than two callers: then it stays with the focal part next to it. The calls cover
the same bases as before.

In the rows of a call with a focal part, the segments of the callers are cut at
the ends of the new call, so that its copy number and segment mean come from that
part only. This includes a call that is one focal part from end to end: it is not
split, but a long segment that only touches its end no longer sets its copy
number (CDKN2A in BS_A79S84KJ). The other rows are not changed.

Reads the consensus calls (remove_dup_NULL_overlap_entries.py) from standard
input and writes them to standard output:

    python3 scripts/split_focal_cn.py --config <consensus_config.yaml> \
        --uncalled results/uncalled_samples.tsv
"""

import argparse
import sys

import yaml

MERGE_DISTANCE = 10000
CNVKIT_AMPLIFIED = 4
GATK_AMPLIFIED = 1
GATK_DEEP_DELETION = -2
## the columns of a segment (start:end:copies:segmean)
COPIES, SEGMEAN = 2, 3


def merge(regions, distance=0):
    merged = []
    for start, end in sorted(regions):
        if merged and start <= merged[-1][1] + distance:
            merged[-1][1] = max(merged[-1][1], end)
        else:
            merged.append([start, end])
    return merged


def intersect(regions1, regions2):
    return [[max(s1, s2), min(e1, e2)]
            for s1, e1 in regions1 for s2, e2 in regions2 if max(s1, s2) < min(e1, e2)]


def cut_segments(cell, start, end):
    """the segments (start:end:copies:segmean) of one caller inside a region, cut
    at its ends"""
    segments = []
    for segment in cell.split(","):
        fields = segment.split(":")
        if len(fields) != 4:  # NULL or empty: no call of this caller
            continue
        seg_start, seg_end = max(int(fields[0]), start), min(int(fields[1]), end)
        if seg_start < seg_end:
            segments.append([seg_start, seg_end] + fields[2:])
    return segments


def focal_parts(votes, start, end, size_cutoff):
    """the parts of a call where both callers have the extreme copy number
    votes: for each of the two, its segments, the column to test and the test"""
    def focal(cell, column, is_focal):
        return merge([s[0], s[1]] for s in cut_segments(cell, start, end)
                     if s[column] not in ("NA", "") and is_focal(float(s[column])))
    both = intersect(*(focal(*vote) for vote in votes))
    return [p for p in merge(both, MERGE_DISTANCE) if p[1] - p[0] > size_cutoff]


def split_call(fields, ploidy, size_cutoff, missing=(), third="gatk"):
    """the rows of one consensus call (a list of its columns)
    missing: the callers without calls for the tumor; third: its third caller"""
    chrom, start, end, cnv_type = fields[0], int(fields[1]), int(fields[2]), fields[6]
    if cnv_type == "DEL" and chrom != "chrY":
        votes = {"cnvkit": (fields[4], COPIES, lambda cn: cn == 0),
                 "freec": (fields[5], COPIES, lambda cn: cn == 0),
                 "gatk": (fields[3], SEGMEAN, lambda log2: log2 < GATK_DEEP_DELETION)}
    elif cnv_type == "DUP" and chrom not in ("chrX", "chrY") and ploidy is not None:
        votes = {"cnvkit": (fields[4], COPIES, lambda cn: cn > CNVKIT_AMPLIFIED),
                 "freec": (fields[5], COPIES, lambda cn: cn > 2 * ploidy),
                 "gatk": (fields[3], SEGMEAN, lambda log2: log2 > GATK_AMPLIFIED)}
    else:
        return [fields]
    voters = [caller for caller in ("cnvkit", "freec") if caller not in missing]
    if len(voters) == 1 and third == "gatk" and chrom != "chrX":
        voters.append("gatk")
    if len(voters) < 2:
        return [fields]
    parts = focal_parts([votes[caller] for caller in voters], start, end, size_cutoff)
    if not parts:
        return [fields]

    def callers(region):
        return sum(bool(cut_segments(cell, *region)) for cell in fields[3:6])

    ## the rest of the call before, between and after the focal parts
    pieces, position = [], start
    for i, part in enumerate(parts + [[end, end]]):
        rest = [position, part[0]]
        if rest[1] - rest[0] > size_cutoff and callers(rest) >= 2:
            pieces.append(rest)
        elif pieces:
            pieces[-1][1] = part[0]  # stays with the focal part before it
        else:
            part = [start, part[1]]  # or with the first one
        if i < len(parts):
            pieces.append(list(part))
        position = part[1]

    rows = []
    for region in pieces:
        cells = [",".join(":".join(map(str, s)) for s in cut_segments(cell, *region)) or "NULL"
                 for cell in fields[3:6]]
        rows.append([chrom, str(region[0]), str(region[1])] + cells + fields[6:])
    return rows


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("--config", required=True,
                        help="config file written by merged_to_individual_files.py")
    parser.add_argument("--uncalled", required=True,
                        help="sample and caller of the calls that were left out")
    args = parser.parse_args()
    with open(args.config) as f:
        config = yaml.safe_load(f)

    missing = {}
    with open(args.uncalled) as f:
        next(f)
        for line in f:
            sample, caller = line.split()
            missing.setdefault(sample, set()).add(caller)

    sys.stdout.write(sys.stdin.readline())
    n_split = n_cut = 0
    for line in sys.stdin:
        fields = line.rstrip("\n").split("\t")
        sample = fields[7]
        rows = split_call(fields, config["ploidy"].get(sample), int(config["size_cutoff"]),
                          missing.get(sample, ()), config["samples"][sample])
        n_split += len(rows) > 1
        n_cut += len(rows) == 1 and rows[0] != fields
        for row in rows:
            sys.stdout.write("\t".join(row) + "\n")
    print(f"Focal amplifications and deep deletions: {n_split} calls split, "
          f"{n_cut} focal as a whole with their segments cut", file=sys.stderr)
