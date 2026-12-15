#!/usr/bin/env python3
"""chrX shift of the CNVkit WXS tumors whose reference was built with the wrong sex (#191).

The KFDRC somatic workflow (CNVkit 0.9.3) builds one reference per task from the
matched normal and infers the normal's sex from its coverage. When targets and
antitargets disagree it prefers the antitargets, and for most male normals of
some capture kits it decided "female": the reference chrX is then not adjusted
for one X, and the male tumor's chrX log2 comes out about 0.57 too high.

For each task, this script reads <task>_cnvkit_reference.cnn and
<task>.call.seg from a project folder (for example a read-only sbfs mount of
d3b-bixu-ops/open-target-target-somatic-mutations-wxs-tumor) and writes:

  task, tumor           task ID, and the tumor ID from the first row of .call.seg
  x_depth_ratio         median raw depth of the chrX targets (outside the
                        pseudoautosomal regions of input/hg38-par.bed) / median
                        of the autosome targets:
                        about 0.5-0.7 for a male normal, 1.0-1.2 for a female one
  y_depth_ratio         the same for chrY
  ref_x_log2            median reference log2 of the chrX targets (outside the
                        pseudoautosomal regions)
  normal_sex            male if x_depth_ratio < 0.85, else female
  ref_build             how CNVkit built the reference chrX, from ref_x_log2:
                          male             male normal, chrX adjusted (about 0)
                          female           female normal (about 0)
                          female_inferred  male normal taken for female, chrX
                                           not adjusted (-0.75 to -0.25; about
                                           -0.45)
                          male_reference   built with --male-reference (-y),
                                           any normal (below -0.75; about -1).
                                           Its male chrX log2 is relative to one
                                           X, 1 higher than without -y
  shift                 for female_inferred and male_reference, ref_x_log2 minus
                        the median ref_x_log2 of the "male" references; else 0.
                        Adding it to the tumor's chrX seg.mean gives the log2 the
                        tumor would have had with a reference built without -y
                        and the right sex (relative to two X, as in the WGS
                        consensus). Checked on reruns of 2 male tumors with -y
                        in batch and call: shift -1.0 and -0.99, and the
                        shifted chrX segments are within 0.012 of the reruns
                        without -y.

Usage: cnvkit-reference-chrx-shift.py <project folder> <output tsv> [threads] [PAR bed] [tumor IDs] [baseline]
  (PAR bed: default input/hg38-par.bed next to this script's folder)
  (tumor IDs: a file with one tumor biospecimen ID per line; only those tasks are
   kept, and the adjusted-male median is taken over them, so a project that mixes
   capture kits or WGS can be run once per kit)
  (baseline: the adjusted male reference chrX log2 to use when the tasks have no
   male normal with an adjusted reference)
"""
import os
import statistics
import sys
from concurrent.futures import ThreadPoolExecutor

def ref_build(normal_sex, ref_x_log2):
    """how CNVkit built the reference chrX (see ref_build above)"""
    if ref_x_log2 < -0.75:
        return "male_reference"
    if normal_sex == "male":
        return "female_inferred" if ref_x_log2 < -0.25 else "male"
    return "female"


def chrx_par(bed):
    """(end of PAR1, start of PAR2) of chrX, 0-based, from the PAR BED file"""
    rows = [l.split("\t") for l in open(bed) if l.startswith("chrX\t")]
    par = {r[3].strip(): (int(r[1]), int(r[2])) for r in rows}
    return par["PAR1"][1], par["PAR2"][0]


def summarize(project, task, par1_end, par2_start):
    with open(os.path.join(project, task + ".call.seg")) as f:
        f.readline()
        tumor = f.readline().split("\t")[0]
    auto_depth, x_depth, y_depth, x_log2 = [], [], [], []
    with open(os.path.join(project, task + "_cnvkit_reference.cnn")) as f:
        header = f.readline().rstrip("\n").split("\t")
        ix = {k: i for i, k in enumerate(header)}
        for line in f:
            r = line.rstrip("\n").split("\t")
            if r[ix["gene"]] == "Antitarget":
                continue
            chrom, depth = r[ix["chromosome"]], float(r[ix["depth"]])
            if chrom == "chrX":
                # bins entirely outside the pseudoautosomal regions (0-based)
                if int(r[ix["start"]]) >= par1_end and int(r[ix["end"]]) <= par2_start:
                    x_depth.append(depth)
                    x_log2.append(float(r[ix["log2"]]))
            elif chrom == "chrY":
                y_depth.append(depth)
            elif "_" not in chrom:
                auto_depth.append(depth)
    auto = statistics.median(auto_depth)
    return {
        "task": task,
        "tumor": tumor,
        "x_depth_ratio": round(statistics.median(x_depth) / auto, 3),
        # NA for a capture kit without chrY targets
        "y_depth_ratio": round(statistics.median(y_depth) / auto, 4) if y_depth else "NA",
        "ref_x_log2": round(statistics.median(x_log2), 3),
    }


def main():
    project, output = sys.argv[1], sys.argv[2]
    threads = int(sys.argv[3]) if len(sys.argv) > 3 else 8
    par_bed = sys.argv[4] if len(sys.argv) > 4 else os.path.join(
        os.path.dirname(os.path.abspath(__file__)), "..", "input", "hg38-par.bed")
    par1_end, par2_start = chrx_par(par_bed)
    suffix = "_cnvkit_reference.cnn"
    files = set(os.listdir(project))
    tasks = sorted(f[: -len(suffix)] for f in files if f.endswith(suffix))
    # the tumor ID comes from .call.seg: a task without one is skipped
    no_seg = [t for t in tasks if t + ".call.seg" not in files]
    for t in no_seg:
        print(f"skipped {t}: no {t}.call.seg", file=sys.stderr)
    tasks = [t for t in tasks if t not in no_seg]
    with ThreadPoolExecutor(threads) as pool:
        rows = list(pool.map(lambda t: summarize(project, t, par1_end, par2_start), tasks))
    if len(sys.argv) > 5:
        with open(sys.argv[5]) as f:
            keep = {line.strip() for line in f if line.strip()}
        rows = [r for r in rows if r["tumor"] in keep]
    for r in rows:
        r["normal_sex"] = "male" if r["x_depth_ratio"] < 0.85 else "female"
        r["ref_build"] = ref_build(r["normal_sex"], r["ref_x_log2"])
    adjusted_males = [r["ref_x_log2"] for r in rows if r["ref_build"] == "male"]
    if adjusted_males:
        adjusted = statistics.median(adjusted_males)
    elif len(sys.argv) > 6:
        adjusted = float(sys.argv[6])
    else:
        sys.exit("no male normal with an adjusted reference: give a baseline")
    for r in rows:
        r["shift"] = (round(r["ref_x_log2"] - adjusted, 3)
                      if r["ref_build"] in ("female_inferred", "male_reference") else 0)
    cols = ["task", "tumor", "x_depth_ratio", "y_depth_ratio", "ref_x_log2",
            "normal_sex", "ref_build", "shift"]
    with open(output, "w") as o:
        o.write("\t".join(cols) + "\n")
        for r in sorted(rows, key=lambda r: (r["tumor"], r["task"])):
            o.write("\t".join(str(r[c]).upper() if isinstance(r[c], bool) else str(r[c]) for c in cols) + "\n")
    counts = {b: sum(r["ref_build"] == b for r in rows)
              for b in ("male", "female", "female_inferred", "male_reference")}
    print(f"{len(rows)} tasks, reference builds {counts}; "
          f"adjusted male reference chrX log2: {adjusted}")


if __name__ == "__main__":
    main()
