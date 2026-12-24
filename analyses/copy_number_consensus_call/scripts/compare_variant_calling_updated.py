################## PURPOSE #################

# This script is to do PAIR comparisons using the three 3 caller CNVs files
# This script takes in the 3 caller CNVs files and put their content in to a nested dictionary.
# There are 3 dictionaries within the bigger dictionary , each dictionary is the content of a singular caller method.

# For-loops are used to loop through these 3 files to do pair comparison of the 3 files.
# We compare gatk - cnvkit
# then  gatk - freec
# and finally cnvkit - freec
# We'll end up with 3 output files.

# The principle for finding consensus CNVs is that if any two CNVs overlap at least 50% reciprocally,
# OR any CNV in a caller overlaps 90% or more of a CNV region in another caller
# we will take the common sections of those overlapping CNVs as the new consensus CNVs:
# one for each stretch that BOTH callers cover. The gaps between them, covered by one caller
# only, are not part of any consensus CNV (#211; before, one CNV ran from the first to the last
# common section, gaps included, so one long CNV could bridge many small ones).
# The overlap is tested for all the CNVs of the other caller together and, when that fails, for
# each of them alone: a CNV inside the other caller's CNV is kept when its neighbor runs far
# beyond it (SMARCB1 loss of the ATRT BS_3V7ZNBTG).

################# Output format ###############

#   column1    column2     column3     column4                     column5                     column6                  column7     column8     column9
#
#   chr#       consensus   consensus   raw gatk coordinates       raw cnvkit coordinates      raw freec coordinates    cnv type    sample      filename
#              start_pos   end_pos     that made up this CNV       that made up this CNV       that made up this CNV                name

################# ASSUMPTION ###############

# None of the files have overlapping segments within its own file.

############################################


# Imports in the pep8 order https://www.python.org/dev/peps/pep-0008/#imports
# Standard library
import argparse
import itertools
import os
import re
import sys


# Related third party
import numpy as np
import pandas as pd


########################## DEFINE FUNCTIONS ###############################


def read_input_file(input_file):
    """Function to read content of input files and output to a dictionary"""

    ## Check to see if the CNVs bed file is empty, if so, make an empty variable
    if os.stat(input_file).st_size == 0:
        content_dict = {}

    ## If the file has content, then load in the content
    else:
        with open(input_file) as file:

            ## Strip the trailing spaces for each line
            stripped_content = [line.rstrip() for line in file.readlines()]

            ## Split each line up by any white space between columns
            fin_input_content = [re.split("\s+", line) for line in stripped_content]

            ## Create a list of unique keys/chromosome
            dict_key = []
            [dict_key.append(i[0]) for i in fin_input_content]
            dict_key_unique = np.unique(dict_key)

            ## Make the dictionary
            content_dict = {el: [] for el in dict_key_unique}

            ## Populate the dictionary
            {content_dict[line[0]].append(line[1:]) for line in fin_input_content}

    return content_dict


def enough_overlap(coverage1, coverage2):
    """50% or more of both covered, or 90% or more of either"""
    return (
        (coverage1 >= 0.5 and coverage2 >= 0.5)
        or (coverage1 >= 0.9 and coverage2 > 0)
        or (coverage1 > 0 and coverage2 >= 0.9)
    )


def generate_consensus(list1_name, list1, list2_name, list2):
    """Function to take 2 lists of CNVs as inputs, create consensus CNVs,
    and output a list of consensus CNVs

    Keyword arguments:
    list1_name -- Name of the 1st CNVs file
    list1      -- The actual 1st CNVs file
    list2_name -- Name of the 2nd CNVs file
    list2      -- The actual 2nd CNVs file
    """

    ## Define a variable to store the list of consensus CNVs
    consensus_list = []

    ## For every CNVs of list1, we look through all CNVs in list2 that overlaps and perform actions
    ## The use of dictionary is to speed this process up.\
    ## Loop through all chromosomes of list1
    for chr_list1 in list1:

        ## For every CNVs in that chromosome,
        for m in list1[chr_list1]:

            ## Assign the start_pos, end_pos, and copy number of list1 to variables
            start_list1 = int(m[0])
            end_list1 = int(m[1])
            cnv_list1 = m[2]

            ## Make sure end > start
            if start_list1 > end_list1:
                start_list1, end_list1 = end_list1, start_list1

            ## Assign variable for the CULMULATIVE coverage of the current CNV from list1
            coverage_list1 = 0

            ## Assign variables to store information for list2
            list2_overlap_len = 0
            list2_total_len = 0
            common_sections = []

            ## For every of the CNV in list one, we look over ALL CNVs in list 2 and make comparisons
            if chr_list1 in list2:
                for n in list2[chr_list1]:

                    ## Assign start_pos, end_pos, and copy number of list2 to variables
                    start_list2 = int(n[0])
                    end_list2 = int(n[1])
                    cnv_list2 = n[2]

                    ## Make sure end > start
                    if start_list2 > end_list2:
                        start_list2, end_list2 = end_list2, start_list2

                    ## For the current CNV in list1, if it overlaps with any CNV from list2
                    if start_list1 <= end_list2 and end_list1 >= start_list2:

                        ## Take the common region and store them in variables
                        start = max(start_list1, start_list2)
                        end = min(end_list1, end_list2)

                        ## For list1's CNV,
                        ## if there are any overlaps at all - immediately add the coverage into the overall coverage for that specific CNV of list1
                        coverage_list1 += (end - start + 1) / (
                            end_list1 - start_list1 + 1
                        )

                        ## For list2's CNV
                        ## If any overlap exists,
                        ## then we add in the start, end coordinate, total overlap length, and total len to different lists
                        ## This is done to account for 1 CNV from list1 overlapping with MULTIPLE CNVs from list2
                        if (end - start + 1) / (end_list2 - start_list2 + 1) >= 0:

                            ## Add the overlapping length to a list of overlap length
                            list2_overlap_len += end - start + 1

                            ## Add the total length to a list of total length
                            list2_total_len += end_list2 - start_list2 + 1

                            ## Keep the common section, with the raw coordinates of the list2 CNV,
                            ## to output later on to the final consensus file,
                            ## and whether these two CNVs alone overlap enough
                            length = end - start + 1
                            common_sections += [(
                                start, end, str(cnv_list2),
                                enough_overlap(length / (end_list1 - start_list1 + 1),
                                               length / (end_list2 - start_list2 + 1)))]

                ## The coverage of list1 is already calculated as the "coverage_list1" variable
                ## ASSUMING there is no overlaping segments within 1 method
                ## then it is safe to add/accumulate the coverage_list1 value. Refer to assumptions (line 23)

                ## Next we calculate the coverage of list2 since there might be more than 1 overlapping CNV from list2
                if list2_total_len > 0:
                    coverage_list2 = list2_overlap_len / list2_total_len
                else:
                    coverage_list2 = 0

                ## Check to see if the overlap is >= 50% RECIPROCALLY
                ## OR any CNV in list2 overlaps more than 90% of CNV in list1
                ## OR any CNV in list1 overlaps more than 90% of CNV in list2
                ## Then each common section is a consensus CNV; else only those
                ## whose two CNVs alone overlap enough. CNVs that only touch
                ## (a common section without length) give none
                all_sections = enough_overlap(coverage_list1, coverage_list2)
                for start, end, cnv_list2, own_overlap in common_sections:
                    if end <= start or not (all_sections or own_overlap):
                        continue

                    ## Column 4 is gatk's raw coordinates
                    ## Column 5 is cnvkit's raw coordinates
                    ## Column 6 is freec's raw coordinates
                    ## NULL for the caller that is not in this pair
                    raw = {"gatk": "NULL", "cnvkit": "NULL", "freec": "NULL"}
                    raw[list1_name] = str(cnv_list1).strip(",")
                    raw[list2_name] = cnv_list2.strip(",")

                    ## Add the formatted consensus CNV into a growing list of consensus CNVs
                    consensus_list.append(
                        [chr_list1, str(start), str(end),
                         raw["gatk"], raw["cnvkit"], raw["freec"], m[-1]]
                    )

    return consensus_list


def save_to_file(output_file_content, output_path, sample_name):
    """Function that takes in content, output file path, and sample name to save the content to a file1

    Keyword arguments:
    output_file_content -- content of consensus
    output_path         -- path and name of the output file
    sample_name         -- sample name of the consensus CNVs.
    """

    ## Open up the file to write in it, the 'w' option overwrites the file if the file exists.
    with open(output_path, "w") as file:

        ## Add the sample name and file name to each line
        single_name = os.path.basename(output_path)

        ## Loop through the output file and print line by line
        for line_fields in output_file_content:

            ## Join the sample_name and single_name(file name) to the CNV info
            line_fields.extend([sample_name, single_name])
            file.write("\t".join(line_fields) + "\n")

    # sys.stderr.write('$$$ Write to file ' + str(output_path) + ' was sucessful\n')


################### SCRIPT BODY #################################


## Define parser for the input file
parser = argparse.ArgumentParser(
    description="""This script takes in 3 bed files, each from one of the 3 callers
                                                 and find common CNVs between two files at a time."""
)
parser.add_argument("--gatk", required=True, help="path to the gatk file")
parser.add_argument("--cnvkit", required=True, help="path to the cnvkit file")
parser.add_argument("--freec", required=True, help="path to the freec file")
parser.add_argument(
    "--gatk_cnvkit",
    required=True,
    help="path of the output consensus between gatk and cnvkit",
)
parser.add_argument(
    "--gatk_freec",
    required=True,
    help="path of the output consensus between gatk and freec",
)
parser.add_argument(
    "--cnvkit_freec",
    required=True,
    help="path of the output consensus between cnvkit and freec",
)
parser.add_argument(
    "--sample", default="no_sample", help="sample name to use in the file"
)

args = parser.parse_args()


## Define a list of input callers

input_callers = ["gatk", "cnvkit", "freec"]
input_content = dict()
for caller in input_callers:
    ## Read in the input files as dictionaries
    input_content[caller] = read_input_file(getattr(args, caller))


## Put the output file paths into their own lists that is to be iterated over
## This order is important
## Make a list for pairs of callers to make consensus for
caller_pairs = list(itertools.combinations(input_callers, 2))
# generate output list in the same order
output_files = [getattr(args, "_".join(callers)) for callers in caller_pairs]

## Make a list for pairs of callers to make consensus for


## We have 3 items in input_content. Each item is the content of an input file
## Make a list to store the final files
fin_list = []

## Loop through list_index
for caller1, caller2 in caller_pairs:

    ## Compare 1st and 2nd file from list_of_input_contents
    ## Then compare the 1st and 3rd
    ## Then compare the 2nd and 3rd
    list1 = input_content[caller1]
    list2 = input_content[caller2]

    ## Call the "generate_consensus" function to get consensus CNVs
    consensus_list = generate_consensus(caller1, list1, caller2, list2)

    ## The overlap test pools the calls of the second caller only, so test the
    ## pair in the other order too, and add the regions that only this order accepts
    for row in generate_consensus(caller2, list2, caller1, list1):
        if row not in consensus_list:
            consensus_list.append(row)

    ## Add the consensus list into a final list that hold the
    ## content of 3 files - gatk_cnvkit , gatk_freec, and cnvkit_freec
    fin_list.append(consensus_list)


## Print the output into files
for content, outfile in zip(fin_list, output_files):

    ## Call the "save_to_file" function to print each consensus content to a file.
    save_to_file(content, outfile, args.sample)
