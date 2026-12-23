# Developer guide

How to propose, write, test and add an analysis module. See [`CONTRIBUTING.md`](../CONTRIBUTING.md) for issues and pull requests.

- [How to participate](#how-to-participate)
- [How to add an analysis](#how-to-add-an-analysis): [folder structure](#folder-structure), [script numbering](#analysis-script-numbering), [outputs](#output-expectations)
- [Docker image](#docker-image) and [development on EC2](#development-using-amazon-ec2)
- [GitHub Actions](#github-actions-ga): [test files](#working-with-the-subset-files-used-in-ga-locally), [adding a job](#adding-analyses-to-github-actions-workflow)

## How to Participate

### Planned Analyses

There are certain analyses that we have planned or that others have proposed, but which nobody is currently in charge of completing.
Check the existing [issues](https://github.com/rokitalab/OpenPedCan-Project-CNH/issues) to identify these.
If you would like to take on a planned analysis, please comment on the issue noting your interest in tackling the issue in question.
Ask clarifying questions to understand the current scope and goals.
Then propose a potential solution.
If the solution aligns with the goals, we will ask you to go ahead and start to implement the solution.
You should provide updates to your progress in the issue.
When you file a pull request with your solution, you should note that it closes the issue in question.

### Proposing a New Analysis

In addition to the planned analyses, we welcome contributors who wish to propose their own analyses of this dataset as part of the OpenPedCan project.
Check the existing [issues](https://github.com/rokitalab/OpenPedCan-Project-CNH/issues) before proposing an analysis to see if something similar is already planned.
If there is not a similar planned analysis, create a new issue.
The ideal issue will describe the scientific goals of the analysis, the planned methods to address the scientific goals, the input data that is required for the planned methods, and a proposed timeline for the analysis.
Project maintainers will interact on the issue to clarify any questions or raise any potential concerns.

### Implementing an Analysis

This section describes the general workflow for implementing analytical code, and more details are [described below](#how-to-add-an-analysis).
The first step is to identify an existing analysis or propose a new analysis, engage with the project maintainers to clarify the goals of the analysis, and then get the go ahead to move forward with the analysis.

#### Analytical Code and Output

You can perform your analyses via a script (R or Python) or via a notebook (R Markdown or Jupyter).
Your analyses should produce one or more _artifacts_.
Artifacts include both vector or high-resolution figures sufficient for inclusion in a manuscript as well as new summarizations of the data (tables, etc) that are intended for either use in subsequent analyses or distribution with the manuscript.

#### Software Dependencies

Analyses should be performed within the project's [Docker container](https://github.com/rokitalab/OpenPedCan-Project-CNH/blob/dev/Dockerfile).
We use a single monolithic container in these analyses for ease of use.
If you need software that is not included, please edit the Dockerfile to install the relevant software or file a [new issue on this repository](https://github.com/rokitalab/OpenPedCan-Project-CNH/issues/new/choose) requesting assistance.

#### Pull Request Model

Analyses are added to this repository via [Pull Requests](https://github.com/rokitalab/OpenPedCan-Project-CNH/compare).
**Please read the [Pull Request section of the contribution guidelines](https://github.com/rokitalab/OpenPedCan-Project-CNH/blob/dev/CONTRIBUTING.md#pull-requests) carefully.**
We are using continuous integration software applied to the supplied test datasets to confirm that the analysis can be carried out successfully within the Docker container.

## How to Add an Analysis

Users performing analyses, should **always** refer to the symlinks in the `data/` directory and not files within the release folder, as an updated release may be produced before a publication is prepared.

### Folder Structure

Our folder structure is designed to separate each analysis into its own set of notebooks that are independent of other analyses.
Within the `analyses` directory, create a folder for your analysis.
Choose a name that is unique from other analyses and somewhat detailed.
For example, instead of `gene-expression`, choose `gene-expression-clustering` if you are clustering samples by their gene expression values.
You should assume that any data files are in the `../../data` directory and that their file names match what the `download-data.sh` script produces.
Read the large tables and matrices (parquet) through [`scripts/utils/opc-data.R`](../scripts/utils/opc-data.R) (`read_table()`, `read_table_file()`, `opc_source()`, `read_matrix()`), which uses a local copy when there is one and otherwise reads only what is needed from the release bucket; see [Parquet tables and on-demand reads](data-access.md#parquet-tables-and-on-demand-reads).
These files should be read in at their relative path, so that we can re-run analyses if the underlying data change.
Files that are primarily graphic should be placed in a `plots` subdirectory and should adhere to the [color palette guide](../figures/README.md#color-palettes).
Files that are primarily tabular results files should be placed in a `results` subdirectory.
Intermediate files that are useful within the processing steps but that do not represent final results should be placed in `../../scratch/`.
It is safe to assume that files placed in `../../scratch` will be available to all analyses within the same folder.
It is not safe to assume that files placed in `../../scratch` will be available from analyses in a different folder.

An example highlighting a `new-analysis` directory is shown below.
The directory is placed alongside existing analyses within the `analyses` directory.
In this case, the author of the analysis has run their workflows in R Markdown notebooks.
This is denoted with the `.Rmd` suffix.
However, the author could have used Jupyter notebooks, R scripts, or another scriptable solution.
The author has produced their output figures as `.pdf` files.
We have a preference for vector graphics as PDF files, though other forms of vector graphics are also appropriate.
The results folder contains a tabular summary as a comma separated values file.
We expect that the file suffix (`.csv`, `.tsv`) accurately denotes the format of the added files.
The author has also included a `README.md` ([see Documenting Your Analysis](#documenting-your-analysis)).

```
OpenPedCan-Project-CNH
├── CONTRIBUTING.md
├── README.md
├── analyses
│   ├── existing-analysis-1
│   └── new-analysis
│       ├── 01-preprocess-data.Rmd
│       ├── 02-run-analyses.Rmd
│       ├── 03-make-figures.Rmd
│       ├── README.md
│       ├── plots
│       │   ├── figure1.pdf
│       │   └── figure2.pdf
│       ├── results
│       │   └── tabular_summary.csv
│       └── run-new-analysis.sh
├── data
└── scratch
```

### Documenting Your Analysis

A goal of the OpenPedCan Project is to create a collection of workflows that are commonly used for atlas papers.
As such, documenting your analytical code via comments and including information summarizing the purpose of your analysis is important.

When you file the first pull request creating a new analysis module, add your module to the [Modules At A Glance table](../analyses/README.md#modules-at-a-glance).
This table contains fields for the directory name, what input files are required, a short description, and any files that you expect other analyses will rely on.
As your analysis develops and input or output files change, please check this table remains up to date.
This step is included in the pull request reproducibility checklist.

When an analysis module contains multiple steps or is nearing completion, add a `README.md` file that summarizes the purpose of the module, any known limitations or required updates, and includes examples for how to run the analyses to the folder.

### Analysis Script Numbering

As shown above, analysis scripts within a folder should be numbered from `01` and are intended be run in order.
If the script produces any intermediate files, these files should be placed in `../../scratch`, which is used as described above.
A shell script that runs all analytical code in the intended order should be added to the analysis directory (e.g. `run-new-analysis.sh` above).
See the [continuous integration instructions for adding analyses with multiple steps](#adding-analyses-with-multiple-steps) for more information.

### Output Expectations

The GA system that we use will generate, as artifacts, the contents of the `analyses` directory applied over a small test dataset.
Our goal is to capture all of the outputs that produce final results as artifacts.
Files that are primarily graphic should be placed in a `plots` subdirectory of the analysis's folder.
Plots should use the specified color palettes for this project.
See more [specific instructions on how to use the color palette here](../figures/README.md#color-palettes).
Files that are primarily tabular results files should be placed in a `results` subdirectory of the analysis's folder.
Files that are intermediate, which means that they are useful within an analysis but do not provide final outputs should be placed in `../../scratch`.

### Docker Image

We build our project Docker image from a versioned [`tidyverse`](https://hub.docker.com/r/rocker/tidyverse) image from the [Rocker Project](https://www.rocker-project.org/) (v4.4).

To add dependencies that are required for your analysis to the project Docker image, you must alter the project [`Dockerfile`](https://github.com/rokitalab/OpenPedCan-Project-CNH/blob/dev/Dockerfile).
The `Dockerfile` can be directly edited to install dependencies, if you are developing using a branch on the [rokitalab/OpenPedCan-Project-CNH](https://github.com/rokitalab/OpenPedCan-Project-CNH) repository.
If you are developing using a branch on your fork of the rokitalab/OpenPedCan-Project-CNH repository, create a branch on the rokitalab/OpenPedCan-Project-CNH repository to edit the `Dockerfile` to install dependencies, e.g. <https://github.com/rokitalab/OpenPedCan-Project-CNH/pull/36>, so [the GitHub action for checking docker image build](https://github.com/rokitalab/OpenPedCan-Project-CNH/blob/dev/.github/workflows/build.yml) can run with the Docker credentials saved in the rokitalab/OpenPedCan-Project-CNH repository.

- R packages are installed in [`Dockerfile.base`](https://github.com/rokitalab/OpenPedCan-Project-CNH/blob/dev/Dockerfile.base), which builds the base image for the project `Dockerfile` from `rocker/tidyverse:4.4.0` with Bioconductor 3.19.
  - Installing most packages, from CRAN or Bioconductor, should be done with `BiocManager::install()`.
  - R packages that are not available from CRAN or Bioconductor can be installed via github with the `remotes::install_github()` function, with the commit specified by the `ref` argument.
- Python packages should be installed with `pip3 install` with version numbers for all packages and dependencies specified.
  - As a secondary check, we maintain a `requirements.txt` file to check versions of all python packages and dependencies.
  - When adding a new package, make sure that all dependencies are also added; every package should appear with a specified version **both** in the `Dockerfile` and `requirements.txt`.
- Other software can be installed with `apt-get`, but this should _never_ be used for R packages.

If you need assistance adding a dependency to the Dockerfile, [file a new issue on this repository](https://github.com/rokitalab/OpenPedCan-Project-CNH/issues/new) to request help.

#### Development in the Project Docker Container

If you are new user download Docker from [here](https://docs.docker.com/get-docker/)
You may need to run each of the docker commands with the platform (eg: `--platform linux/amd64`).
The most recent version of the project Docker image, which is pushed to Docker Hub after a pull request gets merged into the dev branch, can be obtained via the command line with:

```bash
docker pull pgc-images.sbgenomics.com/rokita-lab/openpedcanverse:latest
```

Development should utilize the project Docker image.
An analysis that is developed using the project Docker image can be efficiently rerun by another developer or the original developer (after a long time since it is developed), without dependency or numerical issues.
This will significantly facilitate the following tasks that are constantly performed by all developers of the OpenPedCan-Project.

- Review another developer's pull request, including code and results. For more information about pull request and review, see [the guideline for how to contribute to the OpenPedCan-Project-CNH repository](https://github.com/rokitalab/OpenPedCan-Project-CNH/blob/dev/CONTRIBUTING.md#pull-requests).
- Update the results of an analysis module that is developed by another developer. For example, rerun the same analysis module with new data.
- Update the code of an analysis module that is developed by another developer. For example, add a new feature to a module, or refactor a module.

**If you are a Mac or Windows user, the default limit for memory available to Docker is 2 GB.
You will likely need to increase this limit for local development.**
[[Mac documentation](https://docs.docker.com/docker-for-mac/#resources), [Windows documentation](https://docs.docker.com/docker-for-windows/#advanced)]

##### RStudio - Local

Using `rocker/tidyverse:4.4.0` as our base image allows for development via RStudio in the project Docker container.
If you'd like to develop in this manner, you may do so by running the following and changing `<password>` to a password of you choosing at the command line:

```bash
docker run -e PASSWORD=<password> -p 8787:8787 pgc-images.sbgenomics.com/rokita-lab/openpedcanverse:latest
```

You can change the volume that the Docker container points to with the [`--volume` flag](https://docs.docker.com/storage/volumes/) to `docker run`.
For example, from your cloned `OpenPedCan-Project-CNH` folder, run the command below:

```bash
docker run --name <CONTAINER_NAME> -d -e PASSWORD=pass -p 8787:8787 -v $PWD:/home/rstudio/OpenPedCan-Project-CNH pgc-images.sbgenomics.com/rokita-lab/openpedcanverse:latest
```

Once you've set the volume, you can navigate to `localhost:8787` in your browser if you are a Linux or Mac OS X user.
The username will for login will be `rstudio` and the password will be whatever password you set with the `docker run` command above.

If you are a new user, you may find [these instructions](https://github.com/AlexsLemonade/RNA-Seq-Exercises/blob/master/docker-pull.md) for a setting up a different Docker [container](https://www.andrewheiss.com/blog/2017/04/27/super-basic-practical-guide-to-docker-and-rstudio/) or [this guide](https://www.andrewheiss.com/blog/2017/04/27/super-basic-practical-guide-to-docker-and-rstudio/) from Andrew Heiss helpful.

You can also run the analysis on the terminal once you have a docker container running locally by running `docker exec` helpful information [here](https://buildvirtual.net/docker-exec-what-does-it-do/)

```
docker exec -ti <CONTAINER_NAME> bash
```

If you set the `PWD:/home/rstudio/OpenPedCan-Project-CNH` above, then you can navigate to `home/rstudio/OpenPedCan-Project-CNH` and begin.

### Development using Amazon EC2

Many analyses require more memory and CPUs than a typical laptop provides, so we develop on Amazon EC2 instances running the project Docker image.
Below are example instance types, hourly rates, vCPUs, and memory.

| Instance name | Hourly rate | vCPU | Memory |
| ------------- | ----------- | ---- | ------ |
| m6i.large     | $0.096      | 2    | 8 GB   |
| m6i.xlarge    | $0.192      | 4    | 16 GB  |
| m6i.2xlarge   | $0.384      | 8    | 32 GB  |
| m6i.4xlarge   | $0.768      | 16   | 64 GB  |
| m6i.8xlarge   | $1.536      | 32   | 128 GB |

#### RStudio - EC2

To use RStudio from EC2, run docker using the following command:

```bash
docker run --name <CONTAINER_NAME> -d -e PASSWORD=pass -p 80:8787 -v $PWD:/home/rstudio/OpenPedCan-Project-CNH pgc-images.sbgenomics.com/rokita-lab/openpedcanverse:latest
```

Then, paste the instance IP address into your browser to start RStudio.

### Local Development

While we encourage development within the Docker container, it is also possible to conduct analysis without Docker if that is desired.
In this case, it is important to ensure that local or personal settings such as file paths or installed packages and libraries are not assumed in the analysis.

### GitHub Actions (GA)

We use GitHub Actions (GA) to ensure that the project Docker image will build if there are any changes introduced to the [`Dockerfile`](https://github.com/rokitalab/OpenPedCan-Project-CNH/blob/dev/Dockerfile) and that all analysis code will execute.

We have put together data files specifically for the purpose of GA that contain all of the features of the full data files for only a small subset of samples.
You can see how this was done by viewing [this module](https://github.com/rokitalab/OpenPedCan-Project-CNH/tree/dev/analyses/create-subset-files).
We use the subset files to cut down on the computational resources and time required for testing.

Provided that your analytical code points to the symlinks in the `data/` directory per [the instructions above](#how-to-add-an-analysis), adding the analysis to the GA (see below) will run your analysis on this subset of the data.
Do not hardcode sample names in your analytical code: there is no guarantee that those samples will be present in the subset files.

#### Working with the subset files used in GA locally

If you would like to work with the files used in GA locally, e.g., for debugging, you can obtain them from AWS by running the following in the root directory of the project:

```
bash scripts/download-general-testing-files.sh
```

Running this will change the symlinks in `data` to point to the files in `data/testing/v15a` (the testing release of v15a; `OPENPEDCAN_TESTING_RELEASE` picks another), and link the testing parquet tables in `data/parquet/`.
The CI jobs set `OPENPEDCAN_REMOTE=false`: a module that reads a release table the testing release does not have fails instead of reading the full table from the bucket. Set it locally too to reproduce a CI run.

#### Adding Analyses to Github Actions workflow

For an analysis to be run in a Github Actions workflow, it must be added to [`.github/workflows/run_analysis.yml`](https://github.com/rokitalab/OpenPedCan-Project-CNH/blob/dev/.github/workflows/run_analysis.yml). Here is an example of a step in that workflow:

```yaml
# Molecular subtyping modules
- name: Molecular Subtyping - MB
  entrypoint: molecular-subtyping/run-molecular-subtyping.sh
  openpbta_subset: 0
```

Each analysis entrypoint will be run with the container image built in the earlier stage in the workflow, and must be present in the `analyses/` directory in the repository. The section below shows how each entrypoint will be invoked in the actions workflow:

```yaml
- name: Run Analysis
  uses: docker://pgc-images.sbgenomics.com/rokita-lab/openpedcanverse:latest
  with:
    entrypoint: analyses/${{ matrix.entrypoint }}
  env:
    OPENPBTA_SUBSET: ${{ matrix.openpbta_subset }}
    OPENPBTA_TESTING: ${{ matrix.openpbta_testing }}
    RUN_FOR_SUBTYPING: ${{ matrix.run_for_subtyping }}
    OPENPEDCAN_POLYA_STRAND: ${{ matrix.openpedcan_polya_strand }}
```

The container image is built and pushed to the CAVATICA registry under tag `pgc-images.sbgenomics.com/rokita-lab/openpedcanverse:latest` by [`build_and_push.yml`](https://github.com/rokitalab/OpenPedCan-Project-CNH/blob/dev/.github/workflows/build_and_push.yml) when the `Dockerfile` changes on `dev`. [`run_analysis.yml`](https://github.com/rokitalab/OpenPedCan-Project-CNH/blob/dev/.github/workflows/run_analysis.yml) then pulls it, and each analysis entrypoint is run in parallel with a Github Actions matrix build.

Because of the dependency on the image in CAVATICA's Docker registry, the following changes will need to be made on any fork of this repository before running this job:

1. The registry under the `registry:` parameter in the step below will need to be changed to a registry that you control.

```yaml
- name: Login to CAVATICA Docker Registry
  uses: docker/login-action@v2
  with:
    registry: pgc-images.sbgenomics.com
    username: ${{ secrets.DOCKER_HUB_USERNAME }}
    password: ${{ secrets.DOCKER_HUB_ACCESS_TOKEN }}
```

2. The image name under `images:` will need to be changes to fit the registry from step 1.

```yaml
- name: Docker meta
  id: meta
  uses: docker/metadata-action@v4
  with:
    images: pgc-images.sbgenomics.com/rokita-lab/openpedcanverse:latest
    tags: |
      type=raw,value=analysisjob
      # Only tag the image with latest if we're building on the default
      # branch (e.g., dev).
      type=raw,value=latest,enable={{is_default_branch}}
```

3. A Username and Access Token for the new Docker Hub registry will need to be added in [secrets](https://docs.github.com/en/actions/security-guides/encrypted-secrets#creating-encrypted-secrets-for-a-repository) under the forked repository will need to be added.

To add a new analysis job, take the template below and value each missing prompt, then add it to [`.github/workflows/run_analysis.yml`](https://github.com/rokitalab/OpenPedCan-Project-CNH/blob/dev/.github/workflows/run_analysis.yml).

```yaml
- name: <Name of the analysis to run>
  entrypoint: <Path to the analysis script from the analyses/ directory>
```

Optionally, environment variables for `OPENPBTA_SUBSET`, `OPENPBTA_TESTING`, `RUN_FOR_SUBTYPING`, and `OPENPEDCAN_POLYA_STRAND` can be passed in using the syntax below.

```yaml
- name: <Name of the analysis to run>
  entrypoint: <Path to the analysis script from the analyses/ directory>
  openpbta_subset: <Value for OPENPBTA_SUBSET>
  openpbta_testing: <Value for OPENPBTA_TESTING>
  run_for_subtyping: <Value for RUN_FOR_SUBTYPING>
  openpedcan_polya_strand: <Value for OPENPEDCAN_POLYA_STRAND>
```

#### Adding Analyses with Multiple Steps

There is a different procedure for adding an analysis comprised of multiple scripts or notebooks to GA.
Per [the contribution guidelines](https://github.com/rokitalab/OpenPedCan-Project-CNH/blob/dev/CONTRIBUTING.md#size-of-pull-requests), each script or notebook should be added via a separate pull request.
For each of these pull requests, the individual script or notebook should be added as its own run in the `.github/workflows/run_analysis.yml` file.
This validates that the code being added can be executed at the time of review.

Once all code for an analysis has been reviewed and merged, a final pull request for the analysis that is comprised of the following changes should be filed:

- A shell script that will run all script and/or notebooks in the analysis module.
- The multiple runs from the module that are in the `run_analysis.yml` file are replaced with a single run that runs the shell script.

If the `gene-expression-clustering` analysis instead required two scripts run sequentially (`01-filter-samples.R` and `02-cluster-heatmap.R`), we would follow the procedure below.

##### 1. File and merge a pull request for adding `01-filter-samples.R` to the repository.

In this pull request, we would add the following change to `.github/workflows/run_analysis.yml`.

```yaml
- name: Run Filter Samples
  entrypoint: gene-expression-clustering/01-filter-samples.sh
```

##### 2. File and merge a pull request for adding `02-cluster-heatmap.R` to the repository.

In this pull request, we would add the following change to `.github/workflows/run_analysis.yml`.
This would be added _below_ the `Filter Samples` run.

```yaml
- name: Cluster samples and plot heatmap
  entrypoint: gene-expression-clustering/02-cluster-heatmap.sh
```

##### 3. File and merge a pull request for the shell script that runs the entirety of `gene-expression-clustering`.

In this pull request, we would add a shell script that runs `01-filter-samples.R` and `02-cluster-heatmap.R`.
Let's call this shell script `run-gene-expression-clustering.sh` and place it in the analysis directory `analyses/gene-expression-clustering`.

The contents of `analyses/gene-expression-clustering/run-gene-expression-clustering.sh` may look like:

```
#!/bin/bash
# This script runs the gene-expression-clustering analysis
# Author's Name 2019

set -e
set -o pipefail

Rscript --vanilla analyses/gene-expression-clustering/01-filter-samples.R
Rscript --vanilla analyses/gene-expression-clustering/02-cluster-heatmap.R
```

We would remove the runs `Filter Samples` and `Cluster Samples and Plot Heatmap` from `.github/workflows/run_analysis.yml` and instead replace them with a single run:

```yaml
- name: Cluster samples and plot heatmap
  entrypoint: gene-expression-clustering/run-gene-expression-clustering.sh
```

#### Passing variables only in GA

The analyses run in GA use only a small portion of the data so that tests can be run quickly.
For some analyses, there will not be enough samples to fully test code without altering certain parameters passed to methods.
The preferred way to handle these is to run these analyses through a shell script that specifies default parameters using environment variables.
The default parameters should be the ones that are most appropriate for the full set of data.
In GA, these will be replaced.

We might decide that it makes the most sense to run an analysis using a more permissive statistical significance threshold in GA so that some "significant" pathways still appear and subsequent code that examines them can be tested.
We'd first write code capable of taking command line parameters.
In R, we could use `optparse` to specify these in a script - imagine it's called `pathway_sig.R` and it contains an option list:

```R
option_list <- list(
  optparse::make_option(
    c("-a", "--alpha"),
    type = "double",
    help = "pathway significance threshold",
  )
)
```

Then we would create a shell script (perhaps `run_pathway_sig.sh`) that uses a default environment variable. If `OPENPBTA_PATHSIG` is defined, it will be used. Otherwise, a value of 0.05 is used.
Note: the `-` before the `0.05` below is necessary notation for a default parameter and _not_ designating a negative 0.05.

```bash
PATHSIG=${OPENPBTA_PATHSIG:-0.05}

Rscript analyses/my-path/pathway_sig.R --alpha $PATHSIG
```

We can override this by passing environment variables in `.github/workflows/run_analysis.yml`.
For testing, we might want to use an alpha level of 0.75 so that at least some "significant" pathways appear, which allows testing subsequent code that depends on them.
The name command in the `.github/workflows/run_analysis.yml` is used to specify these parameters.

```yaml
- name: Cluster samples and plot heatmap
  entrypoint: OPENPBTA_PATHSIG=0.75 my-path/run_pathway_sig.sh
```

In this example `OPENPBTA_PATHSIG=0.75` species an environment variable `OPENPBTA_PATHSIG` that is set to 0.75.
Any environment variables prefixed with `OPENPBTA_` are passed to the specified shell script.
Environment variables without this prefix are not passed.
