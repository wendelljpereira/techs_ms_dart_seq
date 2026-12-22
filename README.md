# TECHS MS-DArT-seq

> [!WARNING]
> **The code has changed since publication. All updates in this maintenance revision are based on an AI-assisted review. Treat the revised code and its results with caution. Validate them independently before scientific use.**
>
> The maintenance tests used synthetic data. They do not reproduce or validate the published results. Changes to counting, tissue filtering and comparison populations can change the findings.

## Code available at publication

For the original repository as it stood when the paper was published, use **[commit `798808c31a7f0b476f8e96a6d6048e84b2a93c70`](https://github.com/wendelljpereira/techs_ms_dart_seq/tree/798808c31a7f0b476f8e96a6d6048e84b2a93c70)** from 28 February 2020. This was the last public commit before publication. The [data record](https://doi.org/10.6084/m9.figshare.11782203) points to the repository without specifying a commit. The exact analysis checkout and software environment could not be independently confirmed.

```bash
git clone https://github.com/wendelljpereira/techs_ms_dart_seq.git techs-publication
git -C techs-publication checkout --detach 798808c31a7f0b476f8e96a6d6048e84b2a93c70
```

Use an isolated working directory for historical runs. The old workflow uses shared temporary filenames and deletes matching SAM files under `mapping/`.

## Study

[Patterns of DNA methylation changes in elite *Eucalyptus* clones across contrasting environments](https://doi.org/10.1016/j.foreco.2020.118319) compares five clones at two Brazilian sites using leaf and xylem samples. The code calls xylem `wood`. Group 2 represents MG and group 3 represents PR.

[Figshare](https://doi.org/10.6084/m9.figshare.11782203) lists the sequencing data and supplementary inputs. The study also uses the *E. grandis* v2.0 genome and annotation from [Phytozome](https://phytozome-next.jgi.doe.gov/). Obtain these separately under their terms.

## Maintained workflow

Use a separate checkout of this revision. Read the [maintenance guide](MAINTENANCE.md) for the input layout, scientific choices, output tables, optional reports, app limitations and tests.

```bash
cd scripts
conda env create --file environment.yaml
conda activate techs-ms-dart-seq
python tests/test_workflow.py
```

That test generates small libraries in a temporary directory and runs the real workflow. Once the study inputs have been supplied in a clean working directory, inspect the plan before starting a new analysis.

```bash
snakemake --cores 4 --dry-run all
snakemake --cores 4 all
```

- `all` runs the methylation workflow, site comparisons, overlap tests and PCA plots. The broader [`study` target](MAINTENANCE.md#optional-study-reports) requires additional data.
- Leaf and wood have separate MspI eligibility lists. Each location keeps its own depth and model results. A location-specific call requires eligibility at **both** locations.
- Each overlap test uses the sites that could have been called in every participating sample group. The published total of 90,378 sites is a study result and is no longer a fixed statistical background.
- The versioned [Shiny data archive](shiny/data.tar.gz) is unchanged. It contains historical inputs. Rerunning the workflow does not update that archive.
