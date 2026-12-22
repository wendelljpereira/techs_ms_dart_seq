# Using the maintained TECHS workflow

> [!WARNING]
> All maintenance changes are based on an AI-assisted review after publication. The revised workflow can change counts, tested sites and statistical results. Validate it independently before drawing scientific conclusions.

For the study-era code, use the [immutable February 2020 snapshot](https://github.com/wendelljpereira/techs_ms_dart_seq/tree/798808c31a7f0b476f8e96a6d6048e84b2a93c70). The [README](README.md) explains how this commit was identified. The [article](https://doi.org/10.1016/j.foreco.2020.118319) and [Figshare record](https://doi.org/10.6084/m9.figshare.11782203) describe the study and inputs. The maintenance checks used generated data only.

## Before running

Run commands in `scripts/` in a **fresh checkout**. Keep historical outputs separate. Existing file names do not guarantee compatible coordinates or sample IDs. The Snakemake rules are the supported entry points. Some older standalone scripts, including `split_clusters.R` and `find_unique_positions_from_splited_clusters.R`, remain for reference. They are outside the maintained workflow.

```bash
conda env create -f environment.yaml
conda activate techs-ms-dart-seq
snakemake --cores 4 --dry-run all
snakemake --cores 4 --show-failed-logs all
```

Supply the inputs below before the two Snakemake commands. The tests at the end need no study inputs. The dependency versions in `environment.yaml` describe the maintained workflow on Linux. Historical SLURM module names and `cluster.yaml` settings do not control these runs. Use a current Snakemake profile for a scheduler. The `mapping.threads` setting caps per-job parallelism and Snakemake limits it to the available cores.

### Files and sample identity

Review [config.yaml](scripts/config.yaml). Paths are relative to the working directory. This is a study-specific design with five clones (A1, B2, D4, E5 and Q8), leaf and xylem (`wood`), and two environments. Group 2 is dry MG and group 3 is wet PR.

| Input | Required content |
| --- | --- |
| `fastq` | One gzipped single-end `<stem>.FASTQ.gz` for each listed stem. The study configuration lists 106 libraries. Quote identifiers to preserve leading zeroes. |
| `barcodes_files` | Whitespace-delimited stem, barcode sequence and crop length. Each stem must appear once across both tables. |
| `adapters_file` | Adapter FASTA for Trimmomatic. |
| `names_correspondence` | Two-column CSV. Give the BAM path, basename or FASTQ stem, then the biological sample label. An optional header is `bam_name,sample_name`. |
| `reference_genome` | The same *E. grandis* v2.0 FASTA for Bowtie2 and motif search. The first word of each sequence header must be unique. |
| `find_methylation_site_position_inputs_p2` | FASTA with records named `PstI` (CTGCAG) and `MspI` (CCGG). The workflow reads the reference directly and does not install a genome package. |

Use the label format `group_replicate_clone_tissue_enzyme`. The replicate is a **biological** ID, shared by its MspI (`ms`) and HpaII (`hp`) libraries. A technical pair may repeat the same label or include a suffix. Here is a partial example with invented file IDs.

```csv
bam_name,sample_name
mapping/001_combined.bam,2_143_A1_leaf_ms
mapping/002_combined.bam,2_143_A1_leaf_ms_tech2
mapping/003_combined.bam,2_143_A1_leaf_hp
mapping/004_combined.bam,2_143_A1_leaf_hp_tech2
```

Each of the 26 labels in `techinical_replicates.samples` must occur twice. The misspelled configuration key is retained for compatibility. Other labels must occur once. The pipeline rounds the mean of each technical pair using R's round-to-even rule. Pearson correlation is undefined for constant counts and recorded as `NA`. Each clone, tissue and location needs at least two biological replicates with both enzymes.

Inspect `counts/technical_library_key.tsv`, `counts/correlation_between_tec_rep.tst` and `counts/ms_dartseq_counts_final.csv` before interpreting a model. The final column name `2_A1_leaf_ms.143` retains the original biological ID. Verify the key against the study metadata. No original sample key was used during maintenance.

## Changes that can affect counts

1. **Read processing.** Both trimming paths use the declared barcode and adapter files. The count path includes the original sliding-window filter. The four Bowtie2 passes use a single index and process unmapped reads from the preceding pass. Primary mapped alignments with no alternative-alignment `XS` tag enter the sorted BAMs. Jobs use explicit files, avoiding broad SAM deletions and shared temporary filenames.
2. **Tags.** Restriction motifs are considered on both strands for clustering. A cluster without a PstI anchor requires at least ten reads. The inference uses the most frequent read start in strand-oriented coordinates. For a known PstI anchor it uses the last available PstI start in that orientation. A supported MspI end requires a read beginning within four bases of the anchor and ending within the final four bases of the motif. See [the inference code](scripts/find_unique_positions.py) for longer reads and fallback intervals. Verify inferred anchors and tags on real alignments, particularly in repetitive regions.
3. **Counting.** BED is zero-based and half-open. SAF is one-based and inclusive. BED `[10,20)` becomes SAF `11–20`. featureCounts keeps the original stranded and multi-overlap settings. Helper intervals measure successive extensions of overlapping tags. The workflow subtracts cumulative counts, verifies the coordinates by feature ID and stops on unsupported cluster geometry or negative differences. It accepts isolated tags. Earlier code could discard larger clusters.
4. **Sampled sites.** The next restriction boundary in the read direction must be MspI. A closer PstI is not skipped. A CCGG beginning at BED coordinate `s` gives the inner plus cytosine at `s+1` and its complementary position at `s+2`. Merged IDs such as `tag1|tag11` represent one CpG. One or more eligible supporting tags make the site eligible. One or more called tags make it called. The supporting tag can differ by group.

## What gets tested

The fitted contrast remains MspI relative to HpaII, separately for every clone, tissue and location. It uses the study's DESeq2 `~ condition` design. Replicate identities are checked before fitting. The design contains no separate blocking term. A call in only one place does not establish a statistically significant difference between places.

| Stage | Inclusion rule | Audit output |
| --- | --- | --- |
| Tissue intersection | Positive MspI count in every biological replicate of the tissue, across both locations and all clones | `sites_on_the_intersection/all_samples_{leaf,wood}_intersect_marks.txt` |
| Local depth | Mean MspI count at least 3 for that group, clone and tissue. HpaII does not enter the depth threshold. | `DEseq2_results/{group}_{clone}_{tissue}_msp_bigger_than_threshold.txt` |
| Model eligibility | Finite adjusted p-value and finite log2 fold change from DESeq2 | `deseq_group_{group}_intersect_eligible_tags.txt` |
| Methylation call | Adjusted p-value at most 0.05 and log2(MspI/HpaII) at least 2 | `deseq_group_{group}_intersect_DE_marks.txt` |
| CpGs | Map the eligible and called tag IDs separately to the merged CpG IDs | `deseq_group_{group}_eligible_sites_intersect.tst` and `deseq_group_{group}_consensus_methylated_sites_intersect.tst` |

The `deseq_group` files are under `DEseq2_results/`. The thresholds are configurable. `filter_summary.tsv` records all 20 combinations, including zero hits. The combined `all_samples_msp_bigger_than_threshold.txt` concatenates the individual depth lists and may contain repeats. It is not a statistical population. A model failure, including a zero-total library after filtering, requires input review.

The original workflow passed the leaf intersection to the wood model. Correcting that input can change the fitted normalization, dispersion and adjusted p-values for other tags too. Rerun from raw inputs when comparing revisions. The two BED outputs under `methylated_sites/` contain the union of calls at either location, on both strands and on the plus strand respectively. The historical spelling `methylatied` is retained in filenames.

## Checking a comparison

For A1 wood, open the two `A1_wood` columns in the eligible-site tables. Intersect them by **ID**. The rows of these tables are padded lists, so row numbers do not align across columns. Restrict each location's calls to that common population before calculating MG only, both, PR only and neither. A site absent from the PR eligibility list cannot be called MG only.

- `intersections_to_bar_plot/shared_eligible_counts.tsv` reports the shared denominator, four categories and calls excluded on each side. The first four categories sum to the shared denominator. The companion ID files contain the three called categories.
- `super_exact_out/summary_*.txt` contains tab-separated results for five within-clone comparisons, four within-location and tissue comparisons across clones, and six comparisons of location-specific or shared sets across clones.
- Within a table, each row has its **own population**. A two-member row uses only the two participating eligible lists. Adding a third member can shrink the population. Location-specific categories always require eligibility in both places for every participating clone. Raw membership sets are available in the per-group site tables. The plots show observed and expected overlaps with each row's denominator.

For each row, `Shared.CpGs` counts the common eligible sites. `Population` counts the units being tested. `Set.sizes` follows the order in `Intersections` after restriction. `Elements` lists the observed overlap. For a population of size *N* and restricted set sizes *sᵢ*, the expected intersection is *N* × ∏(*sᵢ* / *N*). `FE` divides observed by expected.

The exploratory test assumes independent, uniformly drawn sets with fixed sizes. The upper-tail probability includes the observed overlap. Two sets use the hypergeometric distribution. Higher-order comparisons use `SuperExactTest::cpsets`. A full-population member adds no uncertainty. One-member rows are descriptive. No shared population or an empty call set gives a status and no p-value. `BH.within.table` adjusts the estimable tests within that file only. Shared biological samples, nearby CpGs and differences in power can violate the assumptions. Do not use these probabilities as direct tests of a location effect.

## Optional study reports

Run a named target with `snakemake --cores 4 <target>`. The expanded `study` target requests all the reports below and the default workflow. Review a dry run before using real inputs. Only the BioMart target may require a live annotation service.

| Target | Interpretation and additional inputs |
| --- | --- |
| `fastqc`, `fastqc_to_counts` | Quality reports for the two trimming paths. Only declared libraries enter each job. |
| `fragments_analysis` | Adjacent motif cut boundaries on each strand. PstI uses offsets 5 and 1 from the motif start, MspI uses 1 and 3. The report distinguishes calculated fragment lengths from the BED widths of sampled intervals. |
| `distribution_of_the_selected_marks` | Counts sampled intervals overlapping each 250 kb window. An interval crossing a boundary contributes to both windows. The table covers the reference sequences. The plot prioritizes numbered chromosomes. |
| `genomic_context` | Uses the v2.0 GFF3 gene and exon records and the transposon BED. Each distinct called CpG contributes once per sample on its plus strand. Multiple transcript isoforms of a locus are distinguished from overlapping genes using the v2.0 exon IDs. The overall table counts the union of calls. Each of the 20 sample tables has a distinct name. |
| `transposons_plots` | Tests unique non-exonic transposable element (TE) loci across clones for each tissue and location. Intersect eligible CpGs first, then map them to distinct TE loci using chromosome, start, end and label. Multiple sites can touch one locus. A repeated label at two positions counts twice. `Population` and `Set.sizes` are in TE loci. The classification report includes both locations and the whole TE catalogue. |
| `phenotype` | Uses `TECHS_Data_Tree_Level_19_06_2019.csv`, the study date string `10/1/15`, no throughfall exclusion (`Não`), the five configured clones and dry site 30. The second site is wet. See the two plots and `phenotype/growth_trait_summary.tsv` for volume, height and DBH. Each trait uses its own available observations, with missing counts reported. No pairing key was evident for the historical paired tests, so this report is descriptive. |
| `make_annotation_table` | Requires the gene GFF3, the configured Blast2GO file and a trusted BioMart cache or compatible service. The output matches each sampled locus to the nearest same-strand gene across its two cytosines, keeps ties, and divides absolute distances in bases by 1,000 for kilobases. No-match placeholders do not become upstream genes. |

The offline BioMart path reads `E_grandis_all_genes_biomart.rda` with a data frame named `biomart_annot`. Load only a cache whose origin you trust. It must describe the matching genome release and contain `gene_name1`, `gene_description`, `go_id`, `go_desc`, `kegg_enzyme_id` and `kegg_enzyme_desc`. If absent, the optional target attempts to query the configured service using an additional `biomaRt` installation. The historical endpoint and its schema have not been verified. Supply a compatible cache to avoid a live query.

PCA plots belong to the main workflow. They use the tags supporting the union of called sites and omit invariant tags within each view. They retain the per-clone MspI-only centered, unscaled view. Other views center and scale. Ellipses are descriptive and require a nonsingular covariance. A panel with too few variable tags says so.

## Shiny association inputs

The [Shiny app](shiny) remains a separate study application. Its historical `data.tar.gz` is unchanged. Running the revised pipeline does not refresh the data inside it. Use an isolated R library if running the historical app, which attempts to install missing dependencies at startup. The main workflow environment does not include the full app stack.

The LFMM input helpers require one matching methylation row per clone and site. Missing, duplicated or mismatched keys stop the calculation. Site 30 denotes dry MG, independent of row order. The selected methylation matrix must contain complete binary values. The analysis retains its original complete-case filter across volume, stem dry mass, height, DBH and height to the live crown. It now checks the DBH **values**. The descriptive growth report above has a different missing-data rule.

The scaling switch controls preprocessing. Both states return a numeric matrix, including a single selected trait. The ridge LFMM model and genomic inflation factor calibration are retained. The UI's significance cutoff applies to calibrated p-values. It does not automatically adjust across all sites and traits. Do not assume these controls reproduce the article's association results.

## Synthetic checks

From `scripts/`, in the maintained environment, run the following checks.

```bash
python -m unittest discover -s tests -v
Rscript --vanilla tests/test_eligibility.R
Rscript --vanilla tests/test_lfmm_inputs.R
python tests/test_saf.py
python tests/test_context.py
python tests/test_reports.py
python tests/test_phenotype.py
python tests/test_workflow.py
python tests/test_workflow.py --study
```

The last two commands each build a fresh synthetic reference and 106 libraries. The full `--study` test adds generated annotation tables, a local mock BioMart cache, generated growth data and both QC paths. Each reruns with a depth threshold that removes all calls. Tests check 26,500 individual counts, 20,000 counts after averaging, eligibility at exact thresholds, disjoint and empty sets, merged IDs, location-specific calls and a small exact probability by exhaustive enumeration. They do not need the study data or access to a BioMart service.

The optional `Rscript --vanilla tests/test_lfmm_inputs.R --model` additionally runs the real LFMM model with one or three synthetic traits, each with scaling enabled and disabled. This needs the separate [LFMM dependency](https://github.com/bcm-uga/lfmm/tree/62a593e1b6e8354f1b3a9bb5a466debc81ac0561), including `foreach`, `RSpectra`, `MASS`, `Rcpp` and `RcppEigen`. The base input tests do not require it.

These checks address implementation behavior. The original reads, labels, reference, growth measurements and app archive were not used. Neither the magnitude nor the direction of any change to the published results is known. Before scientific reuse, compare the snapshots on the same inputs and inspect changed site membership, independent of total counts.
