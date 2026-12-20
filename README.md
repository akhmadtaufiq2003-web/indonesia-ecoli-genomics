# Indonesian Escherichia coli Population Genomics

Analysis scripts supporting the comparative whole-genome study of **189 human *Escherichia coli* isolates from Indonesia**, comprising **112 bloodstream/invasive** and **77 intestinal-carriage** isolates.

The repository preserves the computational workflow used for cohort curation, genome QC, population structure, resistome, virulome, mobilome, integron, pangenome/accessory-genome analyses, statistical testing, sensitivity analyses, and manuscript figures.

Large sequencing files, reference databases, workflow intermediates, generated results, logs, and credentials are intentionally excluded.

## Manuscript-level analyses

The following scripts correspond directly to the principal inferential analyses reported in the manuscript:

| Analysis | Script | Main model |
|---|---|---|
| Total AMR burden | `adjusted_resistome_models_FINAL.R` | Negative-binomial regression |
| Predicted plasmid-associated ARG burden | `adjusted_resistome_models_FINAL.R` | Negative-binomial regression |
| Chromosome-associated ARG burden | `adjusted_resistome_models_FINAL.R` | Poisson regression |
| Integron structure burden | `adjusted_resistome_models_FINAL.R` | Poisson regression |
| Integron positivity | `adjusted_resistome_models_FINAL.R` | Logistic regression |
| Virulence-gene burden | `adjusted_virulence_models.R` | Negative-binomial regression after dispersion diagnostics |
| ExPEC/UPEC classification | `adjusted_virulence_FIRTH_FINAL.R` | Firth penalized logistic regression |
| ST131 sensitivity | same scripts above | additional ST131 adjustment |
| Shared-phylogroup sensitivity | same scripts above | restricted to phylogroups represented in both clinical groups |

Primary multivariable models adjust for Clermont phylogroup. Sensitivity analyses additionally adjust for ST131 or restrict the analysis to phylogroups represented in both epidemiological groups.

## Project layout

The original analysis environment used the following project structure:

```text
~/THESIS_WGS/
├── 00_scripts/          # version-controlled scripts
├── 00_metadata/         # curated cohort and annotation metadata
├── 00_databases/        # local reference databases
├── ...                  # numbered analysis/output directories
└── ...
```

The final adjusted statistical scripts were rerun locally from a restored project backup under:

```text
D:/THESIS_WGS_FULL_BACKUP
```

Paths are intentionally explicit to preserve computational provenance. Users reproducing the workflow elsewhere should modify the project root accordingly.

## Core workflow components

The repository contains scripts for:

- metadata curation and cohort auditing;
- Bactopia/Nextflow-based genome processing;
- CheckM2 genome-quality assessment;
- Clermont phylogrouping, MLST, ECTyper, and core-genome phylogenetics;
- AMRFinderPlus resistome characterization;
- VirulenceFinder profiling and molecular ExPEC/UPEC classification;
- MOB-suite/MOB-recon plasmid-context inference;
- IntegronFinder analysis and AMR-integron linkage;
- Panaroo pangenome and accessory-genome analyses;
- collection, phylogroup, and BioProject sensitivity analyses;
- manuscript and supplementary figure generation.

## Reproducibility notes

The repository is a computational record of the study rather than a general-purpose software package. Many scripts assume the original project directory structure and upstream intermediate files.

Before rerunning an analysis:

1. inspect the script header and project-root definition;
2. verify required input files and cohort identifiers;
3. use the software versions recorded in `software_versions.tsv`;
4. confirm that the analytical cohort contains 189 isolates;
5. review the output path before execution.

The adjusted models use **intestinal carriage** as the clinical reference group and **phylogroup A** as the phylogroup reference. Effect estimates are reported as incidence-rate ratios or odds ratios with 95% confidence intervals.

## Data availability

Raw sequence data were obtained from public sequence repositories and are referenced by public accession identifiers in the study metadata. Raw FASTQ files and genome assemblies are not redistributed in this repository.

## Security and data exclusions

The repository intentionally excludes:

- authentication credentials and service-account material;
- environment-secret files such as `.env`;
- raw FASTQ reads;
- genome assemblies and large sequence-derived files;
- Nextflow work directories;
- local reference databases;
- logs, temporary files, and archives.

See `.gitignore` for the complete exclusion rules.

## Software provenance

Software versions used across cloud and local analysis environments are recorded in `software_versions.tsv`.

## Versioning convention

Some scripts retain suffixes such as `_v1`, `_v2`, or `_fixed` to preserve the chronological audit trail. For manuscript-level adjusted inference, use the scripts explicitly listed in **Manuscript-level analyses** above.

## Citation

If using this repository in relation to the associated manuscript, cite the manuscript and the repository version/commit used for analysis.

## License

Scripts in this repository are released under the MIT License. See `LICENSE`.
