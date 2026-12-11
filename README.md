# Neoantigen-discovery-V.2

A Nextflow pipeline that compares six ways to find candidate neoantigens from tumor sequencing data. It is under development.

## 1. About this project

Neoantigens are mutated protein fragments found only in tumor cells. The immune system can recognize them, which makes them targets for personalized cancer vaccines [1, 2].

**Objective:** To compare six versions of a neoantigen discovery pipeline (P1–P6), using reference dataset and find which one detects tumor missense mutations most accurately.

<p align="center">
<img width="560" alt="Normal tissue and tumor tissue are sequenced to find neoantigens" src="docs/images/overview.png" />
</p>

The pipeline compares tumor RNA and tumor DNA with normal DNA. It keeps a mutation when:

- at least 2 of 3 variant callers find it,
- it changes a protein (missense), and
- its gene is expressed (mean TPM ≥ 1).

The default settings are for human samples. Predicting MHC binding is not included yet.

## 2. Download and run

### Download

```bash
git clone https://github.com/nutphu-alt/Neoantigen-discovery-V.2.git
cd Neoantigen-discovery-V.2
```

**Requirement:** Linux, Nextflow 26.04.6, Conda and Docker. Mode 3 needs about 16 CPUs and 52 GB of memory.

### Input files

Put your files in the `data` folder. All modes need every file except the two marked *mode 3*.

| File in `data/` | What it is |
|---|---|
| `raw_reads/tumor_rna/<sample>_{1,2}.fastq.gz` | Tumor RNA reads |
| `raw_reads/tumor_dna/<sample>_{1,2}.fastq.gz` | Tumor DNA reads |
| `raw_reads/normal_dna/<sample>_{1,2}.fastq.gz` | Normal DNA reads |
| `reference/hg38.fa` | Human genome |
| `reference/hg38_annotation.gtf` | Gene annotation |
| `reference/known_snps.vcf.gz`, `known_indels.vcf.gz` | Known variants |
| `adapters/adapters.fa` | Adapter sequences |
| `reference/af-only-gnomad.hg38.vcf.gz` + `.tbi` | Population variants (*mode 3*) |
| `reference/1000g_pon.hg38.vcf.gz` + `.tbi` | Panel of normals (*mode 3*) |

Every sample name must be different, even across the three read folders.

### Run

```bash
nextflow run main.nf --mode <1, 2 or 3> [other arguments]
```

| Argument | Default | Meaning |
|---|---|---|
| `--mode` | `3` | `1`, `2` or `3` (see below) |
| `--target_bed` | none | Target regions of your exome kit. Set this for exome data; without it, the whole genome is searched |
| `--read_length` | `150` | RNA read length |
| `--tpm_threshold` | `1` | Lowest mean TPM to keep a gene; `0` turns the filter off |
| `--consensus_min_callers` | `2` | Callers that must agree: `2` or `3` |
| `--outdir` | `results_<date>` | Output folder |
| `-profile` | Docker | `docker`, `apptainer` or `singularity` |
| `-resume` | – | Continue a stopped run. On a later day, add `--run_date` with the first run's date (`yyyy-mm-dd`) |

All other settings, including mouse, are in `nextflow.config`.

### Mode 1: check raw reads

```bash
nextflow run main.nf --mode 1
```

Checks read quality with FastQC. Reports are in `fastqc_reports/`.

<p align="center">
<img width="700" alt="Flow chart of mode 1" src="docs/images/flowchart_mode1.png" />
</p>

### Mode 2: trim reads

```bash
nextflow run main.nf --mode 2
```

Trims the reads, then checks them again with FastQC. Use it to test the trimming before mode 3.

<p align="center">
<img width="700" alt="Flow chart of mode 2" src="docs/images/flowchart_mode2.png" />
</p>

### Mode 3: find neoantigen candidates

```bash
nextflow run main.nf --mode 3 --target_bed targets.bed
```

Runs the full analysis. Mutect2 and Strelka2 are combined with a third caller to give six branches:

| A mutation must be found in | DeepSomatic | NeuSomatic* | MuSE |
|---|:---:|:---:|:---:|
| every tumor **RNA and DNA** sample | P1 | P2 | P3 |
| every tumor **DNA** sample | P4 | P5 | P6 |

The candidates are in `<branch>/neoantigen_candidates/neoantigen_candidates_by_variant.csv`. We recommend **P4** (see Results).

*\*NeuSomatic is for non-commercial use only.*

<p align="center">
<a href="docs/images/flowchart_mode3.png"><img width="850" alt="Flow chart of mode 3" src="docs/images/flowchart_mode3.png" /></a>
<br><em>Click to enlarge.</em>
</p>

### Output columns

Each branch writes `neoantigen_candidates_by_variant.csv`, with one row per mutation and gene. Three example rows from P4 on HCC1395 (IL), with some columns left out:

| SYMBOL | Protein_position | Amino_acids | mean_TPM | Consensus | Callers |
|---|---|---|---|---|---|
| TP53 | 175 | R/H | 70.7 | 3-of-3 | gatk;strelka;deepsomatic |
| TAPBP | 260 | T/R | 58.9 | 2-of-3 | strelka;deepsomatic |
| COL6A1 | 721 | N/S | 91.6 | 2-of-3 | strelka;deepsomatic |

All columns:

| Columns | Meaning |
|---|---|
| `SYMBOL`, `Gene` | Gene name and Ensembl gene ID |
| `Chromosome`, `Position`, `REF_allele`, `ALT_allele` | Where the mutation is, and the reference and mutant bases |
| `Feature`, `Strand`, `CANONICAL` | Transcript used for the row (Ensembl ID), its strand, and `YES` if it is the canonical transcript |
| `cDNA_position`, `CDS_position`, `Protein_position` | Position of the mutation in the transcript and in the protein |
| `Codons`, `Amino_acids` | Codon and amino acid change, reference/mutant (`R/H` = arginine to histidine) |
| `TPM_<sample>`, `mean_TPM` | Gene expression in each tumor RNA sample, and their mean |
| `n_transcripts` | Number of annotated transcripts in which this mutation changes the protein (missense). It comes from the gene annotation, not from the reads |
| `DNA_ALT_reads`, `RNA_ALT_reads` | Reads with the mutation, added up over the tumor DNA or RNA samples |
| `DNA_VAF_mean`, `RNA_VAF_mean` | Mean fraction of reads with the mutation (variant allele frequency) |
| `Clonal` | `clonal` (in all tumor cells), `subclonal` (in some), `low_depth` (too few reads to tell) or `no_cnv_data` (chrX or chrY, human only) |
| `other_protein_changes` | The same mutation's change in other transcripts, e.g. `R43H` |
| `NMD_flag` | Whether the transcript is broken down by nonsense-mediated decay: `no`, `representative` (this transcript) or `other_isoforms` |
| `representative_from` | How the row's transcript was chosen: `PICK` (VEP's choice), `CANONICAL` or `most_common` |
| `Consensus`, `Callers` | `3-of-3` or `2-of-3`, and which callers found the mutation |

`neoantigen_candidates.csv` has one row per transcript instead, with the full Ensembl VEP annotation [20].

## 3. Results

We tested the pipeline on two cancer cell lines with known mutations: HCC1395 (data from two centers, IL and FD) [5, 6] and HCC1143 [4].

**P4 with at least 2 of 3 callers gave the best F1 score in all three tests (0.92, 0.86 and 0.94).**

**Recall: how many known mutations were found.** The DNA-only branches (P4–P6) found 74–98%. P1–P3 found only 14–49%, because the mutation must also be seen in RNA.

<p align="center"><img width="850" alt="Recall of each branch" src="docs/images/result_recall.png" /></p>

**Precision: how many reported mutations were correct.** 100% for P1–P6 on HCC1395, and 86–93% on HCC1143.

<p align="center"><img width="850" alt="Precision of each branch" src="docs/images/result_precision.png" /></p>

**F1 score: recall and precision combined.** P4–P6 scored 0.85–0.94, and P1–P3 scored 0.24–0.64.

<p align="center"><img width="850" alt="F1 score of each branch" src="docs/images/result_f1.png" /></p>

<sub>Percentages and scores are for at least 2 of 3 callers, on missense mutations before the TPM filter. T, N, R = number of tumor DNA, normal DNA and tumor RNA samples. ori = our original pipeline (bcftools, Mutect2 and SomaticSniper, on RNA and DNA). The HCC1143 reference mutations come from a single method, so its precision is less certain.</sub>

## 4. References

**Neoantigens and cancer vaccines**

1. Castle JC, et al. Exploiting the mutanome for tumor vaccination. *Cancer Res.* 2012;72(5):1081–1091. [doi:10.1158/0008-5472.CAN-11-3722](https://doi.org/10.1158/0008-5472.CAN-11-3722)
2. Kreiter S, et al. Mutant MHC class II epitopes drive therapeutic immune responses to cancer. *Nature.* 2015;520:692–696. [doi:10.1038/nature14426](https://doi.org/10.1038/nature14426)
3. Huber F, et al. A comprehensive proteogenomic pipeline for neoantigen discovery to advance personalized cancer immunotherapy. *Nat Biotechnol.* 2025;43:1360–1372. [doi:10.1038/s41587-024-02420-y](https://doi.org/10.1038/s41587-024-02420-y)

**Benchmarks and test data**

4. Guille A, et al. A benchmarking study of individual somatic variant callers and voting-based ensembles for whole-exome sequencing. *Brief Bioinform.* 2025;26(1):bbae697. [doi:10.1093/bib/bbae697](https://doi.org/10.1093/bib/bbae697)
5. Fang LT, et al. Establishing community reference samples, data and call sets for benchmarking cancer mutation detection using whole-genome sequencing. *Nat Biotechnol.* 2021;39:1151–1160. [doi:10.1038/s41587-021-00993-6](https://doi.org/10.1038/s41587-021-00993-6)
6. Xiao W, et al. Toward best practice in cancer mutation detection with whole-genome and whole-exome sequencing. *Nat Biotechnol.* 2021;39:1141–1150. [doi:10.1038/s41587-021-00994-5](https://doi.org/10.1038/s41587-021-00994-5)

**Variant callers**

7. **Mutect:** Cibulskis K, et al. Sensitive detection of somatic point mutations in impure and heterogeneous cancer samples. *Nat Biotechnol.* 2013;31:213–219. [doi:10.1038/nbt.2514](https://doi.org/10.1038/nbt.2514)
8. **Strelka2:** Kim S, et al. Strelka2: fast and accurate calling of germline and somatic variants. *Nat Methods.* 2018;15:591–594. [doi:10.1038/s41592-018-0051-x](https://doi.org/10.1038/s41592-018-0051-x)
9. **DeepSomatic:** Park J, et al. Accurate somatic small variant discovery for multiple sequencing technologies with DeepSomatic. *Nat Biotechnol.* 2026;44:1569–1578. [doi:10.1038/s41587-025-02839-x](https://doi.org/10.1038/s41587-025-02839-x)
10. **NeuSomatic:** Sahraeian SME, et al. Deep convolutional neural networks for accurate somatic mutation detection. *Nat Commun.* 2019;10:1041. [doi:10.1038/s41467-019-09027-x](https://doi.org/10.1038/s41467-019-09027-x)
11. **NeuSomatic model:** Sahraeian SME, et al. Achieving robust somatic mutation detection with deep learning models derived from reference data sets of a cancer sample. *Genome Biol.* 2022;23:12. [doi:10.1186/s13059-021-02592-9](https://doi.org/10.1186/s13059-021-02592-9)
12. **MuSE:** Fan Y, et al. MuSE: accounting for tumor heterogeneity using a sample-specific error model improves sensitivity and specificity in mutation calling from sequencing data. *Genome Biol.* 2016;17:178. [doi:10.1186/s13059-016-1029-6](https://doi.org/10.1186/s13059-016-1029-6)

**Other tools**

13. **Nextflow:** Di Tommaso P, et al. Nextflow enables reproducible computational workflows. *Nat Biotechnol.* 2017;35:316–319. [doi:10.1038/nbt.3820](https://doi.org/10.1038/nbt.3820)
14. **Trimmomatic:** Bolger AM, et al. Trimmomatic: a flexible trimmer for Illumina sequence data. *Bioinformatics.* 2014;30:2114–2120. [doi:10.1093/bioinformatics/btu170](https://doi.org/10.1093/bioinformatics/btu170)
15. **STAR:** Dobin A, et al. STAR: ultrafast universal RNA-seq aligner. *Bioinformatics.* 2013;29:15–21. [doi:10.1093/bioinformatics/bts635](https://doi.org/10.1093/bioinformatics/bts635)
16. **BWA:** Li H, Durbin R. Fast and accurate short read alignment with Burrows–Wheeler transform. *Bioinformatics.* 2009;25:1754–1760. [doi:10.1093/bioinformatics/btp324](https://doi.org/10.1093/bioinformatics/btp324)
17. **GATK:** McKenna A, et al. The Genome Analysis Toolkit: a MapReduce framework for analyzing next-generation DNA sequencing data. *Genome Res.* 2010;20:1297–1303. [doi:10.1101/gr.107524.110](https://doi.org/10.1101/gr.107524.110)
18. **SAMtools and BCFtools:** Danecek P, et al. Twelve years of SAMtools and BCFtools. *GigaScience.* 2021;10(2):giab008. [doi:10.1093/gigascience/giab008](https://doi.org/10.1093/gigascience/giab008)
19. **Salmon:** Patro R, et al. Salmon provides fast and bias-aware quantification of transcript expression. *Nat Methods.* 2017;14:417–419. [doi:10.1038/nmeth.4197](https://doi.org/10.1038/nmeth.4197)
20. **Ensembl VEP:** McLaren W, et al. The Ensembl Variant Effect Predictor. *Genome Biol.* 2016;17:122. [doi:10.1186/s13059-016-0974-4](https://doi.org/10.1186/s13059-016-0974-4)
21. **Sequenza:** Favero F, et al. Sequenza: allele-specific copy number and mutation profiles from tumor sequencing data. *Ann Oncol.* 2015;26:64–70. [doi:10.1093/annonc/mdu479](https://doi.org/10.1093/annonc/mdu479)
