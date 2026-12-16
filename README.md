# MIDORI2 Informatic Sequence Classifiers
Build classification databases from curated MIDORI sequences for tree-based assignment of taxonomy
An R pipeline for building custom DNA barcode taxonomy classifiers using the `insect` package and MIDORI reference databases. This workflow creates marker-specific classifiers for taxonomic assignment of metabarcoding sequences.

## Overview

This repository provides an R script that:
1. Processes MIDORI2 curated reference sequences
2. Performs *in silico* PCR to extract marker-specific amplicons
3. Trains a taxonomic classifier using the `insect` package
4. Classifies unknown sequences and outputs clean taxonomic assignments

### Available Pre-trained Classifiers

| Target | PrimerNames | Primer Sequences (5'→3') | Amplicon | Reference Database | DateTrained | Download Link |
|------|-------|-------------------|---------|------------------|---------|--------|
| **Vertebrates (12S)** | Tele02 (Taberlet et al. 2018) | F: `AAACTCGTGCCAGCCACC`<br>R: `GGGTATCTAATCCCAGTTTG` | ~170 bp | MIDORI2_Uniq_GB270 | 2026 | [Download](https://github.com/biodiversitygenomicsoulu/informatic_sequence_classifier/tree/main/trained_classifiers/classifier_teleo2.rds) |
| **Birds (12S)** | MiBird-U (Ushio et al. 2018) | F: `ACACTCTTTCCCTACACGACGCTCTTCCGATCT`<br>R: `GTGACTGGAGTTCAGACGTGTGCTCTTCCGATCT` | ~170 bp | MIDORI2_Uniq_GB270 | 2026 | [Download](https://github.com/biodiversitygenomicsoulu/informatic_sequence_classifier/tree/main/trained_classifiers/classifier_mibird.rds) |
| **Fish (12S)** | MiFish-U (Miya et al. 2015) | F: `GTCGGTAAAACTCGTGCCAGC`<br>R: `CATAGTGGGGTATCTAATCCCAGTTTG` | ~170-210 bp | MIDORI2_Uniq_GB### | 2018 | [Download](https://www.dropbox.com/s/fv3dpvws6zjvtib/classifier.rds?dl=1) |
| **Invertebrates (COI)** | mlCOIintF/jgHCO2198 (Leray et al. 2013) | F: `GGWACWGGWTGAACWGTWTAYCCYCC`<br>R: `TANACYTCNGGRTGNCCRAARAAYCA` | ~313 bp | MIDORI2_Uniq_GB### | 2018 | [Download](https://www.dropbox.com/s/dvnrhnfmo727774/classifier.rds?dl=1) |
| **Invertebrates (COI)** | fwhF2/EPTDr2n (Leese et al. 2021) | F: `GGDACWGGWTGAACWGTWTAYCCHCC`<br>R: `CAAACAAATARDGGTATTCGDTY` | ~142 bp | MIDORI2_Uniq_GB270 | 2026 | [Download](https://github.com/biodiversitygenomicsoulu/informatic_sequence_classifier/tree/main/trained_classifiers/classifier_fwhF2_EPTDr2n.rds) |
| **Scleractinian Corals (16S)** | HICOR16Sf/HICOR16Sr (Nichols & Marko 2019) | F: `CCGGTATGAATGGTRTCMCGA`<br>R: `TMCAGTAAAGYTCCATGGGG` | ~100-120 bp | MIDORI2_Uniq_GB270 | 2026 |[Download](https://github.com/biodiversitygenomicsoulu/informatic_sequence_classifier/tree/main/trained_classifiers/classifier_coral16S.rds) | 

## Training your own classifier (e.g., using MIDORI reference sequence database)

### Downloading MIDORI Reference Sequences

This pipeline requires the MIDORI database in **FASTA format**. Download the latest version from the official website:

➡️ **[Download MIDORI Database](https://reference-midori.info/download.php)**

#### Selecting the Correct File Format

On the download page, you'll find multiple file options. For this pipeline, choose:

**1. Latest GenBank release** (e.g., `MIDORI2_NUC_GB###_srRNA_DADA2.fasta`)
- Replace `###` with the current GenBank release number (e.g., `GB269`)
- The most recent version is recommended

**2. Database type: `NUC`** (nucleic acid sequences)
- **NUC** = Nucleotide sequences (what we need for DNA barcoding)
- *PROT* = Protein sequences (not used here)

**3. Marker gene:**
- **`CO1`** = mitochondrial cytochrome c-oxidase I - common for most taxa
- **`srRNA`** = mitochondrial 12S ribosomal RNA (small subunit) - common for vertebrates
- **`lrRNA`** = mitochondrial 16S ribosomal RNA (large subunit) - common for invertebrates

**4. Sequence selection: `UNIQ`**  **RECOMMENDED**
- **`UNIQ`** = Contains all unique haplotypes per species (captures intraspecific variation)
- *`LONGEST`* = Contains only the longest sequence per species (faster but less comprehensive)

**5. Format: `DADA2`** 
- Pre-formatted for DADA2 compatibility (headers contain taxonomic information)

#### Example Filename

MIDORI2_NUC_GB269_srRNA_DADA2.fasta
- **NUC** - Nucleic acid sequences
- **GB269** - GenBank release 269
- **srRNA** - 12S mitochondrial rRNA marker
- **DADA2** - DADA2-compatible format with taxonomy in headers
- **UNIQ** - Unique haplotypes (implied by UNIQ in some naming schemes)

## Methodology: How insect Classification Works

### Core Algorithm: Profile Hidden Markov Models (pHMMs)

Unlike traditional BLAST-based or k-mer matching approaches, `insect` uses **Profile Hidden Markov Models (pHMMs)** - a probabilistic framework originally developed for protein family analysis. Here's how it works:

#### Training Phase
1. **Hierarchical Model Building**: For each taxonomic rank (Phylum → Class → Order → Family → Genus → Species), `insect` builds a pHMM that captures:
   - Position-specific substitution probabilities
   - Insertion/deletion patterns characteristic of that taxonomic group
   - Consensus sequence patterns with uncertainty estimates

2. **Tree Construction**: These models are organized into a **classification tree** where each node represents a taxon and contains its pHMM. The tree structure mirrors the taxonomic hierarchy.

#### Classification Phase
When classifying a query sequence, `insect`:
1. **Traverses the tree** from root to leaves
2. At each node, calculates the **log-likelihood** that the sequence was generated by that taxon's pHMM using the **Viterbi algorithm** (dynamic programming)
3. Compares likelihoods between sibling nodes to make taxonomic decisions
4. Returns the most probable taxonomic path with confidence scores

### Comparison with Other Methods

| Feature | insect (pHMMs) | BLAST/LCA Pipelines (e.g., apscale) | k-mer Classifiers (e.g., SINTAX) |
|---|---|---|---|
| **Core algorithm** | Profile HMM + probabilistic classification | Similarity search + Lowest Common Ancestor | k-mer similarity + bootstrap confidence |
| **Positional information** | Yes — models position-specific substitutions and indels | Partial — local alignment without explicit probabilistic positional modeling | Limited — based on k-mer composition rather than alignment |
| **Handling variable regions** | Excellent — explicitly accommodates indels and length variation | Good — alignment-based gap handling | Moderate — performance depends on conserved k-mer structure |
| **Taxonomic resolution** | Potentially very high with curated references | High when close reference matches exist | Moderate to high for well-represented taxa |
| **Computational cost** | High | Moderate | Very low |
| **Confidence scoring** | Likelihood/posterior-based statistics | LCA consensus and similarity thresholds | Bootstrap confidence estimates |
| **Best use case** | High-accuracy classification of variable loci | General-purpose metabarcoding pipelines | Ultra-large datasets and rapid classification |

**Disadvantages:**
- **Computational intensity**: Training can take hours to days; classification is slower than BLAST/k-mer methods
- **Memory requirements**: pHMMs for large taxonomic trees require substantial RAM (16GB+ recommended)
- **Training data quality**: Sensitive to mislabeled reference sequences (though `insect` includes purging tools)
- **Not real-time**: Not suitable for streaming or real-time classification applications

### When to Use vs. Alternative Approaches

**Use insect when:**
- You need maximum taxonomic accuracy (e.g., species-level identification for cryptic species)
- Your amplicons have variable length (e.g., due to introns or hypervariable regions)
- You have a curated, high-quality reference database (e.g., MIDORI, PR2)
- Your dataset size is moderate (<1,000 ASVs)
- You can afford the computational time

**Use apscale/BLAST when:**
- You need rapid results on large datasets (>500,000 sequences)
- Your amplicons are fixed-length (e.g., 16S V4 region)
- You're working with well-characterized marker genes
- Real-time analysis is required

**Use k-mer methods (e.g., SINTAX, QIIME2 feature-classifier) when:**
- Processing millions of short reads
- Real-time classification is needed
- Reference database is incomplete or low-quality
- Only higher-rank taxonomy (phylum/family) is required

This pipeline is built entirely upon the **`insect`** (Informatic Sequence Classification Trees) R package developed by Shaun Wilkinson. All credit goes to the original author.

- **Original insect repository**: [https://github.com/shaunpwilkinson/insect](https://github.com/shaunpwilkinson/insect)
- **CRAN release**: `install.packages("insect")`
- **Development version**: `devtools::install_github("shaunpwilkinson/insect", build_vignettes = TRUE)`

For detailed information about the classification algorithm, function documentation, and advanced usage, please refer to the [original insect vignette](https://github.com/shaunpwilkinson/inset#further-reading):
```r
vignette("insect-vignette")
