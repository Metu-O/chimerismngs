# Chimerism NGS Analysis - Testing

## Overview

This script is designed for the analysis of next-generation sequencing (NGS) data to assess donor chimerism in post-transplant samples. It includes various functionalities such as running shell commands, creating file paths, removing files, writing data to CSV, loading BAM and BED files, counting bases, filtering BAM files for CASAL (Chimerism Analysis by Sequencing of Allele-specific Lesions), processing BAM files, validating CASAL filtering, indexing VCF files, and calculating chimerism.

## Requirements

Python 3.11.0
Libraries:
- csv
- json
- os
- pandas
- pysam (0.22.0)
- numpy (1.23.4)
- subprocess 

## Installation
Ensure Python 3.11.0 is installed.

## Install required Python libraries:

```
pip install pysam numpy pandas
```

## Usage
Place the script in your desired directory.
Ensure that all the dependencies are properly installed and importable in Python.
Update the config.json file with your local directory
Run the script using Python:

```
python runchimerism.py
```

## Functions
- run_command: Executes shell commands and handles errors.
- create_file_path: Generates new file paths with a given suffix and extension.
- remove_files_if_exist: Removes specified files if they exist.
- write_to_csv: Writes chimerism data to a CSV file.
- load_bam_file, load_bed_file: Functions for loading BAM and BED files.
- count_bases_at_positions: Counts bases at specified BED positions.
- is_mutation_or_wildtype_present: Determines if a read contains mutations or wildtype alleles at paired locations.
- filter_bam_for_casal: Filters a BAM file for CASAL.
- process_bam: Processes BAM files (sort, index, call variants, and filter).
- validation: Validates CASAL filtering using insilico bam.
- index_vcf: Indexes VCF files.
- get_genotype_at_position, select_informative_alleles, count_bases_informative_alleles, calculate_chimerism: Functions for genotype analysis and chimerism calculation.

## Main Workflow
1. Upload: hotspot BED and genotype files 
2. Upload: donor, recipient, and chimerima bam and bai files 
3. QC: check quality of raw sequencing data
4. Selection of all informative recipient alleles (homozygous donor AA/homozygous recipient BB or heterozygous recipient AB) 
5. QC validation: CASAL Filtering on in-silico bam
6. CASAL Filtering on chimera sample: filter reads to retain only those that contain both SNPs from any of the 84 proxy SNP pairs
7. Informative allele base count on the chimera sample
8. Chimerism analysis: using SNP data and allele information to quantify the proportion of donor vs. recipient in chimera sample.
9. Statistical analysis: mean, standard deviation, standard error, 95% confidence interval 


## To-Do
- Investigate and correct negative donor values.
- Handle double donor cases.
- Create and structure databases.
- Implement modularity and reusability using Python classes.
- Consider parallel processing for computationally heavy steps.
- Incorporate the torrentsuite module for realignment and variant calling, or integrate chimerism analysis into the existing cancer pipeline. 
- After establishing a functional and validated pipeline, develop a Django-based web application for accessibility and user interaction (consider ML CNN for visualization)


## Project status
This is an ongoing project with a 6-month completion goal. This project began in November 2023. 
