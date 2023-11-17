# Chimerism NGS Analysis - Testing

## Overview

This script is designed for the analysis of next-generation sequencing (NGS) data to assess donor chimerism in post-transplant samples. It includes various functionalities such as running shell commands, creating file paths, removing files, writing data to CSV, loading BAM and BED files, counting bases, filtering BAM files for CASAL (Chimerism Analysis by Sequencing of Allele-specific Lesions), processing BAM files, validating CASAL filtering, indexing VCF files, and calculating chimerism.

## Requirements

Python 3.11.0
Libraries:
- pysam (0.22.0)
- numpy (1.23.4)
- subprocess 
- os
- csv
- pandas
- json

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
- Loads hotspots and hotspot pairs from a BED file.
- Validates CASAL filtering with in silico bam files.
- Processes runs defined in the script, including donor and recipient BAM file processing, selecting informative alleles, and calculating chimerism for post-transplant samples.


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
