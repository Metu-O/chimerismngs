# Chimerism NGS Analysis

## Overview

This script is designed for the analysis of next-generation sequencing (NGS) data to assess donor chimerism in post-transplant samples. Each script contributes to different stages of the pipeline, handling tasks from file manipulation, database interaction, to complex calculations for chimerism analysis.

## Docker Container Usage

This pipeline is designed to be run using Docker containers, ensuring a consistent and isolated environment for analysis. Ensure Docker is installed on your system.

## Requirements 

Python 2.7
Libraries:
- pysam
- BioPython
- configparser
- pandas
- psycopg2
- os
- subprocess 
- multiprocessing
- numpy

## Setting Up the Docker Container:
Load the Docker image for the chimerism ngs analysis pipeline:

```
sudo docker load -i /path/to/chimerism-ngs_test_dockerimage_01-25-2024.tar.gz
```

## Running the Pipeline in Docker:
To run the pipeline using Docker, execute the run_test bash script. This script configures the Docker container with necessary environment settings and mounts several volumes for data and configuration files. The command is as follows:

```
### Dev machine
sh load_container
sudo docker run -it --rm --name chimerism-ngs_test --shm-size=2gb --net=host --env="DISPLAY" --volume="$HOME/.Xauthority:/root/.Xauthority:rw"\
    -v /path/to/chimerism_ngs/test/data:/media/data\
    -v /path/to/chimerism_ngs/:/media/repository\
    -v /path/to/djaproject/config:/media/config\
    -v /etc/timezone:/etc/timezone:ro\
    -v /etc/localtime:/etc/localtime:ro\
    -v /etc/sudoers.d:/etc/sudoers.d:ro\
    -v /tmp/.X11-unix:/tmp/.X11-unix:rw\
    -v ~/.ssh:/root/.ssh:ro chimerism-ngs_test /bin/bash

```

Replace /path/to/... with the actual paths to your data and configuration files.

## Description

runchimerism.py is the main script of the chimerism NGS pipeline, orchestrating the workflow, including calculating chimerism in post-transplant samples.

## Key Functions

- get_roles(): Determines roles of donors and recipients.
- select_informative_alleles(): Identifies informative alleles.
- count_bases_informative_alleles(): Counts bases on informative alleles.
- calculate_chimerism(): Calculates chimerism percentages.
- calculate_double_donor_chimerism(): Handles double donor chimerism.
- process_single_donor(): Processes single donor samples.
- process_double_donor(): Processes double donor samples.
- run(): Executes the pipeline and outputs results.

## Main Workflow

### Overview
The main.py script serves as the entry point for the Chimerism Next Generation Sequencing (NGS) Pipeline. This script orchestrates the execution of various components of the pipeline, ensuring that each step is carried out in the correct sequence and that the necessary data is passed between different stages.

### Workflow Steps
Initialization: The script begins by setting up an empty dictionary, runParameters, which will be used to store parameters and data needed across different stages of the pipeline.

Each module's run() method is responsible for a specific part of the pipeline:

-  Configuration: Handles initial setup and configuration tasks.
-  Realignment: Manages the realignment of BAM files.
-  Torrentsuite: Performs variant calling and file conversion tasks.
-  Runchimerism: Executes the core chimerism calculation logic.

After each module's execution, the runParameters dictionary is updated with new data generated or modified by that module. This allows for the passing of essential information between different stages of the pipeline.

## To-Do
- Handle double donor cases where the recipient is > 0%.
- Create and structure databases.
- Consider parallel processing for computationally heavy steps.
- After establishing a functional and validated pipeline, develop a Django-based web application for accessibility and user interaction (consider ML CNN for visualization)


## Project status
This is an ongoing project with a 6-month completion goal. This project began in November 2023. 
