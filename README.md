<<<<<<< HEAD
# Chimerism NGS Pipeline

## Overview
The Chimerism NGS Pipeline is a bioinformatics pipeline that automates the processing of sequencing data to accurately calculate chimerism levels, essential for post-transplant monitoring after bone marrow transplants. The pipeline is run on a web interface using a Django-based git library called chimerismngs_django.

## Purpose
The pipeline facilitates the automated analysis of sequencing data to determine chimerism levels, which are crucial for monitoring post-transplant patients.

##Setting Up the Docker Container
Load the Docker image for the Chimerism NGS analysis pipeline:

```
sudo docker load -i /path/to/chimerismngs_clinical_dockerimage
```

## Running the Pipeline in Docker
Execute the run_clinical bash script to configure the Docker container with necessary environment settings and mount volumes for data and configuration files.

```
sh load_container
```

```
sudo docker run -i --rm --name chimerismngs_clinical --shm-size=2gb --net=host --env="DISPLAY" --volume="$HOME/.Xauthority:/root/.Xauthority:rw" \
    -v /path/to/chimerism_ngs/data:/media/data \
    -v /path/to/chimerism_ngs/repository:/media/repository \
    -v /path/to/djaproject/config:/media/config \
    -v /etc/timezone:/etc/timezone:ro \
    -v /etc/localtime:/etc/localtime:ro \
    -v /etc/sudoers.d:/etc/sudoers.d:ro \
    -v /tmp/.X11-unix:/tmp/.X11-unix:rw \
    -v ~/.ssh:/root/.ssh:ro chimerismngs_clinical
```

Replace /path/to/... with the actual paths to your data and configuration files.

## Key Components
### Packages
The Docker image includes all necessary dependencies and tools, such as:

- System Packages: vim, sqlite3, python2.7-dev, wget, zlib1g-dev, ssh, openssh-client,  openjdk-8-jre-headless, etc.
- Miniconda: Latest available for Linux x86_64 (Miniconda2)
- Conda Packages: tbb, samtools, numpy, bedtools, freebayes, bcftools, biopython, etc.
- Python Packages: regex, joblib, pandas, matplotlib, psycopg2-binary, sqlalchemy, pysam, scipy, sklearn, etc.

## Database
The pipeline uses a PostgreSQL database with the following details:

- Version: PostgreSQL 15.6
- Host: VM
- Port: 5432
- Database Name: chimerismngs
- User: postgres

## Workflow
- Configuration: Sets up the environment and parameters for the workflow.
- Realignment: Processes BAM files to ensure data precision.
- Chimerism Analysis: Counts bases, identifies informative alleles, and calculates chimerism percentages.

## Contributing
Contributions are welcome! Please fork the repository and submit pull requests. For major changes, please open an issue first to discuss what you would like to change.

## Authors
Metu Osele (metu.osele@uhhospitals.org)

## Acknowledgements
This tool is a creation of the UH Translational Lab, University Hospitals Cleveland Medical Center.


## References
Kim, J., Yun, W., Park, Y. J., Seo, J., Lee, R. D. W., Shin, S., Lee, H.-J., Kim, I. S., Choi, J. R., & Lee, S.-T. (2021). Chimerism assay using single nucleotide polymorphisms adjacent and in linkage disequilibrium enables sensitive disease relapse monitoring after hematopoietic stem-cell transplantation. Clinical Chemistry, 67(5), 781–787.
