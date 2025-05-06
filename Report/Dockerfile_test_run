#chimerism_ngs pipeline image

FROM ubuntu:16.04

RUN apt-get update && apt-get -y upgrade && apt-get -y install vim sqlite3 python2.7-dev python-pip wget libatlas3-base zlib1g-dev agrep libncurses5-dev libncursesw5-dev libagg-dev ssh openssh-client openjdk-8-jre-headless unzip\
    && rm -rf /var/lib/apt/lists/\
    && wget https://repo.anaconda.com/miniconda/Miniconda2-latest-Linux-x86_64.sh\
    && mkdir /root/.conda\
    && bash Miniconda2-latest-Linux-x86_64.sh -b\
    && rm -f Miniconda2-latest-Linux-x86_64.sh



#conda commands not found without setting ENV
ENV PATH="/root/miniconda2/bin:${PATH}"
RUN conda update -n base -c defaults conda
RUN conda install -y -c bioconda tbb=2020.2 samtools=1.6 numpy bedtools=2.25.0 freebayes bcftools=1.9\
    && conda install -c anaconda biopython=1.72\
    && pip install regex==2019.3.12 joblib==0.13.2 pandas matplotlib psycopg2-binary==2.8.6 sqlalchemy pysam==0.15.4 scipy==1.2.3 sklearn==0.0

RUN mkdir -p /home/chimerism_ngs_report
COPY src/ /home/chimerism_ngs_report/src

COPY start_report.sh /home/start.sh
RUN chmod +x /home/start.sh

CMD ["/home/start.sh"]

