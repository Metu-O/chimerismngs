 
import os
import re
import pandas
import subprocess
import runchimerism
import json

def read_mutation_config(config_file):
    """
    Reads the mutation configuration file.
    Each line contains sequence, p1, p2, and mutation letters, e.g., 'sequence,50,150,C,A'.
    Returns a list of tuples with these values.
    """
    with open(config_file, 'r') as file:
        return [line.strip().split(',') for line in file.readlines()]

def apply_mutation(sequence, p1, mutation1, p2=None, mutation2=None):
    """
    Applies mutation(s) to the given sequence.
    Supports both single and paired mutations.
    """
    if p2 is not None and mutation2 is not None:
        return sequence[:p1] + mutation1 + sequence[p1+1:p2] + mutation2 + sequence[p2+1:]
    else:
        return sequence[:p1] + mutation1 + sequence[p1+1:]

def main():

    with open('config.json', 'r') as file:
        config = json.load(file)

    # Read mutation configurations
    config_file = os.path.join(config['data_path'],'configs','mutations.txt')
    mutations = read_mutation_config(config_file)

    genome_path = config['genome_path']
    Genome = os.path.join(genome_path, config['reference_fasta'])

    n = 1000  # Number of reads

    # Loop over each mutation configuration
    for idx, mutation_config in enumerate(mutations):
        inputFile = f"{os.path.join(config['validation_folder'],f'mutated_fastq_{idx}.fastq')}"
        outputFile = inputFile.replace('fastq', 'bam')

        # Generate FASTQ file for the current mutation configuration
        with open(inputFile, 'w') as fid:
            for i in range(n):
                fid.write('@readTest:01:{}\n'.format(i))
                sequence, p1, p2, mutation1, mutation2 = mutation_config
                p1 = int(p1)
                p2 = int(p2) if p2 else None
                if i>=500: #### choose your frequency
                    strg = sequence
                else: 
                    strg = apply_mutation(sequence, p1, mutation1, p2, mutation2)
                fid.write('{}\n'.format(strg))
                fid.write('+\n')
                fid.write('{}\n'.format('B' * len(strg)))

        # Align FASTQ to generate BAM
        cmd = f'''bwa mem {Genome} {inputFile} > {outputFile}'''
        subprocess.call(cmd, shell=True)

        # Sort and index the BAM file
        tmp = outputFile.replace('.bam', '_tmp.bam')
        cmd = f'''samtools sort {outputFile} -o {tmp}'''
        subprocess.call(cmd, shell=True)

        cmd = f'''mv {tmp} {outputFile}'''
        subprocess.call(cmd, shell=True)

        cmd = f'''samtools index {outputFile}'''
        subprocess.call(cmd, shell=True)

    validation_folder = config['validation_folder']
    fastq_files = [os.path.join(validation_folder, f"mutated_fastq_{str(i)}.fastq") for i in range(0, 5)]
    runchimerism.remove_files_if_exist(fastq_files)

if __name__ == "__main__":
    main()
