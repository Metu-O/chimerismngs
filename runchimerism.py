import pysam
import subprocess
import numpy as np
import os
import csv
import sqlite3
import pandas as pd
import json
import bamsurgeon 
import miscellanous

'''
To-do: 1)How would you handle double donor cases?
       2)Create a database. Map out the structure of your databases 
       3)Modularity and reusability (use python classes) 
       4)How do you get negative donor values? There must be an error somewhere
       5)Consider parallel processing for CASAL step/other computational heavy steps
       6)Use torrentsuite module for realignment and variant calling or add chimerism to the cancer pipeline
'''

def run_command(command):
    """
    Run a shell command and print the output.
    """
    try:
        output = subprocess.check_output(command, shell=True, stderr=subprocess.STDOUT)
        print(output.decode())
    except subprocess.CalledProcessError as e:
        print(f"Error executing command: {e}")
        print(e.output.decode())
        raise

def create_file_path(original_file_path, new_suffix, new_extension):
    directory = os.path.dirname(original_file_path)
    file_base_name = os.path.splitext(os.path.basename(original_file_path))[0]
    new_file_name = f"{file_base_name}_{new_suffix}.{new_extension}"
    return os.path.join(directory, new_file_name)

def remove_files_if_exist(files):
    """
    Remove the specified files if they exist.
    :param files: A list of file paths to be removed.
    """
    for file in files:
        # Check if the file exists
        if os.path.exists(file):
            try:
                # Remove the file
                os.remove(file)
            except OSError as e:
                # Handle any error during file removal, e.g., permission issues
                print(f"Error removing file {file}: {e}")

def write_to_csv(chimerism_info, csv_file):
    """ Write chimerism data to a CSV file. This is used for the testing phase only"""
    with open(csv_file, 'w', newline='') as csvfile:
        fieldnames = ['Run', 'Sample', 'Mean Percent Donor Chimerism (without CASAL)', 'Mean Percent Donor Chimerism (with CASAL)', 'Sequencing Error Rate (no. of casal/total reads)', 'No. of Informative Markers']
        writer = csv.DictWriter(csvfile, fieldnames=fieldnames)
 
        writer.writeheader()
        for entry in chimerism_info:
            writer.writerow(entry)

def load_bam_file(path):
    """ Upload bam files using pysam. """
    bam = pysam.AlignmentFile(path, "rb")
    return bam
 
def load_bed_file(bed_path):
    """ Upload the hotspot BED. """
    hotspots = []
    hotspot_pairs = []
    with open(bed_path, 'r') as bed_file:
        next(bed_file)  # Skip the header line
        lines = bed_file.readlines()
       
        for i in range(0, len(lines), 2):
            parts1 = lines[i].strip().split()
            parts2 = lines[i+1].strip().split() if i+1 < len(lines) else None
 
            if len(parts1) >= 7 and parts2 and len(parts2) >= 7:
                chrom1, start1, end1, rsid1, _, _, info1 = parts1[:7]
                chrom2, start2, end2, rsid2, _, _, info2 = parts2[:7]
                
                ref_allele1 = info1.split(';')[0].replace('REF=', '')
                ref_allele2 = info2.split(';')[0].replace('REF=', '')

                alt_allele1 = info1.split(';')[1].replace('OBS=', '')
                alt_allele2 = info2.split(';')[1].replace('OBS=', '')
 
                hotspots.append((chrom1, int(start1), int(end1), ref_allele1))
                hotspots.append((chrom2, int(start2), int(end2), ref_allele2))
 
                hotspot_pairs.append(
                    ((chrom1, int(start1), ref_allele1, alt_allele1),
                     (chrom2, int(start2), ref_allele2, alt_allele2))
                )
    return hotspots, hotspot_pairs

def count_bases_at_positions(bam, bed_positions):
    """ Base count on BED defined positions. """
    base_counts = {}
    for chrom, start, end, ref in bed_positions:
        # Initialize base count dictionary
        base_counts[(chrom, start, end)] = {'A': 0, 'C': 0, 'G': 0, 'T': 0, 'N': 0}
        # Iterate over reads overlapping the position
        for read in bam.fetch(chrom, start, end):
            # Only consider reads that are not unmapped or secondary
            if not read.is_unmapped and not read.is_secondary:
                # Convert the BED start to read query position
                read_start = read.reference_start
                query_pos = start - read_start
                # Check if the position is within the read
                if 0 <= query_pos < read.query_length:
                    # Get the base at the specified position and increment count
                    base = read.query_sequence[query_pos].upper()
                    if base in base_counts[(chrom, start, end)]:
                        base_counts[(chrom, start, end)][base] += 1
    return base_counts

def is_mutation_or_wildtype_present(read, pos1, pos2, ref1, ref2, alt1, alt2):

    """
    Check if the read contains mutations or wildtype alleles at paired locations.
    Each hotspot pair contains two tuples: (chromosome, position, reference allele, alternate allele).
    """

    sequence = read.query_sequence
    
    if read.reference_start <= pos1 <= read.reference_end and read.reference_start <= pos2 <= read.reference_end:
        read_pos1 = pos1 - read.reference_start
        read_pos2 = pos2 - read.reference_start
        if read_pos1 < 0 or read_pos1 >= len(sequence) or read_pos2 < 0 or read_pos2 >= len(sequence):
            # One or both positions are outside the read
            return False
        try:
            base_at_pos1 = sequence[read_pos1] 
            base_at_pos2 = sequence[read_pos2] 
        except:
            base_at_pos1 = None
            base_at_pos2 = None
        # Check if the base matches either the reference or the alternate allele at each position
        if (base_at_pos1 == ref1 and base_at_pos2 == ref2) or (base_at_pos1 == alt1 and base_at_pos2 == alt2):
            # The read has the expected mutation/wildtype at paired locations
            return True
    return False

def filter_bam_for_casal(chimera_bam_path, hotspot_pairs,reference_fasta):
    """
    Filter a BAM file for reads containing mutations at paired locations (CASAL).
    """
    filtered_bam_path = create_file_path(chimera_bam_path, 'casal_filtered', 'bam')
    input_bam = pysam.AlignmentFile(chimera_bam_path, "rb")
    output_bam = pysam.AlignmentFile(filtered_bam_path, "wb", template=input_bam)

    total_reads = 0
    false_positives = 0 
    true_positives = 0 

    for (chrom1, pos1, ref1, alt1), (chrom2, pos2, ref2, alt2) in hotspot_pairs:
        #print(chrom1, pos1, pos2)
        for read in input_bam.fetch(chrom1, pos1, pos2):
            total_reads += 1 
            if is_mutation_or_wildtype_present(read, pos1, pos2, ref1, ref2, alt1, alt2):
                true_positives += 1 
                output_bam.write(read)
            else:
                false_positives += 1 

    input_bam.close()
    output_bam.close()
    false_positive_rate = false_positives/total_reads if total_reads > 0 else 0 
    false_postive_percent = false_positive_rate * 100
    filtered_sorted_bam = process_bam(filtered_bam_path,reference_fasta,sort=True)
    print(f"Total reads: {total_reads}\nTrue positives: {true_positives}\nFalse positives: {false_positives}")
    return filtered_sorted_bam, false_postive_percent
            
def process_bam(bam_file_path, reference_fasta, sort=None, vcf=None):
    """
    Process BAM file: Sort, index, call variants, and filter.
    """
    # Define file names based on original BAM file paths
    #sorted_bam = create_file_path(bam_file_path, 'sorted', 'bam')
    metrics_file = create_file_path(bam_file_path, 'metrics', 'txt')
    vcf_file = create_file_path(bam_file_path, 'vcf', 'vcf')
    filtered_vcf = create_file_path(bam_file_path, 'filtered', 'vcf')
    
    if sort == True:
        # Sort BAM file
        print(f"Sorting {bam_file_path}...")
        run_command(f"samtools sort -o {bam_file_path} {bam_file_path}")
    
        #Index the sorted BAM file
        print(f"Indexing {bam_file_path}...")
        run_command(f"samtools index {bam_file_path}")
   
    if vcf == True:
        # Call variants with bcftools and compress VCF
        print(f"Calling variants in {bam_file_path}...")
        run_command(f"bcftools mpileup -Ou -f {reference_fasta} {bam_file_path} | bcftools call -mv -Oz -o {vcf_file}.gz")
 
        # Index the compressed VCF file
        print(f"Indexing {vcf_file}.gz...")
        run_command(f"tabix -p vcf {vcf_file}.gz")
 
        # Filter variants based on quality and depth, compress the output
        print(f"Filtering variants in {vcf_file}.gz...")
        run_command(f"bcftools filter -s LOWQUAL -e '%QUAL<20 || DP<10' {vcf_file}.gz -Oz -o {filtered_vcf}.gz")
 
        # Index the compressed, filtered VCF file
        print(f"Indexing {filtered_vcf}.gz...")
        run_command(f"tabix -p vcf {filtered_vcf}.gz")
   
        print(f"Processed and filtered variants for {os.path.basename(bam_file_path)}")
    
    files = [vcf_file, f"{vcf_file}.gz", f"{vcf_file}.gz.tbi", filtered_vcf]
    remove_files_if_exist(files)
    return bam_file_path

def validation(reference_fasta, hotspot_pairs, validation_files):
    """
    validate casal filtering using insilco bam
    """
    bamsurgeon.main()

    false_positive_rates = []
    for bam_file in validation_files:
        print(f"\nValidating {os.path.basename(bam_file)}...\n")
        filtered_sorted_bam, false_postive_percent = filter_bam_for_casal(bam_file, hotspot_pairs, reference_fasta)
        false_positive_rates.append(false_postive_percent)
    
    print(false_positive_rates)
    for i in false_positive_rates:
        if i != 50.0:
            return "Fail"
    return "Pass"

def index_vcf(vcf_path):
    run_command(f"bcftools index -t -f {vcf_path}")
 
def is_homozygous(genotype):
    return genotype[0] == genotype[1]

def is_defined(genotype):
    return None not in genotype and genotype != ('.', '.')

def get_genotype_at_position(variants, chrom, start, end):
    """
    Retrieve the genotype at a specific position from the VCF.
    If no variant is called at the position, assume it is the reference (0,0).
    """
    for variant in variants.fetch(chrom, start, end):
        if variant.start == start:
            return variant.samples[0]['GT']
    return (0, 0)  # Assume reference if no variant is present

def select_informative_alleles(donor_vcf_path, recipient_vcf_path, hotspots):
    """
    Identify informative recipient alleles by comparing both variants and reference alleles.
    """
    informative_allele_dict = {}
    donor_variants = pysam.VariantFile(donor_vcf_path)
    recipient_variants = pysam.VariantFile(recipient_vcf_path)
    # Iterate through hotspots, which include the reference base (REF)
    for chrom, start, end, ref in hotspots:

        donor_variant = next(donor_variants.fetch(chrom, start, end),None) 
        recipient_variant = next(recipient_variants.fetch(chrom, start, end),None) 

        donor_gt = get_genotype_at_position(donor_variants, chrom, start, end)
        rec_gt = get_genotype_at_position(recipient_variants, chrom, start, end)
        
        if is_homozygous(donor_gt):
            donor_allele = ref if donor_gt == (0, 0) else donor_variant.alleles[donor_gt.index(1)]
            if donor_gt == (0,0):
                recipient_allele = ref if rec_gt == (0, 0) else recipient_variant.alleles[rec_gt.index(1)]
            else:
                recipient_allele = ref 
 
            # Determine if the alleles are different and therefore informative
            if donor_allele != recipient_allele:
                informative_allele_dict[(chrom, start)] = {
                'donor_allele': donor_allele,
                'recipient_allele': recipient_allele,
                'recipient_zygosity': 'homozygous' if is_homozygous(rec_gt) else 'heterozygous'
            }
    return informative_allele_dict

def count_bases_informative_alleles(chimera_bam_path, informative_alleles):
    """
    Count bases on informative alleles in the chimera sample without using pileup.
    """
    chimera_bam = pysam.AlignmentFile(chimera_bam_path, "rb")
    base_counts = {}
 
    for chrom, pos in informative_alleles.keys():
        # Initialize count dictionary
        counts = {"A": 0, "C": 0, "G": 0, "T": 0, "N": 0}
        # Fetch reads that overlap the allele position
        for read in chimera_bam.fetch(chrom, pos, pos+1):
            # Calculate the read position on the reference genome
            read_pos_on_ref = read.reference_start
            # Iterate through each base in the aligned segment
            for qpos, refpos in read.get_aligned_pairs(matches_only=True):
                # Check if the reference position is within the allele specific position
                if pos <= refpos < pos+1:
                    # Extract the base at the query position and increment the count
                    if 0 <= qpos < len(read.query_sequence):
                        base = read.query_sequence[qpos]
                        counts[base] += 1
        base_counts[(chrom, pos)] = counts
    return base_counts

def calculate_chimerism(informative_allele_dict, base_counts):
    """
    Calculate chimerism based on informative alleles and their respective base counts in the chimera.
   
    :param informative_allele_dict: Dictionary with informative alleles and associated donor and recipient alleles.
    :param base_counts: Dictionary with counts of bases for each allele position in the chimera sample.
    :return: Mean percent recipient chimerism.
    """
    chimerism_values = []
   
    for position, alleles in informative_allele_dict.items():
        donor_allele = alleles['donor_allele']
        recipient_allele = alleles['recipient_allele']
        zygosity = alleles['recipient_zygosity']
        counts = base_counts.get(position, {})

        # Extract the counts for the donor and recipient alleles
        A = counts.get(donor_allele, 0)
        B = counts.get(recipient_allele, 0)
       
        # Determine chimerism using the provided formulas
        chimerism = np.where(B == 0, 0, 2 * (B / (A + B)) if zygosity == 'heterozygous' else B / (A + B))
        
        # Convert to percentage and add to the list
        chimerism_values.append(chimerism * 100)

    print("\nChecking chimerism values in this sample")
    print(chimerism_values)
    # Calculate the mean percent recipient chimerism
    mean_chimerism = sum(chimerism_values) / len(chimerism_values) if chimerism_values else 0
    return mean_chimerism

def main():

    with open('config.json', 'r') as file:
        config = json.load(file)

    base_path = config['input_path']
    genome_path = config['genome_path']
    bed_file = os.path.join(genome_path, config['bed_file'])
    reference_fasta = os.path.join(genome_path, config['reference_fasta'])
    hotspots, hotspot_pairs = load_bed_file(bed_file)
    chimerism_info_csv = os.path.join(config['output_path'],'chimerism_percentages.csv')
    chimerism_info = []

    #validate casal filtering
    validation_folder = config['validation_folder']
    validation_files = [os.path.join(validation_folder, f"mutated_bam_{str(i)}.bam") for i in range(0, 5)]
    validation_result = validation(reference_fasta, hotspot_pairs, validation_files)

    if validation_result == 'Fail':
        print(f"\nValidation Step Failed")
        return

    # Define runs and associated file paths in a dictionary
    runs = {
        'S5-0186-409': {
            'donor_bam': os.path.join(base_path, 'S5-0186-409_90/IonXpress_090_rawlib.bam'),
            'recipient_bam': os.path.join(base_path, 'S5-0186-409_91/IonXpress_091_rawlib.bam'),
            'post_bams': [os.path.join(base_path, f'S5-0186-409_{i}/IonXpress_{str(i).zfill(3)}_rawlib.bam') for i in range(92, 96)],
            'donor_vcf': os.path.join(base_path,'S5-0186-409_90/IonXpress_090_rawlib_filtered.vcf.gz'),
            'recipient_vcf': os.path.join(base_path, 'S5-0186-409_91/IonXpress_091_rawlib_filtered.vcf.gz')
        },
        'S5-0007-579': {
            'donor_bam': os.path.join(base_path, 'S5-0007-579_78/IonXpress_078_rawlib.bam'),
            'recipient_bam': os.path.join(base_path, 'S5-0007-579_79/IonXpress_079_rawlib.bam'),
            'post_bams': [os.path.join(base_path, f'S5-0007-579_{i}/IonXpress_{str(i).zfill(3)}_rawlib.bam') for i in range(80, 85)],
            'donor_vcf': os.path.join(base_path, 'S5-0007-579_78/IonXpress_078_rawlib_filtered.vcf.gz'),
            'recipient_vcf': os.path.join(base_path, 'S5-0007-579_79/IonXpress_079_rawlib_filtered.vcf.gz')
        },
       'S5-0007-596': {
            'donor_bam': os.path.join(base_path, 'S5-0007-596_17/IonXpress_017_rawlib.bam'),
            'recipient_bam': os.path.join(base_path, 'S5-0007-596_18/IonXpress_018_rawlib.bam'),
            'post_bams': [os.path.join(base_path, f'S5-0007-596_{i}/IonXpress_{str(i).zfill(3)}_rawlib.bam') for i in range(19, 27)],
            'donor_vcf': os.path.join(base_path, 'S5-0007-596_17/IonXpress_017_rawlib_filtered.vcf.gz'),
            'recipient_vcf': os.path.join(base_path, 'S5-0007-596_18/IonXpress_018_rawlib_filtered.vcf.gz')
        },
        'S5-0007-594': {
            'donor_bam': os.path.join(base_path, 'S5-0007-594_81/IonXpress_081_rawlib.bam'),
            'recipient_bam': os.path.join(base_path, 'S5-0007-594_82/IonXpress_082_rawlib.bam'),
            'post_bams': [os.path.join(base_path, f'S5-0007-594_{i}/IonXpress_{str(i).zfill(3)}_rawlib.bam') for i in range(83, 91)],
            'donor_vcf': os.path.join(base_path, 'S5-0007-594_81/IonXpress_081_rawlib_filtered.vcf.gz'),
            'recipient_vcf': os.path.join(base_path, 'S5-0007-594_82/IonXpress_082_rawlib_filtered.vcf.gz')
        },
    }

    for run_id, files in runs.items():
        print(f"Processing run: {run_id}")
        #process donor and recipient BAM files
        process_bam(files['donor_bam'], reference_fasta, vcf=True)
        process_bam(files['recipient_bam'], reference_fasta, vcf=True)

        #Select informative recipient alleles
        informative_allele_dict = select_informative_alleles(files['donor_vcf'], files['recipient_vcf'], hotspots)
        

        # process each post-transplant BAM file
        for post_bam in files['post_bams']:
            
            process_bam(post_bam, reference_fasta)
    
            # Perform CASAL filtering
            casal_filtered_bam_file, sequencing_error_rate = filter_bam_for_casal(post_bam, hotspot_pairs, reference_fasta)

            # Count bases for informative alleles in the original chimera sample (without CASAL)
            original_informative_chimera_base_counts = count_bases_informative_alleles(post_bam, informative_allele_dict)
    
            # Calculate the mean percent recipient chimerism for the original sample
            original_recip_mean_chimerism = calculate_chimerism(informative_allele_dict, original_informative_chimera_base_counts)
            original_donor_mean_chimerism = 100 - original_recip_mean_chimerism
    
            # Count bases for informative alleles in the CASAL filtered chimera sample
            filtered_informative_chimera_base_counts = count_bases_informative_alleles(casal_filtered_bam_file, informative_allele_dict)
    
            # Calculate the mean percent recipient chimerism for the CASAL filtered sample
            filtered_recip_mean_chimerism = calculate_chimerism(informative_allele_dict, filtered_informative_chimera_base_counts)
            filtered_donor_mean_chimerism = 100 - filtered_recip_mean_chimerism

            print(f"\nThe Mean Percent Donor Chimerism for {os.path.basename(os.path.dirname(post_bam))} (without CASAL) is {original_donor_mean_chimerism:.2f}%")
            print(f"The Mean Percent Donor Chimerism for {os.path.basename(os.path.dirname(post_bam))} (with CASAL) is {filtered_donor_mean_chimerism:.2f}%\n")

            # Store chimerism information
            info = {
                'Run': run_id,
                'Sample': os.path.basename(os.path.dirname(post_bam)).split('_')[1],
                'Mean Percent Donor Chimerism (without CASAL)': f"{original_donor_mean_chimerism:.2f}%",
                'Mean Percent Donor Chimerism (with CASAL)': f"{filtered_donor_mean_chimerism:.2f}%",
                'Sequencing Error Rate (no. of casal/total reads)': f"{sequencing_error_rate:.2f}%",
                'No. of Informative Markers': len(informative_allele_dict)
                    }
            chimerism_info.append(info)

    # Write the results to a CSV file
    write_to_csv(chimerism_info,chimerism_info_csv)
    print(chimerism_info)
    miscellanous.main()

if __name__ == "__main__":
    main()

