from __future__ import division

__author__ = "Metu Osele, metuosele97@gmail.com"
__date__ = "November 17, 2023"

from bamsmodule import Bamsmodule
from collections import OrderedDict
import bamsmodule
import filesmodule
import csv
import dbs
import multiProcess
import numpy as np
import os
import pandas as pd
import psycopg2
import subprocess
import logging

class Runchimerism(object):

    def __init__(self, runParameters):
        
        self.runParameters = runParameters
        self.runid = runParameters['runid']
        self.local_db = self.runParameters['local_db'] 
        self.hotspots = self.local_db['hotspots'][['chromosome', 'start_position', 'end_position', 'ref_allele']]
        self.hotspot_pairs = self.local_db['hotspot_pairs'][['chromosome1', 'start1', 'ref_allele1', 'alt_allele1', 'chromosome2', 'start2', 'ref_allele2', 'alt_allele2']]
        roles = self.get_roles()
        self.donor_brcs, self.recip_brcs, self.post_brcs = roles['donor'], roles['recipient'], roles['post']
        logging.basicConfig(filename='chimerism.log', level=logging.INFO)
        
        ##ADDED self.runParameters['bams'] AND self.runParameters['vcfs'] FOR TRIAL RUNS. 
        ##NOT NEEDED IN NORMAL RUNS. There are in /media/data/runinfo.json
        #self.runParameters['bams'] = self.runParameters['test_single_donor']['bams']
        #self.runParameters['vcfs'] = self.runParameters['test_single_donor']['vcfs']
        #self.runParameters['bams'] = self.runParameters['test_double_donor']['bams']
        #self.runParameters['vcfs'] = self.runParameters['test_double_donor']['vcfs']
        #self.runParameters['bams'] = self.runParameters['test_single_donor']['bams']
        #self.runParameters['vcfs'] = self.runParameters['test_single_donor']['vcfs']
        self.runParameters['bams'] = self.runParameters['test_single_donor_one']['bams']
        self.runParameters['vcfs'] = self.runParameters['test_single_donor_one']['vcfs']
        
        
        

    def get_roles(self):
        df = self.local_db['mstl_sequencer'][
            (self.local_db['mstl_sequencer']['sequencer_name'] == 
            self.runid.split('-')[0] + '-' + self.runid.split('-')[1]) & 
            (self.local_db['mstl_sequencer']['run_number'] == int(self.runid.split('-')[2]))
            ]
        roles = {
            'donor': df[df['tests_ordered'] == 'CHDON']['barcode'].tolist(),
            'recipient': df[df['tests_ordered'] == 'CHPE1']['barcode'].tolist(),
            'post': df[df['tests_ordered'] == 'CHPCO']['barcode'].tolist()
        }
        return roles
        
    def is_homozygous(self, genotype):
        return (genotype[0] == genotype[1])

    def get_genotype_at_position(self, variants, chrom, start, end):
        """
        Retrieve the genotype at a specific position from the VCF.
        If no variant is called at the position, assume it is the reference (0,0).
        """
        for variant in variants.fetch(chrom, start, end):
            if variant.start == start:
                return variant.samples[0]['GT']
        return (0, 0)  # Assume reference if no variant is present

    def select_informative_alleles(self):
        """
        Identify informative recipient alleles by comparing both variants and reference alleles.
        For double donors, ensure both donors are homozygous and have the same allele.
        """
        informative_allele_dict = {}
        hotspots = self.hotspots

        donor_variants_list = [bamsmodule.Bamsmodule([self.runParameters['vcfs'][str(brc)]]).variantfile() for brc in self.donor_brcs]
        recipient_variants = bamsmodule.Bamsmodule([self.runParameters['vcfs'][str(self.recip_brc)]]).variantfile()

        for row in hotspots.itertuples():
            chrom = row.chromosome
            start = row.start_position
            end = row.end_position
            ref = row.ref_allele

            donor_genotypes = [self.get_genotype_at_position(donor_variants, chrom, start, end) for donor_variants in donor_variants_list]

            if donor_genotypes[0][0] == None or donor_genotypes[0][1] == None:
                continue ###NEED TO CHECK THIS!!!!
        
            rec_gt = self.get_genotype_at_position(recipient_variants, chrom, start, end)

            if not all(self.is_homozygous(gt) for gt in donor_genotypes):
                continue  # Skip if donors are not homozygous

            donor_alleles = [ref if gt == (0, 0) else next(donor_variants_list[i].fetch(chrom, start, end)).alleles[gt[0]][0] for i, gt in enumerate(donor_genotypes)]
            
            if len(donor_alleles) == 2 and donor_alleles[0] != donor_alleles[1]:
                continue  # Skip if double donors don't have the same allele

            # Check if recipient genotype is valid and fetch the allele
            if all(g in [0, 1] for g in rec_gt):
                recipient_allele = ref if rec_gt == (0, 0) else next(recipient_variants.fetch(chrom, start, end)).alleles[rec_gt[0]][0]
                if donor_alleles[0] != recipient_allele:
                    informative_allele_dict[(chrom, start)] = {
                        'donor_allele': donor_alleles[0],
                        'recipient_allele': recipient_allele,
                        'recipient_zygosity': 'homozygous' if self.is_homozygous(rec_gt) else 'heterozygous'
                    }
            else:
                continue  # Skip if recipient genotype is not valid
        if len(informative_allele_dict) < 3:
            logging.error("Insufficient informative alleles: %s"%(len(informative_allele_dict)))
            print("Insufficient informative alleles: %s"%(len(informative_allele_dict)))
            return
        return informative_allele_dict

    def count_bases_informative_alleles(self, double_donor=None):
        """
        Count bases on informative alleles in the chimera sample without using pileup.
        """

        informative_alleles_dict = self.select_informative_alleles()
    
        samples = OrderedDict()
        if self.is_post:
            post_bam_module = Bamsmodule([self.chimera_bam_path, self.hotspot_pairs])
            samples['post'] = post_bam_module
        else:
            recip_bam_module = Bamsmodule([self.recip_bam_path, self.hotspot_pairs])
            donor_bam_module = Bamsmodule([self.donor_bam_path, self.hotspot_pairs])
            samples['recipient'] = recip_bam_module
            samples['donor'] = donor_bam_module

        base_counts = OrderedDict()

        for role, bam_module in samples.items():
            if role in ['post']:
                filtered_bam_path, false_positive_percent = bam_module.filter_bam_for_casal()
                
                bamsmodule.Bamsmodule([filtered_bam_path]).sort()
                bamsmodule.Bamsmodule([filtered_bam_path]).indexing()
                filtered_bam = bamsmodule.Bamsmodule([filtered_bam_path]).alignmentfile()
            
                base_counts[role] = OrderedDict()

                for chrom, pos in informative_alleles_dict:
                    counts = {"A": 0, "C": 0, "G": 0, "T": 0, "N": 0}
                    for read in filtered_bam.fetch(chrom, pos, pos+1):
                        for qpos, refpos in read.get_aligned_pairs(matches_only=True):
                            if pos <= refpos < pos+1:
                                if 0 <= qpos < len(read.query_sequence):
                                    base = read.query_sequence[qpos]
                                    counts[base] += 1
                    base_counts[role][(chrom, pos)] = counts

        return base_counts, informative_alleles_dict
        
    def calculate_chimerism(self):
        """
        Calculate chimerism based on informative alleles and their respective base counts in the chimera.
   
        :param informative_allele_dict: Dictionary with informative alleles and associated donor and recipient alleles.
        :param base_counts: Dictionary with counts of bases for each allele position in the chimera sample.
        :return: Mean percent recipient chimerism and Mean percent donor chimerism.
        """

        chimerism_values = []
        
        base_counts, informative_alleles_dict = self.count_bases_informative_alleles()
        role = ['post']
    
        for position, alleles in informative_alleles_dict.items():
            donor_allele = alleles['donor_allele']
            recipient_allele = alleles['recipient_allele']
            zygosity = alleles['recipient_zygosity']
            base_counts_role = base_counts.get(role[0], {})
            counts = base_counts_role.get(position, {})
            A = counts.get(donor_allele, 0)
            B = counts.get(recipient_allele, 0)
            Total = A + B
        
            ## Determine chimerism using the provided formulas
            chimerism = np.where(B == 0, 0, 2 * (B / (Total)) if zygosity == 'heterozygous' else B / (Total))
            # Convert to percentage and add to the list
            chimerism_values.append(chimerism * 100)

        mean_chimerism = sum(chimerism_values) / len(chimerism_values) if chimerism_values else 0
        donor_mean_chimerism = 100 - mean_chimerism
        return mean_chimerism, donor_mean_chimerism

    def calculate_double_donor_chimerism(self):
        """
        Calculate chimerism for double donor scenarios.
        """
        # Step 1: Calculate initial donor mean chimerism
        recipient_contribution = self.calculate_chimerism()[0]
        initial_chimerism = self.calculate_chimerism()[1]
        
        # Step 2: Change the two donors to recipient and donor and recalculate
        self.update_double_donor()
        recalculated_chimerism = self.calculate_chimerism()
        
        # Step 3: Calculate the proportionate contributions of each donor
        donor1_contribution = (recalculated_chimerism[0] * initial_chimerism) / 100.0
        donor2_contribution = (recalculated_chimerism[1] * initial_chimerism) / 100.0
        return recipient_contribution, donor1_contribution, donor2_contribution

    def update_double_donor(self):
        """
        Update the roles in double donor cases for recalculation.
        """
        self.recip_brc, self.donor_brcs = str(self.donor_brcs[0]),[str(self.donor_brcs[1])]                                                       

        
    def store_original_roles(self):
        """ Store the original roles of donors and recipients """
        self.original_recip_brc = self.recip_brc
        self.original_donor_brcs = list(self.donor_brcs)
    

    def reset_roles(self):
        """ Reset the roles to the original configuration """
        self.recip_brc = self.original_recip_brc
        self.donor_brcs = list(self.original_donor_brcs)

    def process_single_donor(self, results):
        for self.post_brc in self.post_brcs:
            print('\nRunning Post Transplant Analysis for Barcode ' + str(self.post_brc))
            self.is_post = True
            self.chimera_bam_path = self.runParameters['bams'][str(self.post_brc)]
            recipient_contribution, donor_contribution = self.calculate_chimerism()
            print("\nDonor Contribution: {:.2f}%".format(donor_contribution))
            print("Recipient Contribution: {:.2f}%".format(recipient_contribution))
            barcode = self.post_brc
            results[barcode] = {
                'Donor1 Contribution': "{:.2f}%".format(donor_contribution),
                'Donor2 Contribution': "",
                'Recipient Contribution': "{:.2f}%".format(recipient_contribution)
            }

    def process_double_donor(self, results):
        for self.post_brc in self.post_brcs:
            self.store_original_roles()
            print('\nRunning Post Transplant Analysis for Barcode ' + str(self.post_brc))
            self.is_post = True
            self.chimera_bam_path = self.runParameters['bams'][str(self.post_brc)]
            recipient_contribution, donor1_contribution, donor2_contribution = self.calculate_double_donor_chimerism()
            print("\nDonor 1 Contribution: {:.2f}%".format(donor1_contribution))
            print("Donor 2 Contribution: {:.2f}%".format(donor2_contribution))
            print("Recipient Contribution: {:.2f}%".format(recipient_contribution))
            #exit()
            barcode = self.post_brc
            results[barcode] = {
                'Donor1 Contribution': "{:.2f}%".format(donor1_contribution),
                'Donor2 Contribution': "{:.2f}%".format(donor2_contribution),
                'Recipient Contribution': "{:.2f}%".format(recipient_contribution)
            }
            self.reset_roles()

    def run(self):
        print("\n============ Starting Chimerism Calculations ============")
        results = {}
        if len(self.recip_brcs) == 1:
            self.recip_brc = self.recip_brcs[0]
            self.recip_bam_path = self.runParameters['bams'][str(self.recip_brc)]
        else:
            return

        if len(self.donor_brcs) == 1:
            print("\nSingle Donor Analysis:")
            print '\nDonor: ', self.donor_brcs[0]
            self.donor_bam_path = self.runParameters['bams'][str(self.donor_brcs[0])]
            self.process_single_donor(results)
            
        elif len(self.donor_brcs) == 2:
            print("\nDouble Donor Analysis:")
            print '\nDonor 1: ', self.donor_brcs[0]
            print '\nDonor 2: ', self.donor_brcs[1]
            self.donor_bam_paths = [self.runParameters['bams'][str(brc)] for brc in self.donor_brcs]
            self.process_double_donor(results)
        else:
            print("Error: Invalid number of donors. Expected 1 or 2 donors.")
            return

        if len(self.recip_brcs) != 1:
            print("Error: Invalid number of recipients. Expected 1 recipient.")
            return

        # Output the results to a CSV file
        column_names = ['Barcode', 'Donor1 Contribution', 'Donor2 Contribution', 'Recipient Contribution']
        filesmodule.Filesmodule([self.runid + '_chimerism_results.csv']).output_to_csv(results,column_names)

        print("\n================ Chimerism Run Completed ================")
        YELLOW = '\033[93m'
        RESET_COLOR = '\033[0m'
        print(YELLOW + "Note: Open 'chimerism.log' to see detailed logging." + RESET_COLOR)



        

    