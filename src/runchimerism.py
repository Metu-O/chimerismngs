from __future__ import division

__author__ = "Metu Osele, metuosele97@gmail.com"
__date__ = "November 17, 2023"

from bamsmodule import Bamsmodule
from collections import OrderedDict
import bamsmodule
import dbs
import numpy as np
import outlier_detector
import scipy.stats as stats
import os
import re
import pandas as pd
import logging
import utils
import ast

class Runchimerism(object):

    def __init__(self, runParameters):
        
        self.runParameters = runParameters
        self.runid = runParameters['runid']

        self.mstl_sequencer =  self.runParameters['local_db']['mstl_sequencer']
        self.mstl_control_sequencer =  self.runParameters['local_db']['mstl_control_sequencer']
        self.mstl_control_metrics =  self.runParameters['local_db']['mstl_control_metrics']
        self.mstl_specimen =  self.runParameters['local_db']['mstl_specimen']
        self.pre_transplant =  self.runParameters['local_db']['pre_transplant']
        self.params = self.runParameters['local_db']['params_parameters']
        self.hotspots = self.runParameters['local_db']['hotspots'][['chromosome', 'start_position', 'end_position', 'ref_allele','marker']]
        self.hotspot_pairs = self.runParameters['local_db']['hotspot_pairs'][['chromosome1', 'start1', 'ref_allele1', 'alt_allele1', 'chromosome2', 'start2', 'ref_allele2', 'alt_allele2']]
        
        logging.basicConfig(filename='chimerism.log', level=logging.INFO)

    def get_marker(self, row, hotspots):
        chromosome = row['chromosome']
        position = row['position']
        marker = hotspots[(hotspots["chromosome"] == chromosome)
                        & (hotspots["start_position"] == position)]
        return marker.iloc[0]['marker']

    def merge_sequencer_specimen_data(self):
        sequencer_name = self.runParameters['sequencer_name']
        run_number = self.runParameters['run_number']

        # Filter data based on sequencer name and run number
        sequencer_data = self.mstl_sequencer[
            (self.mstl_sequencer['sequencer_name'] == sequencer_name) &
            (self.mstl_sequencer['run_number'] == run_number)
        ]

        # Merge with mstl_specimen to get mrn using common order_id
        merged_data = pd.merge(sequencer_data, self.mstl_specimen, on='order_id', how='left')
        merged_data['tests_ordered'] = merged_data['tests_ordered_x']
        merged_data = merged_data[['sequencer_name', 'run_number', 'barcode', 'order_id', 'tests_ordered', 'mrn']]
        merged_data = merged_data.drop_duplicates()

        # Ensure run_number and barcode are integers
        merged_data['run_number'] = pd.to_numeric(merged_data['run_number'], errors='coerce').fillna(0).astype(int)
        merged_data['barcode'] = pd.to_numeric(merged_data['barcode'], errors='coerce').fillna(0).astype(int)

        # Find additional rows that share the same mrn but may not have sequencer_name and run_number
        additional_data = pd.merge(self.mstl_sequencer, self.mstl_specimen, on='order_id', how='right')
        additional_data = additional_data[additional_data['mrn'].isin(merged_data['mrn'])]
        additional_data['tests_ordered'] = additional_data['tests_ordered_x']

        # Filter additional data to include only rows with 'CHPE1' or 'CHDON' in tests_ordered
        additional_data = additional_data[
            additional_data['tests_ordered'].str.contains('CHPE1|CHDON', na=False)
        ]

        # Ensure run_number and barcode are integers in additional_data
        additional_data['run_number'] = pd.to_numeric(additional_data['run_number'], errors='coerce').fillna(0).astype(int)
        additional_data['barcode'] = pd.to_numeric(additional_data['barcode'], errors='coerce').fillna(0).astype(int)

        # Combine the original merged data with the filtered additional data
        combined_data = pd.concat([merged_data, additional_data], ignore_index=True)
        combined_data = combined_data.drop_duplicates(subset=['sequencer_name', 'run_number', 'barcode', 'order_id', 'tests_ordered', 'mrn'])

        # Find donor rows from pre_transplant table
        pre_transplant_data = self.pre_transplant[self.pre_transplant['recip_mrn'].isin(combined_data['mrn'])]
        donor_order_ids = pre_transplant_data['donor_order_id']

        # Get donor rows using donor_order_id to order_id in mstl_specimen
        donor_specimen_data = self.mstl_specimen[self.mstl_specimen['order_id'].isin(donor_order_ids)]
        donor_data = pd.merge(self.mstl_sequencer, donor_specimen_data, on='order_id', how='inner')
        donor_data['tests_ordered'] = donor_data['tests_ordered_x']

        # Ensure run_number and barcode are integers in donor_data
        donor_data['run_number'] = pd.to_numeric(donor_data['run_number'], errors='coerce').fillna(0).astype(int)
        donor_data['barcode'] = pd.to_numeric(donor_data['barcode'], errors='coerce').fillna(0).astype(int)

        # Combine with combined_data
        combined_data = pd.concat([combined_data, donor_data], ignore_index=True)
        combined_data = combined_data.drop_duplicates(subset=['sequencer_name', 'run_number', 'barcode', 'order_id', 'tests_ordered', 'mrn'])

        combined_data = combined_data[['sequencer_name', 'run_number', 'barcode', 'order_id', 'tests_ordered', 'mrn']]
        return combined_data

    def process_recipient_donor_data(self, merged_data, rerun_dict=None):
        results = []
        donor1_id = rerun_dict.get('donor1') if rerun_dict else None
        donor2_id = rerun_dict.get('donor2') if rerun_dict else None

        for index, row in merged_data.iterrows():
            mrn_data = self.pre_transplant[self.pre_transplant['recip_mrn'] == row['mrn']]
            
            if len(mrn_data) > 0:
                recipient_info = merged_data[merged_data['order_id'] == mrn_data.iloc[0]['recip_order_id']].iloc[0]
                row_data = {
                    'recipient_runid': recipient_info['sequencer_name'] + '-' + str(recipient_info['run_number']),
                    'recipient_barcode': recipient_info['barcode']
                }

                if donor1_id:
                    donor_info = merged_data[merged_data['order_id'] == donor1_id].iloc[0]
                    row_data['donor1_runid'] = donor_info['sequencer_name'] + '-' + str(donor_info['run_number'])
                    row_data['donor1_barcode'] = donor_info['barcode']

                if donor2_id:
                    donor_info = merged_data[merged_data['order_id'] == donor2_id].iloc[0]
                    row_data['donor2_runid'] = donor_info['sequencer_name'] + '-' + str(donor_info['run_number'])
                    row_data['donor2_barcode'] = donor_info['barcode']
                else:
                    for j in range(len(mrn_data)):  # Handle all donors based on donor_number
                        donor_info = merged_data[merged_data['order_id'] == mrn_data.iloc[j]['donor_order_id']].iloc[0]
                        donor_number = mrn_data.iloc[j]['donor_number']
                        row_data['{}_runid'.format(donor_number)] = donor_info['sequencer_name'] + '-' + str(donor_info['run_number'])
                        row_data['{}_barcode'.format(donor_number)] = donor_info['barcode']

                merged_row_data = dict(row)  # Convert row (a Series) to a dictionary
                merged_row_data.update(row_data)
                results.append(merged_row_data)

        return results

    def parse_rerun_string(self, rerun):
        rerun_dict = {}
        entries = rerun.split(';')
        for entry in entries:
            key, value = entry.split(':')
            rerun_dict[key] = value
        return rerun_dict

    def get_roles(self):
        mergedd_data = self.merge_sequencer_specimen_data()


        conditions = (
                (mergedd_data['sequencer_name'] != -1) & (mergedd_data['sequencer_name'] != '') &
                (mergedd_data['run_number'] != -1) & (mergedd_data['run_number'] != '') &
                (mergedd_data['barcode'] != -1) & (mergedd_data['barcode'] != '')
                )

        merged_data = mergedd_data[conditions]

        results = self.process_recipient_donor_data(merged_data)

        # Handling control data
        control_metrics = self.mstl_control_metrics[self.mstl_control_metrics['panel'].isin(self.mstl_control_sequencer['panel'])]

        control_sequencer_data = self.mstl_control_sequencer[
            (self.mstl_control_sequencer['sequencer_name'] == self.runParameters['sequencer_name']) & 
            (self.mstl_control_sequencer['run_number'] == self.runParameters['run_number'])
        ]

        merged_data = pd.merge(control_metrics, control_sequencer_data, on='panel', how='inner')
        merged_data = merged_data[['sequencer_name', 'run_number', 'barcode', 'recipient', 'donor1', 'donor2', 'panel']]
        merged_data['tests_ordered'] = 'Control'

        sequencer_details = self.mstl_sequencer[['order_id', 'sequencer_name', 'run_number', 'barcode']]
        sequencer_details['runid'] = sequencer_details['sequencer_name'] + '-' + sequencer_details['run_number'].astype(str)
        sequencer_details = sequencer_details[['order_id', 'runid', 'barcode']]
        
        for role in ['recipient', 'donor1', 'donor2']:
            role_data = sequencer_details.rename(columns={
                'order_id': role,
                'barcode': '{}_barcode'.format(role),
                'runid': '{}_runid'.format(role)
            })

            merged_data = pd.merge(merged_data, role_data, on=role, how='left')

        mrn_details = self.mstl_specimen[['order_id', 'mrn']]
        merged_data = pd.merge(merged_data, mrn_details.rename(columns={'order_id': 'recipient'}), on='recipient', how='left')

        merged_data['order_id'] = merged_data['panel']
        merged_data = merged_data[['sequencer_name', 'run_number', 'barcode', 'order_id', 'tests_ordered', 'mrn', 'recipient_barcode', 'recipient_runid', 'donor1_barcode', 'donor1_runid', 'donor2_barcode', 'donor2_runid']]
        
        results.extend(merged_data.to_dict('records'))

        df = pd.DataFrame(results)
        control_identifiers = df[df['tests_ordered'] == 'Control'][['recipient_runid', 'recipient_barcode']].drop_duplicates()
        control_tuples = list(zip(control_identifiers['recipient_runid'], control_identifiers['recipient_barcode']))

        mask = (
            (df['tests_ordered'] == 'CHPE1') &
            (df[['recipient_runid', 'recipient_barcode']].apply(tuple, axis=1).isin(control_tuples))
        )

        filtered_df = df[~mask]

        return filtered_df

    def update_recipient_info(self, df):
        chpe1_mask = df['tests_ordered'] == 'CHPE1'
        chpe1_rows = df[chpe1_mask]
        for mrn in df['mrn'].unique():
                chpe1_row = chpe1_rows[chpe1_rows['mrn'] == mrn]
                if not chpe1_row.empty:
                        recipient_barcode = chpe1_row.iloc[0]['barcode']
                        recipient_runid = chpe1_row.iloc[0]['recipient_runid']
                        df.loc[df['mrn'] == mrn, 'recipient_barcode'] = recipient_barcode
                        df.loc[df['mrn'] == mrn, 'recipient_runid'] = recipient_runid

        return df


    def get_rerun_roles(self):
        rerun = self.runParameters.get("rerun", "")
        if not rerun or pd.isna(rerun):
            return []

        rerun_dict = self.parse_rerun_string(rerun)
        merged_data = self.merge_sequencer_specimen_data()
        results = self.process_recipient_donor_data(merged_data, rerun_dict)

        df = pd.DataFrame(results)
        barcode = int(self.runParameters.get("barcode", ""))
        df = df[df['barcode'] == barcode]

        if not df.empty:
            tests_ordered = df['tests_ordered'].iloc[0]
            self.delete_entries(tests_ordered)
        else:
            print("No matching row found for the given barcode.")
        
        return df


    def delete_entries(self,tests_ordered):
        tables = ["chimerism_markers", "base_counts", "informative_alleles", "chimerism_results"]
        where_clause = [
            "sequencer_name = '{}'".format(self.runParameters['sequencer_name']),
            "run_number = '{}'".format(self.runParameters['run_number']),
            "barcode = '{}'".format(self.runParameters['barcode'])
        ]
        for table in tables:
            dbs.DeleteEntry(self.runParameters, table, where_clause)
            self.runParameters['db_conn'].commit()

          
    def df_filter(self):

        df = dbs.DBs(self.runParameters, self.Panel).get_specific_table('informative_alleles')

        if len(self.donor_bam_paths) == 2:
            if not self.updated:
                self.comparison_type = 'recipient vs doubledonor'
                runid_cond = (df['recipient_runid'] == self.recip_runid) & (df['donor1_runid'] == self.donor1_runid) & (df['donor2_runid'] == self.donor2_runid)
                barcode_cond = (df['recipient_barcode'] == str(self.recip_brc)) & (df['donor1_barcode'] == str(self.donor1_brc)) & (df['donor2_barcode'] == str(self.donor2_brc))               
            else:
                self.comparison_type = 'donor1 vs recip_donor2'
                runid_cond = (df['recipient_runid'] == self.donor1_runid) & (df['donor1_runid'] == self.recip_runid) & (df['donor2_runid'] == self.donor2_runid)
                barcode_cond = (df['recipient_barcode'] == str(self.recip_brc)) & (df['donor1_barcode'] == str(self.donor1_brc)) & (df['donor2_barcode'] == str(self.donor2_brc))
        else:
            self.comparison_type = 'recipient vs donor1'
            runid_cond = (df['recipient_runid'] == self.recip_runid) & (df['donor1_runid'] == self.donor1_runid)
            barcode_cond = (df['recipient_barcode'] == str(self.recip_brc)) & (df['donor1_barcode'] == str(self.donor1_brc))
        
        filtered_df = df[runid_cond & barcode_cond]
        return filtered_df

    def get_base_counts(self, filtered_bam, chrom, pos):
        counts = {"A": 0, "C": 0, "G": 0, "T": 0, "N": 0}
        for read in filtered_bam.fetch(chrom, pos, pos + 1):
            for qpos, refpos in read.get_aligned_pairs(matches_only=True):
                if pos <= refpos < pos + 1:
                    if 0 <= qpos < len(read.query_sequence):
                        base = read.query_sequence[qpos]
                        counts[base] += 1
        return counts

    def is_homozygous(self, genotype, base_counts=None):
        
        row = self.params[self.params['key'] == 'homozygous']
        thresholds_str = row.iloc[0]['value']
        thresholds_dict = ast.literal_eval(thresholds_str)
        lower_threshold = min(thresholds_dict['min'])
        upper_threshold = max(thresholds_dict['max'])
        
        if base_counts:
            total_count = sum(base_counts.values())
            if total_count == 0:
                return False
            most_common_allele_count = base_counts[genotype[0]]
            frequency = most_common_allele_count / total_count
            return lower_threshold <= frequency <= upper_threshold
        else:
            return genotype[0] == genotype[1]

    
    def is_heterozygous(self, genotype, base_counts=None):
        
        row = self.params[self.params['key'] == 'heterozygous']
        thresholds_str = row.iloc[0]['value']
        thresholds_dict = ast.literal_eval(thresholds_str)
        lower_threshold = min(thresholds_dict['min'])
        upper_threshold = max(thresholds_dict['max'])

        if base_counts:
            total_count = sum(base_counts.values())
            if total_count == 0:
                return False
            allele1_count = base_counts[genotype[0]]
            allele2_count = base_counts[genotype[1]]
            frequency1 = allele1_count / total_count
            frequency2 = allele2_count / total_count
            return lower_threshold <= frequency1 <= upper_threshold and lower_threshold <= frequency2 <= upper_threshold
        else:
            return genotype[0] != genotype[1]

    def get_genotype(self, base_counts):
        sorted_counts = sorted(base_counts.items(), key=lambda item: item[1], reverse=True)
        if sorted_counts[0][1] > 0:
            most_common_allele = sorted_counts[0][0]
            second_common_allele = sorted_counts[1][0] if sorted_counts[1][1] > 0 else most_common_allele
            if self.is_homozygous((most_common_allele, second_common_allele), base_counts=base_counts):
                return most_common_allele, most_common_allele
            elif self.is_heterozygous((most_common_allele, second_common_allele), base_counts=base_counts):
                return most_common_allele, second_common_allele
            else:
                return None, None
        else:
            return None, None

    def select_informative_alleles(self):
        informative_allele_dict = {}
        if len(self.donor_bam_paths) == 2:
            if not self.updated:
                self.comparison_type = 'recipient vs doubledonor'
            else:
                self.comparison_type = 'donor1 vs recip_donor2'
        else:
            self.comparison_type = 'recipient vs donor1'

        hotspots = self.hotspots

        informative_allele_entries = []

        for i in range(0, len(hotspots) - 1, 2):
            row1 = hotspots.iloc[i]
            row2 = hotspots.iloc[i + 1]

            chrom1, start1 = row1.chromosome, row1.start_position
            chrom2, start2 = row2.chromosome, row2.start_position

            if chrom1 != chrom2:
                continue  # Skip if chromosomes are not the same

            donor_base_counts_list1 = [self.get_base_counts(bamsmodule.Bamsmodule([donor_bam]).alignmentfile(), chrom1, start1) for donor_bam in self.donor_bam_paths]
            donor_base_counts_list2 = [self.get_base_counts(bamsmodule.Bamsmodule([donor_bam]).alignmentfile(), chrom2, start2) for donor_bam in self.donor_bam_paths]

            donor_genotypes1 = [self.get_genotype(base_counts) for base_counts in donor_base_counts_list1]
            donor_genotypes2 = [self.get_genotype(base_counts) for base_counts in donor_base_counts_list2]

            if not all(allele in ('A', 'C', 'G', 'T') for gt in donor_genotypes1 + donor_genotypes2 for allele in gt):
                continue

            rec_base_counts1 = self.get_base_counts(bamsmodule.Bamsmodule([self.recip_bam_path]).alignmentfile(), chrom1, start1)
            rec_base_counts2 = self.get_base_counts(bamsmodule.Bamsmodule([self.recip_bam_path]).alignmentfile(), chrom2, start2)

            rec_gt1 = self.get_genotype(rec_base_counts1)
            rec_gt2 = self.get_genotype(rec_base_counts2)

            if not all(allele in ('A', 'C', 'G', 'T') for allele in rec_gt1 + rec_gt2):
                continue

            if not all(self.is_homozygous(gt, base_counts=base_counts) for gt, base_counts in zip(donor_genotypes1 + donor_genotypes2, donor_base_counts_list1 + donor_base_counts_list2)):
                continue  # Skip if donors are not homozygous

            donor_alleles1 = [tuple(gt) for gt in donor_genotypes1]
            donor_alleles2 = [tuple(gt) for gt in donor_genotypes2]

            if len(donor_alleles1) == 2 and donor_alleles1[0] != donor_alleles1[1]:
                continue  # Skip if double donors don't have the same allele
            if len(donor_alleles2) == 2 and donor_alleles2[0] != donor_alleles2[1]:
                continue  # Skip if double donors don't have the same allele

            donor1_runid = str(self.donor1_runid)
            donor1_barcode = str(self.donor1_brc)

            donor2_runid = ''
            donor2_barcode = ''
            
            if len(self.donor_bam_paths) > 1:
                donor2_runid = str(self.donor2_runid)
                donor2_barcode = str(self.donor2_brc)

            if all(allele in ('A', 'C', 'G', 'T') for allele in rec_gt1 + rec_gt2):
                recipient_allele1 = tuple(rec_gt1)
                recipient_allele2 = tuple(rec_gt2)
                
                if donor_alleles1[0][0] != recipient_allele1[0] and donor_alleles2[0][0] != recipient_allele2[0]:
                    informative_allele_dict[(chrom1, start1)] = {
                        'donor_allele': ''.join(donor_alleles1[0][0]),
                        'recip_allele': ''.join(recipient_allele1[0]),
                        'zygosity': 'homozygous' if self.is_homozygous(rec_gt1, base_counts=rec_base_counts1) else 'heterozygous' if self.is_heterozygous(rec_gt1, base_counts=rec_base_counts1) else 'unknown',
                        'donor_base_counts': donor_base_counts_list1,
                        'recip_base_counts': rec_base_counts1
                    }
                    informative_allele_dict[(chrom2, start2)] = {
                        'donor_allele': ''.join(donor_alleles2[0][0]),
                        'recip_allele': ''.join(recipient_allele2[0]),
                        'zygosity': 'homozygous' if self.is_homozygous(rec_gt2, base_counts=rec_base_counts2) else 'heterozygous' if self.is_heterozygous(rec_gt2, base_counts=rec_base_counts2) else 'unknown',
                        'donor_base_counts': donor_base_counts_list2,
                        'recip_base_counts': rec_base_counts2
                    }
                    informative_allele_entry1 = {
                        'sequencer_name': self.runid.split('-')[0] + '-' + self.runid.split('-')[1],
                        'run_number': int(self.runid.split('-')[2]),
                        'barcode': int(self.post_brc),
                        'recipient_runid': self.recip_runid,
                        'recipient_barcode': self.recip_brc,
                        'donor1_runid': donor1_runid,
                        'donor1_barcode': donor1_barcode,
                        'donor2_runid': donor2_runid,
                        'donor2_barcode': donor2_barcode,
                        'chromosome': chrom1,
                        'position': start1,
                        'donor_allele': ''.join(donor_alleles1[0]),
                        'recip_allele': ''.join(recipient_allele1),
                        'zygosity': 'homozygous' if self.is_homozygous(rec_gt1, base_counts=rec_base_counts1) else 'heterozygous' if self.is_heterozygous(rec_gt1, base_counts=rec_base_counts1) else 'unknown',
                        'comparison_type': self.comparison_type
                    }
                    informative_allele_entry2 = {
                        'sequencer_name': self.runid.split('-')[0] + '-' + self.runid.split('-')[1],
                        'run_number': int(self.runid.split('-')[2]),
                        'barcode': int(self.post_brc),
                        'recipient_runid': self.recip_runid,
                        'recipient_barcode': self.recip_brc,
                        'donor1_runid': donor1_runid,
                        'donor1_barcode': donor1_barcode,
                        'donor2_runid': donor2_runid,
                        'donor2_barcode': donor2_barcode,
                        'chromosome': chrom2,
                        'position': start2,
                        'donor_allele': ''.join(donor_alleles2[0]),
                        'recip_allele': ''.join(recipient_allele2),
                        'zygosity': 'homozygous' if self.is_homozygous(rec_gt2, base_counts=rec_base_counts2) else 'heterozygous' if self.is_heterozygous(rec_gt2, base_counts=rec_base_counts2) else 'unknown',
                        'comparison_type': self.comparison_type
                    }
                    informative_allele_entries.append(informative_allele_entry1)
                    informative_allele_entries.append(informative_allele_entry2)
            else:
                continue  # Skip if recipient genotype is not valid

        if len(informative_allele_dict) < 3:
            logging.error("Insufficient informative alleles: %s" % (len(informative_allele_dict)))
            print("Insufficient informative alleles: %s" % (len(informative_allele_dict)))
            return informative_allele_dict
        
        df = pd.DataFrame(informative_allele_entries)
        self.runParameters = utils.resetPanelParameters(self.runParameters, self.Panel)
        self.runParameters[self.Panel]['informative_alleles'] = df

        Dic = {'sequencer_name': self.runid.split('-')[0] + '-' + self.runid.split('-')[1],
                'run_number': int(self.runid.split('-')[2])}
        Dic['tests_ordered'] = self.Panel
        Dic['barcode'] = self.post_brc
        table = 'informative_alleles'
        dbs.InsertEntry(self.runParameters,table, self.Panel, Dic)
        self.runParameters['db_conn'].commit()
        return informative_allele_dict


    def count_bases_informative_alleles(self):
        """
        Count bases on informative alleles in the chimera sample.
        """
        def sort_key(item):
            chrom, pos = item[0]
            return (chrom, pos)

        informative_alleles_dict = self.select_informative_alleles()

        samples = OrderedDict()
        post_bam_module = self.chimera_bam_path
        samples['post'] = post_bam_module

        base_counts = OrderedDict()
        base_counts_entries = []
        for role, bam_module in samples.items():

            filtered_bam = bamsmodule.Bamsmodule([bam_module]).alignmentfile()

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
                base_count_entry = {
                    'sequencer_name': self.runid.split('-')[0] + '-' + self.runid.split('-')[1],
                    'run_number': int(self.runid.split('-')[2]),
                    'recipient_barcode': self.recip_brc,
                    'donor1_barcode': self.donor1_brc,
                    'donor2_barcode': self.donor2_brc,
                    'chromosome': chrom,
                    'position': pos,
                    'role': role,
                    'a_count': counts['A'],
                    'c_count': counts['C'],
                    'g_count': counts['G'],
                    't_count': counts['T'],
                    'n_count': counts['N']
                }
                base_counts_entries.append(base_count_entry)

            # Add donor and recipient base counts to the base_counts_entries
            for (chrom, pos), allele_info in informative_alleles_dict.items():
                for donor_idx, donor_base_counts in enumerate(allele_info['donor_base_counts']):
                    base_count_entry = {
                        'sequencer_name': self.runid.split('-')[0] + '-' + self.runid.split('-')[1],
                        'run_number': int(self.runid.split('-')[2]),
                        'recipient_barcode': self.recip_brc,
                        'donor1_barcode': self.donor1_brc,
                        'donor2_barcode': self.donor2_brc,
                        'chromosome': chrom,
                        'position': pos,
                        'role': 'donor_{}'.format(donor_idx + 1),
                        'a_count': donor_base_counts['A'],
                        'c_count': donor_base_counts['C'],
                        'g_count': donor_base_counts['G'],
                        't_count': donor_base_counts['T'],
                        'n_count': donor_base_counts['N']
                    }
                    base_counts_entries.append(base_count_entry)
                base_count_entry = {
                    'sequencer_name': self.runid.split('-')[0] + '-' + self.runid.split('-')[1],
                    'run_number': int(self.runid.split('-')[2]),
                    'recipient_barcode': self.recip_brc,
                    'donor1_barcode': self.donor1_brc,
                    'donor2_barcode': self.donor2_brc,
                    'chromosome': chrom,
                    'position': pos,
                    'role': 'recipient',
                    'a_count': allele_info['recip_base_counts']['A'],
                    'c_count': allele_info['recip_base_counts']['C'],
                    'g_count': allele_info['recip_base_counts']['G'],
                    't_count': allele_info['recip_base_counts']['T'],
                    'n_count': allele_info['recip_base_counts']['N']
                }
                base_counts_entries.append(base_count_entry)
            
        df = pd.DataFrame(base_counts_entries)
        self.runParameters[self.Panel]['base_counts'] = df

        Dic = {'sequencer_name': self.runid.split('-')[0] + '-' + self.runid.split('-')[1],
                'run_number': int(self.runid.split('-')[2])}
        Dic['tests_ordered'] = self.Panel
        Dic['barcode'] = self.post_brc
        table = 'base_counts'
        dbs.InsertEntry(self.runParameters,table, self.Panel, Dic)
        self.runParameters['db_conn'].commit()

        return base_counts, informative_alleles_dict

    def calculate_chimerism(self):
        """
        Calculate chimerism based on informative alleles and their respective base counts in the chimera.
        This function computes the chimerism for each allele, applies baseline corrections, calculates
        various statistics on the resulting chimerism values, and returns both recipient and donor
        chimerism statistics.
        """
        chimerism_values = []
        chimerism_markers_entries = []
        base_counts, informative_alleles_dict = self.count_bases_informative_alleles()

        print('\n')
        print('\n')

        print(base_counts)
        print(informative_alleles_dict)

        for position, alleles in informative_alleles_dict.items():
            donor_allele, recipient_allele = alleles['donor_allele'], alleles['recip_allele']
            zygosity = alleles['zygosity']
            counts = base_counts.get('post', {}).get(position, {})
            A, B = counts.get(recipient_allele, 0), counts.get(donor_allele, 0)
            Total = A + B 
            
            # Calculate chimerism, adjust for zygosity, and convert to percentage
            if zygosity == 'heterozygous' and A > B:
                chimerism = (2 * ((Total - A) / (Total))) * 100
            elif zygosity == 'heterozygous' and A <= B:
                chimerism = (2 * ((A) / (Total))) * 100
            else:
                chimerism = (A / (Total)) * 100

            chimerism_values.append(float(round(chimerism, 2)))

            chimerism_markers_entry = {
                'sequencer_name': self.runid.split('-')[0] + '-' + self.runid.split('-')[1],
                'run_number': int(self.runid.split('-')[2]),
                'barcode': self.post_brc,
                'tests_ordered': self.Panel,
                'chromosome': position[0],
                'position': position[1],
                'comparison_type':self.comparison_type,
                'chimerism_value': float(round(chimerism, 2))
                }
            chimerism_markers_entries.append(chimerism_markers_entry)

        df = pd.DataFrame(chimerism_markers_entries)

        # Outlier detection
        outliers = outlier_detector.run(df['chimerism_value'])
        
        df['outlier'] = df['chimerism_value'].apply(lambda x: 'yes' if x in outliers else 'no')

        df['marker'] = None
        
        for index, row in df.iterrows():
            df.at[index,'marker'] = self.get_marker(row, self.hotspots)

        # Count of non-outlier informative markers
        non_outlier_df = df[df['outlier'] == 'no']
        non_outlier_count = len(set(non_outlier_df['marker'].tolist()))

        self.runParameters[self.Panel]['chimerism_markers'] = df
            
        Dic = {'sequencer_name': self.runid.split('-')[0] + '-' + self.runid.split('-')[1],
                'run_number': int(self.runid.split('-')[2])}
        Dic['tests_ordered'] = self.Panel
        Dic['barcode'] = self.post_brc
        table = 'chimerism_markers'
        dbs.InsertEntry(self.runParameters,table, self.Panel, Dic)
        self.runParameters['db_conn'].commit()
        
        print('\n')
        print("Chimerism Values: ", chimerism_values)
        # Calculate statistics on chimerism values
        # Filter non-outlier chimerism values
        non_outlier_chimerism_values = df[df['outlier'] == 'no']['chimerism_value'].tolist()
        stats = self.calculate_statistics(non_outlier_chimerism_values)

        # Output the calculated statistics
        print("\nMean Chimerism: {}%".format(stats['mean_chimerism']))
        print("Standard Deviation: {}".format(stats['std_dev_chimerism']))
        print("Median Chimerism: {}%".format(stats['median_chimerism']))
        print("IQR Chimerism: {}".format(stats['iqr_chimerism']))
        print("Coefficient of Variation: {}%".format(stats['cv_chimerism']))
        print("95% Confidence Interval for Mean Chimerism: {}".format(stats['confidence_interval']))

        # Calculate and return recipient and donor chimerism based on the median
        donor_mean_chimerism = 100 - stats['mean_chimerism']
        donor_median_chimerism = 100 - stats['median_chimerism']
        return stats['mean_chimerism'], donor_median_chimerism, stats['std_dev_chimerism'], non_outlier_count


    def calculate_statistics(self, chimerism_values):
        """
        Calculate and return statistical measures for chimerism values.

        :param chimerism_values: List of chimerism percentages.
        :return: Dictionary with statistical measures including mean, standard deviation, median, IQR, coefficient of variation, and confidence interval.
        """
        statistics = {}
        if chimerism_values:
            chimerism_values = np.array(chimerism_values)
            mean_chimerism = np.mean(chimerism_values)
            std_dev_chimerism = np.std(chimerism_values)
            median_chimerism = np.median(chimerism_values)
            iqr_chimerism = np.percentile(chimerism_values, 75) - np.percentile(chimerism_values, 25)

            # Coefficient of Variation
            cv_chimerism = (std_dev_chimerism / mean_chimerism) * 100 if mean_chimerism != 0 else np.nan

            # Confidence Interval (for mean, 95%)
            confidence_level = 0.95
            degrees_freedom = len(chimerism_values) - 1
            confidence_interval = stats.t.interval(confidence_level, degrees_freedom, mean_chimerism, stats.sem(chimerism_values))

            statistics['mean_chimerism'] = mean_chimerism
            statistics['std_dev_chimerism'] = std_dev_chimerism
            statistics['median_chimerism'] = median_chimerism
            statistics['iqr_chimerism'] = iqr_chimerism
            statistics['cv_chimerism'] = cv_chimerism
            statistics['confidence_interval'] = confidence_interval
        else:
            statistics = {key: None for key in ['mean_chimerism', 'std_dev_chimerism', 'median_chimerism', 'iqr_chimerism', 'cv_chimerism', 'confidence_interval']}

        return statistics

    def calculate_double_donor_chimerism(self):
        """
        Calculate chimerism for double donor scenarios.
        """
        # Step 1: Calculate initial chimerism
        recipient_contribution, donors_contribution, initial_sd, informative1 = self.calculate_chimerism()

        # Step 2: Update roles for double donor scenario
        self.update_double_donor()

        # Step 3: Calculate chimerism again with updated roles
        recalculated_chimerism, recip_donor_contribution, second_sd, informative2 = self.calculate_chimerism()

        # Combine informative markers from both calculations
        combined_informative = informative1 + informative2

        # Step 4: Calculate the proportionate contributions of each donor
        donor1_contribution = recalculated_chimerism
        donor2_contribution = 100 - recipient_contribution - recalculated_chimerism

        return recipient_contribution, donor1_contribution, donor2_contribution, combined_informative, initial_sd

    def update_double_donor(self):
        """
        Update the roles in double donor cases for recalculation.
        Swapping recipient with donor1 and clearing donor2 data.
        """
        self.updated = True
        self.recip_runid, self.recip_brc, self.donor1_runid, self.donor1_brc, self.donor2_runid, self.donor2_brc = \
        self.donor1_runid, self.donor1_brc, self.recip_runid, self.recip_brc, self.donor2_runid, self.donor2_brc
        self.get_paths()

    def get_paths(self):
        folder = '/media/data/Output'
        self.recip_bam_path = os.path.join(folder, str(self.recip_runid), 'bam', str(self.recip_brc), 'IonXpress_' + str(self.recip_brc).zfill(3) + '_rawlib.realigned_CASAL.bam')
        self.donor_bam_paths = [
            os.path.join(folder, str(self.donor1_runid), 'bam', str(self.donor1_brc), 'IonXpress_' + str(self.donor1_brc).zfill(3) + '_rawlib.realigned_CASAL.bam')
        ] 
        if self.donor2_runid and self.donor2_brc:
            self.donor_bam_paths += [
                os.path.join(folder, str(self.donor2_runid), 'bam', str(self.donor2_brc), 'IonXpress_' + str(self.donor2_brc).zfill(3) + '_rawlib.realigned_CASAL.bam')
            ] 
        self.chimera_bam_path = os.path.join(folder, str(self.runid), 'bam', str(self.post_brc), 'IonXpress_' + str(self.post_brc).zfill(3) + '_rawlib.realigned_CASAL.bam')
        

    def store_original_roles(self):
        """ Store the original roles of donors and recipients """
        self.original_recip_runid = self.recip_runid
        self.original_recip_brc = self.recip_brc
        self.original_donor1_runid = self.donor1_runid
        self.original_donor1_brc = self.donor1_brc
        self.original_donor2_runid = self.donor2_runid
        self.original_donor2_brc = self.donor2_brc

    def reset_roles(self):
        """ Reset the roles to the original configuration """
        self.recip_brc = self.original_recip_brc
        self.recip_runid = self.original_recip_runid
        self.donor1_runid = self.original_donor1_runid
        self.donor1_brc = self.original_donor1_brc
        self.donor2_runid = self.original_donor2_runid
        self.donor2_brc = self.original_donor2_brc
        
    def process_single_donor(self,results):
        for test_type in self.runParameters['run_barcodes'].values():
            if int(self.post_brc) in test_type.get('dna', {}):
                test_ordered = test_type['dna'][int(self.post_brc)]['tests_ordered']
        try:
            self.Panel = test_ordered
        except:
            self.Panel = 'CHPE1'
        self.runParameters['db_flag'] = True
        self.store_original_roles()
        if self.pre == True:
            print('Running Pre Analysis for Barcode', int(self.post_brc))
            self.select_informative_alleles()
        else:
            print('Running Post Analysis for Barcode', int(self.post_brc))
            recipient_contribution, donor_contribution, sd, informative = self.calculate_chimerism()
            print("\nDonor Contribution: {:.2f}%".format(donor_contribution))
            print("Recipient Contribution: {:.2f}%".format(recipient_contribution))
            chimerism_result_entry = {
                'sequencer_name': [self.runid.split('-')[0] + '-' + self.runid.split('-')[1]],
                'run_number': [int(self.runid.split('-')[2])],
                'barcode': [self.post_brc],
                'tests_ordered': [test_ordered],
                'donor1_contribution': [round(donor_contribution, 2)],
                'donor2_contribution': [np.nan],
                'recipient_contribution': [round(recipient_contribution, 2)],
                'sd':round(sd,2),
                'informative':informative
            }

            df = pd.DataFrame(chimerism_result_entry)
            self.runParameters[self.Panel]['chimerism_results'] = df
            
            Dic = {'sequencer_name': self.runid.split('-')[0] + '-' + self.runid.split('-')[1],
                    'run_number': int(self.runid.split('-')[2])}
            Dic['tests_ordered'] = self.Panel
            Dic['barcode'] = self.post_brc
            table = 'chimerism_results'
            dbs.InsertEntry(self.runParameters,table, self.Panel, Dic)
            self.runParameters['db_conn'].commit()

    def process_double_donor(self,results):
        for test_type in self.runParameters['run_barcodes'].values():
            if int(self.post_brc) in test_type.get('dna', {}):
                test_ordered = test_type['dna'][int(self.post_brc)]['tests_ordered']
        try:
            self.Panel = test_ordered
        except:
            self.Panel = 'CHPE1'
        self.runParameters['db_flag'] = True
        self.store_original_roles()
        if self.pre == True:
            print('Running Pre Analysis for Barcode', int(self.post_brc))
            self.select_informative_alleles()
            self.update_double_donor()
            self.select_informative_alleles()
        else:
            print('Running Post Analysis for Barcode', int(self.post_brc))
            recipient_contribution, donor1_contribution, donor2_contribution, sd, informative = self.calculate_double_donor_chimerism()
            print("\nDonor 1 Contribution: {:.2f}%".format(donor1_contribution))
            print("Donor 2 Contribution: {:.2f}%".format(donor2_contribution))
            print("Recipient Contribution: {:.2f}%".format(recipient_contribution))
            for test_type in self.runParameters['run_barcodes'].values():
                if int(self.post_brc) in test_type.get('dna', {}):
                    test_ordered = test_type['dna'][int(self.post_brc)]['tests_ordered']
            chimerism_result_entry = {
                'sequencer_name': [self.runid.split('-')[0] + '-' + self.runid.split('-')[1]],
                'run_number': [int(self.runid.split('-')[2])],
                'barcode': [self.post_brc],
                'tests_ordered': [test_ordered],
                'donor1_contribution': [round(donor1_contribution, 2)],
                'donor2_contribution': [round(donor2_contribution, 2)],
                'recipient_contribution': [round(recipient_contribution, 2)],
                'sd':round(sd,2),
                'informative':informative
            }

            df = pd.DataFrame(chimerism_result_entry)
            self.runParameters[self.Panel]['chimerism_results'] = df      

            Dic = {'sequencer_name': self.runid.split('-')[0] + '-' + self.runid.split('-')[1],
                    'run_number': int(self.runid.split('-')[2])}
            Dic['tests_ordered'] = self.Panel
            Dic['barcode'] = self.post_brc
            table = 'chimerism_results'
            dbs.InsertEntry(self.runParameters,table, self.Panel, Dic)
            self.runParameters['db_conn'].commit()
        self.reset_roles()
        #exit()
            
    def run(self):
        print("\n============ Starting Chimerism Calculations ============")

        rerun = self.runParameters.get("rerun", "")

        if rerun and not pd.isna(rerun) and rerun != "":
            roles = self.get_rerun_roles()
        else:
            roles= self.get_roles()

        self.roles = self.update_recipient_info(roles)
        print(self.roles)

        results = {}
        folder = self.runParameters['folder']['output']

        priority_order = {'CHPE1': 1, 'Control': 2, 'PREMIX': 3}
        self.roles['sort_priority'] = self.roles['tests_ordered'].map(priority_order)
        self.roles['sort_priority'].fillna(999, inplace=True)
        self.roles.sort_values('sort_priority', ascending=True, inplace=True)
        self.roles.drop('sort_priority', axis=1, inplace=True)

        self.roles = self.roles.fillna('')

        for index, row in self.roles.iterrows():
            test_code = row['tests_ordered']
            brc = row['barcode']
            recip_runid = row['recipient_runid']
            recip_brc = row['recipient_barcode']
            donor1_runid = row['donor1_runid']
            donor1_barcode = row['donor1_barcode']
            donor2_runid = row.get('donor2_runid', None)  
            donor2_barcode = row.get('donor2_barcode', None) 

            if not recip_runid or not recip_brc or not donor1_runid or not donor1_barcode:
                print("Missing recipient or donor1 information for barcode: {}".format(brc))
                continue
            
            if any(x in [-1, ''] for x in [recip_runid, recip_brc, donor1_runid, donor1_barcode, brc]):
                continue

            self.recip_runid = recip_runid
            self.recip_brc = int(recip_brc)
            self.donor1_runid = donor1_runid
            self.donor1_brc = int(donor1_barcode)
            self.post_brc = brc
            self.updated = None

            if rerun and not pd.isna(rerun) and rerun != "":
                self.pre = True
                self.control = False
                print("Pre-Transplant Analysis:")
                print('Donor 1:', self.donor1_runid, self.donor1_brc)
                if donor2_runid and donor2_barcode:
                    self.donor2_runid = donor2_runid
                    self.donor2_brc = int(donor2_barcode)
                    print('Donor 2:', self.donor2_runid, self.donor2_brc)
                    self.get_paths()
                    self.process_double_donor(results)
                self.donor2_runid = None
                self.donor2_brc = None
                self.get_paths()
                self.process_single_donor(results)

            if test_code == 'CHPE1':
                self.pre = True
                self.control = False
                print("Pre-Transplant Analysis:")
                print('Donor 1:', self.donor1_runid, self.donor1_brc)
                if donor2_runid and donor2_barcode:
                    self.donor2_runid = donor2_runid
                    self.donor2_brc = int(donor2_barcode)
                    print('Donor 2:', self.donor2_runid, self.donor2_brc)
                    self.get_paths()
                    self.process_double_donor(results)
                self.donor2_runid = None
                self.donor2_brc = None
                self.get_paths()
                self.process_single_donor(results)

            elif test_code == 'Control' and donor2_runid and donor2_barcode:
                self.pre = False
                self.control = True
                print("Running QC:")
                self.donor2_runid = donor2_runid
                self.donor2_brc = int(donor2_barcode)
                print("Double Donor Analysis:")
                print('Donor 1:', self.donor1_runid, self.donor1_brc)
                print('Donor 2:', self.donor2_runid, self.donor2_brc)
                self.get_paths()
                self.process_double_donor(results)

            elif test_code == 'Control' and not (donor2_runid and donor2_barcode):
                self.pre = False
                self.control = True
                print("Running QC:")
                self.donor2_runid = None
                self.donor2_brc = None
                print("Single Donor Analysis:")
                print('Donor:', self.donor1_runid, self.donor1_brc)
                self.get_paths()
                self.process_single_donor(results)
                
            elif donor2_runid and donor2_barcode:
                self.pre = False
                self.control = False
                self.donor2_runid = donor2_runid
                self.donor2_brc = int(donor2_barcode)
                print("Double Donor Analysis:")
                print('Donor 1:', self.donor1_runid, self.donor1_brc)
                print('Donor 2:', self.donor2_runid, self.donor2_brc)
                self.get_paths()
                self.process_double_donor(results)

            else:
                self.control = False
                self.pre = False
                self.donor2_runid = None
                self.donor2_brc = None
                print("Single Donor Analysis:")
                print('Donor:', self.donor1_runid, self.donor1_brc)
                self.get_paths()
                self.process_single_donor(results)

        if not recip_brc:
            print("No Pre-Transplant Information is Available for this patient")

        self.runParameters['db_conn'].close()
        print("\n================ Chimerism Run Completed ================")
        YELLOW = '\033[93m'
        RESET_COLOR = '\033[0m'
        print(YELLOW + "Note: Open 'chimerism.log' to see detailed logging." + RESET_COLOR)


