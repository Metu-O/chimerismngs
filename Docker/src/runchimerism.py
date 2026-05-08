from __future__ import division

__author__ = "Metu Osele, metuosele97@gmail.com"
__date__ = "November 17, 2023"

from collections import OrderedDict
import configuration
import dbs
import numpy as np
import outlier_detector
import scipy.stats as stats
import os
import re
import pandas as pd
import utils
import ast

class Runchimerism(object):

    def __init__(self, runParameters):
        
        self.runParameters = runParameters
        self.runid = runParameters['runid']
        config = configuration.Configuration(runParameters)
        config.localdb()
        self.mstl_sequencer =  self.runParameters['local_db']['mstl_sequencer']
        self.mstl_control_sequencer =  self.runParameters['local_db']['mstl_control_sequencer']
        self.mstl_control_metrics =  self.runParameters['local_db']['mstl_control_metrics']
        self.mstl_rnd =  self.runParameters['local_db']['mstl_rnd']
        self.mstl_specimen =  self.runParameters['local_db']['mstl_specimen']
        self.pre_transplant =  self.runParameters['local_db']['pre_transplant']
        self.params = self.runParameters['local_db']['params_parameters']
        self.hotspots = self.runParameters['local_db']['hotspots'][['chromosome', 'start_position', 'end_position', 'ref_allele','marker']].sort_values(by='marker')
        self.base_counts = self.runParameters['local_db']['base_counts']
        self.full_markers = self.runParameters['local_db']['full_markers']
        self.informative_alleles = self.runParameters['local_db']['informative_alleles']

    def get_marker(self, row, hotspots):
        chromosome = row['chromosome']
        position = row['position']
        marker = hotspots[(hotspots["chromosome"] == chromosome)
                        & (hotspots["start_position"] == position)]
        return marker.iloc[0]['marker']

    def merge_with_specimen(self, df):
        def ensure_numeric(df, columns):
            """Ensure specified columns are numeric, handling errors gracefully."""
            for col in columns:
                df[col] = pd.to_numeric(df[col], errors='coerce').fillna(0).astype(int)
            return df
        
        # Merge with mstl_specimen to get mrn using common order_id for sequencer/rnd data
        merged_data = pd.merge(df, self.mstl_specimen, on='order_id', how='left')
        merged_data['tests_ordered'] = merged_data['tests_ordered_x']
        if 'mrn_x' in merged_data.columns:
            merged_data['mrn'] = merged_data['mrn_x']
        merged_data = merged_data[['sequencer_name', 'run_number', 'barcode', 'order_id', 'tests_ordered', 'mrn']]
        merged_data = merged_data.drop_duplicates()

        # Ensure run_number and barcode are integers
        merged_data = ensure_numeric(merged_data, ['run_number', 'barcode'])

        # Find additional rows that share the same mrn but may not have sequencer_name and run_number
        additional_data = pd.merge(self.mstl_sequencer, self.mstl_specimen, on='order_id', how='right')
        additional_data = additional_data[additional_data['mrn'].isin(merged_data['mrn'])]
        additional_data['tests_ordered'] = additional_data['tests_ordered_x']
        # Filter additional data to include only rows with 'CHPE1' or 'CHDON' in tests_ordered (Pre-Transplant)
        additional_data = additional_data[additional_data['tests_ordered'].str.contains('CHPE1|CHDON', na=False)]
        # Ensure run_number and barcode are integers in additional_data
        additional_data = ensure_numeric(additional_data, ['run_number', 'barcode'])

        # Combine the original merged data with the filtered additional data
        combined_data = pd.concat([merged_data, additional_data], ignore_index=True,  sort=False)
        combined_data = combined_data.drop_duplicates(subset=['sequencer_name', 'run_number', 'barcode', 'order_id', 'tests_ordered', 'mrn'])

        # Find donor rows from pre_transplant table
        pre_transplant_data = self.pre_transplant[self.pre_transplant['recip_mrn'].isin(combined_data['mrn'])]
        donor_order_ids = pre_transplant_data['donor_order_id']
        # Get donor rows using donor_order_id to order_id in mstl_specimen
        donor_specimen_data = self.mstl_specimen[self.mstl_specimen['order_id'].isin(donor_order_ids)]
        donor_data = pd.merge(self.mstl_sequencer, donor_specimen_data, on='order_id', how='inner')
        donor_data['tests_ordered'] = donor_data['tests_ordered_x']

        donor_data = ensure_numeric(donor_data, ['run_number', 'barcode'])

        # Combine donor data with combined_data
        combined_data = pd.concat([combined_data, donor_data], ignore_index=True, sort=False)
        return combined_data.drop_duplicates(subset=['sequencer_name', 'run_number', 'barcode', 'order_id', 'tests_ordered', 'mrn'])



    def merge_sequencer_specimen_data(self):
        sequencer_name = self.runParameters['sequencer_name']
        run_number = int(self.runParameters['run_number'])
        barcodes = [int(x) for x in self.runParameters['bam_files'].keys()]


        combined_data = pd.DataFrame()

        # Filter data based on sequencer name and run number from mstl_sequencer
        sequencer_data = self.mstl_sequencer[
            (self.mstl_sequencer['sequencer_name'] == sequencer_name) & 
            (self.mstl_sequencer['run_number'] == run_number) &
            (self.mstl_sequencer['barcode'].isin(barcodes))
        ]
        if not sequencer_data.empty:
            combined_data = self.merge_with_specimen(sequencer_data)

        mstl_rnd_data = self.mstl_rnd[
            (self.mstl_rnd['sequencer_name'] == sequencer_name) & 
            (self.mstl_rnd['run_number'] == run_number) &
            (self.mstl_rnd['barcode'].isin(barcodes))
        ]

        # Separate rows that do not contain 'QC_' in the order_id column
        mstl_rnd_no_qc = mstl_rnd_data[~mstl_rnd_data['order_id'].str.contains('QC_', na=False)]

        if not mstl_rnd_no_qc.empty:
            # Merge mstl_rnd_no_qc with mstl_specimen on 'order_id' to get 'mrn'
            mstl_rnd_no_qc = self.merge_with_specimen(mstl_rnd_no_qc)
            combined_data = pd.concat([combined_data, mstl_rnd_no_qc], ignore_index=True, sort=False)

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
        barcodes = [int(x) for x in self.runParameters['bam_files'].keys()]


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
            (self.mstl_control_sequencer['run_number'] == int(self.runParameters['run_number'])) &
            (self.mstl_control_sequencer['barcode'].isin(barcodes))
        ]

        merged_data = pd.merge(control_metrics, control_sequencer_data, on='panel', how='inner')
        merged_data = merged_data[['sequencer_name', 'run_number', 'barcode', 'recipient', 'donor1', 'donor2', 'panel']]
        merged_data['tests_ordered'] = 'Control'

        # Handling control data in research data
        # Filter mstl_rnd rows where 'QC_' is not in order_id
        control_metrics = self.mstl_control_metrics[self.mstl_control_metrics['panel'].isin(self.mstl_control_sequencer['panel'])]

        # Filter mstl_rnd rows where 'QC_' is in order_id
        rnd_control_sequencer_data = self.mstl_rnd[
            (self.mstl_rnd['sequencer_name'] == self.runParameters['sequencer_name']) & 
            (self.mstl_rnd['run_number'] == int(self.runParameters['run_number'])) & 
            (self.mstl_rnd['barcode'].isin(barcodes)) &
            (self.mstl_rnd['order_id'].str.contains('QC_', na=False))
        ]

        # Merge rnd_control_sequencer_data with control_metrics where order_id matches panel
        rnd_merged_data = pd.merge(
            control_metrics, 
            rnd_control_sequencer_data, 
            left_on='panel', 
            right_on='order_id', 
            how='inner'
        )

        rnd_merged_data = rnd_merged_data[['sequencer_name', 'run_number', 'barcode', 'recipient', 'donor1', 'donor2', 'panel', 'tests_ordered']]

        sequencer_details = self.mstl_sequencer[['order_id', 'sequencer_name', 'run_number', 'barcode']]
        sequencer_details['runid'] = sequencer_details['sequencer_name'] + '-' + sequencer_details['run_number'].astype(str)
        sequencer_details = sequencer_details[['order_id', 'runid', 'barcode']]
        
        # Filter mstl_rnd rows where 'QC_' is not in order_id
        mstl_rnd_details = self.mstl_rnd[['order_id', 'sequencer_name', 'run_number', 'barcode']]
        mstl_rnd_details = mstl_rnd_details[~mstl_rnd_details['order_id'].str.contains('QC_', na=False)]

        # Generate runid for the filtered mstl_rnd_details
        mstl_rnd_details['runid'] = mstl_rnd_details['sequencer_name'] + '-' + mstl_rnd_details['run_number'].astype(str)
        mstl_rnd_details = mstl_rnd_details[['order_id', 'runid', 'barcode']]

        combined_details = pd.concat([sequencer_details, mstl_rnd_details], ignore_index=True)
        
        for role in ['recipient', 'donor1', 'donor2']:
            role_data = combined_details.rename(columns={
                'order_id': role,
                'barcode': '{}_barcode'.format(role),
                'runid': '{}_runid'.format(role)
            })

            merged_data = pd.merge(merged_data, role_data, on=role, how='left')
            rnd_merged_data = pd.merge(rnd_merged_data, role_data, on=role, how='left')

        mrn_details = self.mstl_specimen[['order_id', 'mrn']]
        merged_data = pd.merge(merged_data, mrn_details.rename(columns={'order_id': 'recipient'}), on='recipient', how='left')
        rnd_merged_data = pd.merge(rnd_merged_data, mrn_details.rename(columns={'order_id': 'recipient'}), on='recipient', how='left')

        merged_data['order_id'] = merged_data['panel']
        rnd_merged_data['order_id'] = rnd_merged_data['panel']
        
        merged_data = merged_data[['sequencer_name', 'run_number', 'barcode', 'order_id', 'tests_ordered', 'mrn', 'recipient_barcode', 'recipient_runid', 'donor1_barcode', 'donor1_runid', 'donor2_barcode', 'donor2_runid']]
        rnd_merged_data = rnd_merged_data[['sequencer_name', 'run_number', 'barcode', 'order_id', 'tests_ordered', 'mrn', 'recipient_barcode', 'recipient_runid', 'donor1_barcode', 'donor1_runid', 'donor2_barcode', 'donor2_runid']]

        results.extend(merged_data.to_dict('records'))
        results.extend(rnd_merged_data.to_dict('records'))

        df = pd.DataFrame(results)
        control_identifiers = df[df['tests_ordered'] == 'Control'][['recipient_runid', 'recipient_barcode']].drop_duplicates()
        control_tuples = list(zip(control_identifiers['recipient_runid'], control_identifiers['recipient_barcode']))

        mask = (
            (df['tests_ordered'] == 'CHPE1') &
            (df[['recipient_runid', 'recipient_barcode']].apply(tuple, axis=1).isin(control_tuples))
        )

        filtered_df = df[~mask]

        return filtered_df

    def filter_roles(self, roles):
        sequencer_name = self.runParameters['sequencer_name']
        run_number = self.runParameters['run_number']
        chpe1_mrns = roles[roles['tests_ordered'] == 'CHPE1']['mrn']
        duplicate_mrns = chpe1_mrns[chpe1_mrns.duplicated(keep=False)].unique()
        if len(duplicate_mrns) > 0:
            keep_mask = (roles['sequencer_name'] == sequencer_name) & (roles['run_number'] == run_number)
            roles_to_keep = roles[~((roles['mrn'].isin(duplicate_mrns)) & (roles['tests_ordered'] == 'CHPE1') & ~keep_mask)]
        else:
            roles_to_keep = roles

        return roles_to_keep

    
    def update_recipient_info(self, df):
        # Filter rows with 'CHPE1' in 'tests_ordered'
        chpe1_mask = df['tests_ordered'] == 'CHPE1'
        chpe1_rows = df[chpe1_mask]

        for mrn in df['mrn'].unique():
            chpe1_row = chpe1_rows[chpe1_rows['mrn'] == mrn]
            if not chpe1_row.empty:
                sequencer_name = chpe1_row.iloc[0]['sequencer_name']
                run_number = chpe1_row.iloc[0]['run_number']
                recipient_runid = "{}-{}".format(sequencer_name, run_number) 
                recipient_barcode = chpe1_row.iloc[0]['barcode']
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
        df = df[df['barcode'].astype(int) == barcode]
        
        if not df.empty:
            donor1_id = rerun_dict.get('donor1') if rerun_dict else None
            donor2_id = rerun_dict.get('donor2') if rerun_dict else None
            if donor1_id and not donor2_id:
                df['donor2_runid'] = np.nan
                df['donor2_barcode'] = np.nan
            elif donor2_id and not donor1_id:
                df['donor1_runid'] = df['donor2_runid']
                df['donor1_barcode'] = df['donor2_barcode']
                df['donor2_runid'] = np.nan
                df['donor2_barcode'] = np.nan
            elif not donor1_id and not donor2_id:
                df = pd.DataFrame()  
            if not df.empty:
                tests_ordered = df['tests_ordered'].iloc[0]
                self.delete_entries(tests_ordered)
            else:
                print("No matching row found for the given barcode.")
        else:
            print("No matching row found for the given barcode.")
        
        return df

    def delete_entries(self,tests_ordered):
        tables = ["chimerism_markers", "informative_alleles", "chimerism_results"]
        where_clause = [
            "sequencer_name = '{}'".format(self.runParameters['sequencer_name']),
            "run_number = '{}'".format(self.runParameters['run_number']),
            "barcode = '{}'".format(self.runParameters['barcode'])
        ]
        for table in tables:
            dbs.DeleteEntry(self.runParameters, table, where_clause)
            self.runParameters['db_conn'].commit()

    def get_base_counts(self, chrom, pos, runid, brc):
        
        df = self.base_counts

        sequencer_name = runid.split('-')[0] + '-' + runid.split('-')[1]
        run_number = runid.split('-')[2]

        conditions = (
            (df['sequencer_name'] == sequencer_name) &
            (df['run_number'] == int(run_number)) &
            (df['barcode'] == int(brc)) &
            (df['chromosome'] == chrom) &
            (df['position'] == int(pos+1))
        )

        filtered_df = df[conditions]
        if not filtered_df.empty:
            row = filtered_df.iloc[0]
            return {"A": row['a_count'], "C": row['c_count'], "G": row['g_count'], "T": row['t_count'], "N": row['n_count']}
        else:
            return None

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

        try:
            self.runParameters = utils.resetPanelParameters(self.runParameters, self.Panel)

        except:
            self.runParameters[self.Panel] = {}

        informative_allele_dict = {}
       
        if self.donor2_runid and self.donor2_brc:
            if not self.donor1update and not self.donor2update:
                self.comparison_type = 'recipient vs doubledonor'

            elif self.donor1update and not self.donor2update:
                self.comparison_type = 'donor1 vs recip_donor2'

            elif not self.donor1update and self.donor2update:
                self.comparison_type = 'donor2 vs recip_donor1'
        else:
            self.comparison_type = 'recipient vs donor1'

        hotspots = self.hotspots
       
        informative_allele_entries = []

        for i in range(0, len(hotspots) - 1, 2):
            row1 = hotspots.iloc[i]
            row2 = hotspots.iloc[i + 1]

            chrom1, start1 = row1.chromosome, row1.start_position
            chrom2, start2 = row2.chromosome, row2.start_position

            if start1 > start2:
                start1, start2 = start2, start1
                chrom1, chrom2 = chrom2, chrom1

            if chrom1 != chrom2:
                continue  # Skip if chromosomes are not the same

            try:
                if self.donor2_runid and self.donor2_brc:
                    donor_indices = [1, 2]
                else:
                    donor_indices = [1]

                donor_base_counts_list1 = [
                    self.get_base_counts(chrom1, start1, 
                                        getattr(self, "donor{}_runid".format(index)), 
                                        getattr(self, "donor{}_brc".format(index)))
                    for index in donor_indices
                ]

                donor_base_counts_list2 = [
                    self.get_base_counts(chrom2, start2, 
                                        getattr(self, "donor{}_runid".format(index)), 
                                        getattr(self, "donor{}_brc".format(index)))
                    for index in donor_indices
                ]

                rec_base_counts1 = self.get_base_counts(chrom1, start1, self.recip_runid, self.recip_brc)
                rec_base_counts2 = self.get_base_counts(chrom2, start2, self.recip_runid, self.recip_brc)
            except Exception as e:
                print("Error in base counts retrieval: {}".format(e))
                donor_base_counts_list1 = None
                donor_base_counts_list2 = None
                rec_base_counts1 = None
                rec_base_counts2 = None
                return

            donor_genotypes1 = [self.get_genotype(base_counts) for base_counts in donor_base_counts_list1]
            donor_genotypes2 = [self.get_genotype(base_counts) for base_counts in donor_base_counts_list2]

            rec_gt1 = self.get_genotype(rec_base_counts1)
            rec_gt2 = self.get_genotype(rec_base_counts2)

            self.fill_full_markers(chrom1, start1, donor_genotypes1,rec_gt1)
            self.fill_full_markers(chrom2, start2, donor_genotypes2,rec_gt2)

            if not all(allele in ('A', 'C', 'G', 'T') for gt in donor_genotypes1 + donor_genotypes2 for allele in gt):
                continue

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

            donor2_runid = '-1'
            donor2_barcode = '-1'
            
            if self.donor2_runid and self.donor2_brc:
                donor2_runid = str(self.donor2_runid)
                donor2_barcode = str(self.donor2_brc)

            if all(allele in ('A', 'C', 'G', 'T') for allele in rec_gt1 + rec_gt2):
                recipient_allele1 = tuple(rec_gt1)
                recipient_allele2 = tuple(rec_gt2)

                if (donor_alleles1[0][0] != recipient_allele1[0] and donor_alleles2[0][0] != recipient_allele2[0]) or (donor_alleles1[0][0] != recipient_allele1[1] and donor_alleles2[0][0] != recipient_allele2[1]):
                    
                    if donor_alleles1[0][0] != recipient_allele1[0]: 
                        recip_allele1 = recipient_allele1[0] 
                    else: 
                        recip_allele1 = recipient_allele1[1] 
                        
                    if donor_alleles2[0][0] != recipient_allele2[0]: 
                        recip_allele2 = recipient_allele2[0] 
                    else: 
                        recip_allele2 = recipient_allele2[1]
                    
                    informative_allele_dict[(chrom1, start1)] = {
                        'donor_allele': ''.join(donor_alleles1[0][0]),
                        'recip_allele': ''.join(recip_allele1),
                        'zygosity': 'homozygous' if self.is_homozygous(rec_gt1, base_counts=rec_base_counts1) else 'heterozygous' if self.is_heterozygous(rec_gt1, base_counts=rec_base_counts1) else 'unknown',
                        'donor_base_counts': donor_base_counts_list1,
                        'recip_base_counts': rec_base_counts1
                    }
                    informative_allele_dict[(chrom2, start2)] = {
                        'donor_allele': ''.join(donor_alleles2[0][0]),
                        'recip_allele': ''.join(recip_allele2),
                        'zygosity': 'homozygous' if self.is_homozygous(rec_gt2, base_counts=rec_base_counts2) else 'heterozygous' if self.is_heterozygous(rec_gt2, base_counts=rec_base_counts2) else 'unknown',
                        'donor_base_counts': donor_base_counts_list2,
                        'recip_base_counts': rec_base_counts2
                    }

                    informative_allele_entry1 = {
                        'sequencer_name': self.sample_sequencer_name,
                        'run_number': self.sample_run_number,
                        'barcode': int(self.post_brc),
                        'recipient_runid': self.recip_runid,
                        'recipient_barcode': self.recip_brc,
                        'donor1_runid': donor1_runid,
                        'donor1_barcode': donor1_barcode,
                        'donor2_runid': donor2_runid,
                        'donor2_barcode': donor2_barcode,
                        'chromosome': chrom1,
                        'position': start1,
                        'donor_allele': ''.join(sorted(donor_alleles1[0])),
                        'recip_allele': ''.join(sorted(recipient_allele1)),
                        'zygosity': 'homozygous' if self.is_homozygous(rec_gt1, base_counts=rec_base_counts1) else 'heterozygous' if self.is_heterozygous(rec_gt1, base_counts=rec_base_counts1) else 'unknown',
                        'comparison_type': self.comparison_type
                    }
                    informative_allele_entry2 = {
                        'sequencer_name': self.sample_sequencer_name,
                        'run_number': self.sample_run_number,
                        'barcode': int(self.post_brc),
                        'recipient_runid': self.recip_runid,
                        'recipient_barcode': self.recip_brc,
                        'donor1_runid': donor1_runid,
                        'donor1_barcode': donor1_barcode,
                        'donor2_runid': donor2_runid,
                        'donor2_barcode': donor2_barcode,
                        'chromosome': chrom2,
                        'position': start2,
                        'donor_allele': ''.join(sorted(donor_alleles2[0])),
                        'recip_allele': ''.join(sorted(recipient_allele2)),
                        'zygosity': 'homozygous' if self.is_homozygous(rec_gt2, base_counts=rec_base_counts2) else 'heterozygous' if self.is_heterozygous(rec_gt2, base_counts=rec_base_counts2) else 'unknown',
                        'comparison_type': self.comparison_type
                    }
                    informative_allele_entries.append(informative_allele_entry1)
                    informative_allele_entries.append(informative_allele_entry2)
            else:
                continue  # Skip if recipient genotype is not valid

        if len(informative_allele_dict) < 3:
            print("Insufficient informative alleles: %s" % (len(informative_allele_dict)))
        
        df = pd.DataFrame(informative_allele_entries)
        self.runParameters[self.Panel]['informative_alleles'] = df

        Dic = {'sequencer_name': self.sample_sequencer_name,
                'run_number': self.sample_run_number}
        Dic['tests_ordered'] = self.Panel
        Dic['barcode'] = self.post_brc
        table = 'informative_alleles'
        dbs.InsertEntry(self.runParameters,table, self.Panel, Dic)
        self.runParameters['db_conn'].commit()

        print('\n')
        print("Informative Alleles: ", informative_allele_dict)
        return informative_allele_dict

    
    def fill_full_markers(self, chrom, start, donor_genotypes, rec_gt):
        full_markers_entries = []

        donor_alleles = [('undefined',) if any(allele is None for allele in gt) else gt for gt in donor_genotypes]
        rec_allele = ('undefined',) if any(allele is None for allele in rec_gt) else rec_gt

        donor1_runid = str(self.donor1_runid)
        donor1_barcode = str(self.donor1_brc)
        donor2_runid = ''
        donor2_barcode = ''

        if self.donor2_runid and self.donor2_brc:
            donor2_runid = str(self.donor2_runid)
            donor2_barcode = str(self.donor2_brc)

        full_marker_entry = {
            'sequencer_name': self.sample_sequencer_name,
            'run_number': self.sample_run_number,
            'barcode': int(self.post_brc),
            'recipient_runid': self.recip_runid,
            'recipient_barcode': self.recip_brc,
            'donor1_runid': donor1_runid,
            'donor1_barcode': donor1_barcode,
            'donor2_runid': donor2_runid,
            'donor2_barcode': donor2_barcode,
            'chromosome': chrom,
            'position': start,
            'donor1_allele': ''.join(sorted(donor_alleles[0])),
            'donor2_allele': ''.join(sorted(donor_alleles[1])) if self.donor2_runid and self.donor2_brc else '',
            'recip_allele': ''.join(sorted(rec_allele))
        }

        full_markers_entries.append(full_marker_entry)

        df = pd.DataFrame(full_markers_entries)
        self.runParameters[self.Panel]['full_markers'] = df

        Dic = {
            'sequencer_name': self.sample_sequencer_name, 
            'run_number': self.sample_run_number,
            'tests_ordered': self.Panel,
            'barcode': self.post_brc
        }

        table = 'full_markers'
        dbs.InsertEntry(self.runParameters, table, self.Panel, Dic) 
        self.runParameters['db_conn'].commit()

        return full_markers_entries

    def count_bases_informative_alleles(self):
        """
        Count bases on informative alleles in the chimera sample.
        """
        
        def sort_key(item):
            chrom, pos = item[0]
            return chrom, pos

        informative_alleles_dict = self.select_informative_alleles()

        samples = OrderedDict()
        post_runid = "{}-{}".format(self.sample_sequencer_name, self.sample_run_number)
        samples['post'] = post_runid

        donor2_brc = self.donor2_brc if self.donor2_runid and self.donor2_brc else ''
        donor2_runid = str(self.donor2_runid) if self.donor2_runid else ''

        base_counts = OrderedDict()

        for role, runid in samples.items():
            base_counts[role] = OrderedDict()
            for chrom, pos in informative_alleles_dict:
                counts = self.get_base_counts(chrom, pos, runid, self.post_brc)
                base_counts[role][(chrom, pos)] = counts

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
        print("Base Counts: ",base_counts)
        
        if not informative_alleles_dict:
            print("No informative alleles found. Exiting chimerism calculation.")
            return

        for position, alleles in informative_alleles_dict.items():
            donor_allele, recipient_allele = alleles['donor_allele'], alleles['recip_allele']
            zygosity = alleles['zygosity']
            counts = base_counts.get('post', {}).get(position, {})
            A, B = counts.get(recipient_allele, 0), counts.get(donor_allele, 0)
            Total = A + B 
            
            # Calculate chimerism, adjust for zygosity, and convert to percentage
            if Total == 0:
                chimerism = 0
            elif zygosity == 'heterozygous' and A > B:
                chimerism = (2 * ((Total - A) / (Total))) * 100
            elif zygosity == 'heterozygous' and A <= B:
                chimerism = (2 * ((A) / (Total))) * 100
            else:
                chimerism = (A / (Total)) * 100

            chimerism_values.append(float(round(chimerism, 2)))

            chimerism_markers_entry = {
                'sequencer_name': self.sample_sequencer_name,
                'run_number': self.sample_run_number,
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
            
        Dic = {'sequencer_name': self.sample_sequencer_name,
                'run_number': self.sample_run_number}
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
        initial_results = self.calculate_chimerism()
        if initial_results is None:
            print('Initial chimerism calculation failed; no informative markers found.')
            recipient_contribution, donors_contribution, initial_sd, informative1 = None, None, None, 0
        else:
            recipient_contribution, donors_contribution, initial_sd, informative1 = initial_results

        # Step 2: Update roles for double donor scenario
        self.update_donor1_to_recip()

        # Step 3: Calculate chimerism with updated roles
        recalculated_results = self.calculate_chimerism()
        if recalculated_results is None:
            print('Donor1 calculation failed; no informative markers found after first update.')
            recalculated_chimerism1, recip_donor_contribution, second_sd, informative2 = None, None, None, 0
        else:
            recalculated_chimerism1, recip_donor_contribution, second_sd, informative2 = recalculated_results

        # Step 4: Calculate the proportionate contributions of each donor
        donor1_contribution = recalculated_chimerism1

        # Step 5: Update roles again for double donor scenario
        self.update_donor2_to_recip()

        # Step 6: Calculate chimerism again with updated roles
        recalculated_results = self.calculate_chimerism()
        if recalculated_results is None:
            print('Donor2 calculation failed; no informative markers found after second update.')
            recalculated_chimerism2, recip_donor_contribution, third_sd, informative3 = None, None, None, 0
        else:
            recalculated_chimerism2, recip_donor_contribution, third_sd, informative3 = recalculated_results

        # Step 7: Calculate the proportionate contributions of each donor
        donor2_contribution = recalculated_chimerism2

        # Ensure recipient contribution is always calculated
        none_count = sum(x is None for x in [recipient_contribution, donor1_contribution, donor2_contribution])

        if recipient_contribution is None:
            # Set all to -1 if recipient_contribution is missing
            donor1_contribution = donor2_contribution = recipient_contribution = -1
        else:
            if none_count == 1:
                # Ensure that the sum of contributions is 100%
                if donor1_contribution is None:
                    donor1_contribution = 100 - donor2_contribution - recipient_contribution
                elif donor2_contribution is None:
                    donor2_contribution = 100 - donor1_contribution - recipient_contribution
            elif none_count > 1:
                # Set donor contributions to -1 if they cannot be calculated
                if donor1_contribution is None:
                    donor1_contribution = -1
                if donor2_contribution is None:
                    donor2_contribution = -1
            else:
                # Adjust all contributions to ensure they sum up to 100
                total_contribution = recipient_contribution + donor1_contribution + donor2_contribution
                if total_contribution != 100:
                    scaling_factor = 100 / total_contribution
                    recipient_contribution *= scaling_factor
                    donor1_contribution *= scaling_factor
                    donor2_contribution *= scaling_factor

        # Combine informative markers from both calculations
        combined_informative = int(informative1 + informative2 + informative3)

        return recipient_contribution, donor1_contribution, donor2_contribution, initial_sd, combined_informative 


    def update_donor1_to_recip(self): 
        """
        Update the roles in double donor cases for recalculation.
        Swapping recipient with donor1.
        """

        self.donor1update = True 
        self.donor2update = None
        self.recip_runid, self.recip_brc, self.donor1_runid, self.donor1_brc, self.donor2_runid, self.donor2_brc = \
        self.donor1_runid, self.donor1_brc, self.recip_runid, self.recip_brc, self.donor2_runid, self.donor2_brc
        

    def update_donor2_to_recip(self): 
        """
        Update the roles in double donor cases for recalculation.
        Swapping recipient with donor2.
        """
        self.donor1update = None
        self.donor2update = True 
        self.recip_runid, self.recip_brc, self.donor1_runid, self.donor1_brc, self.donor2_runid, self.donor2_brc = \
        self.donor2_runid, self.donor2_brc, self.recip_runid, self.recip_brc, self.donor1_runid, self.donor1_brc
        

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
            # Check if full_markers contains exactly 168 rows for the given combination
            marker_count = self.full_markers[
                (self.full_markers['sequencer_name'] == self.sample_sequencer_name) &
                (self.full_markers['barcode'] == self.post_brc) &
                (self.full_markers['run_number'] == self.sample_run_number)
            ].shape[0]

            # Check if at least one of those rows exists in informative_alleles
            exists_in_informative = not self.informative_alleles[
                (self.informative_alleles['sequencer_name'] == self.sample_sequencer_name) &
                (self.informative_alleles['barcode'] == self.post_brc) &
                (self.informative_alleles['run_number'] == self.sample_run_number)
            ].empty
            if marker_count == 168 and exists_in_informative:
                print("Pre Transplant ran on previous run")
            else:
                self.select_informative_alleles()

        else:
            print('Running Post Analysis for Barcode', int(self.post_brc))
            results = self.calculate_chimerism()
            if results is None:
                print('Chimerism calculation failed; no informative markers found.')
                return
            recipient_contribution, donor_contribution, sd, informative = results
            print("\nDonor Contribution: {:.2f}%".format(donor_contribution))
            print("Recipient Contribution: {:.2f}%".format(recipient_contribution))
            chimerism_result_entry = {
                'sequencer_name': self.sample_sequencer_name,
                'run_number': self.sample_run_number,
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
            
            Dic = {'sequencer_name': self.sample_sequencer_name,
                'run_number': self.sample_run_number}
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
            # Check if full_markers contains exactly 168 rows for the given combination
            marker_count = self.full_markers[
                (self.full_markers['sequencer_name'] == self.sample_sequencer_name) &
                (self.full_markers['barcode'] == self.post_brc) &
                (self.full_markers['run_number'] == self.sample_run_number)
            ].shape[0]

            # Check if at least one of those rows exists in informative_alleles
            exists_in_informative = not self.informative_alleles[
                (self.informative_alleles['sequencer_name'] == self.sample_sequencer_name) &
                (self.informative_alleles['barcode'] == self.post_brc) &
                (self.informative_alleles['run_number'] == self.sample_run_number)
            ].empty
            if marker_count == 168 and exists_in_informative:
                print("Pre Transplant ran on previous run")
            else:
                self.select_informative_alleles()
                self.update_donor1_to_recip()
                self.select_informative_alleles()
                self.update_donor2_to_recip()
                self.select_informative_alleles()
        else:
            print('Running Post Analysis for Barcode', int(self.post_brc))
            results = self.calculate_double_donor_chimerism()
            if results is None:
                print('Chimerism calculation failed; no informative markers found.')
                return
            recipient_contribution, donor1_contribution, donor2_contribution, sd, informative = results
            print("\nDonor 1 Contribution: {:.2f}%".format(donor1_contribution))
            print("Donor 2 Contribution: {:.2f}%".format(donor2_contribution))
            print("Recipient Contribution: {:.2f}%".format(recipient_contribution))
            for test_type in self.runParameters['run_barcodes'].values():
                if int(self.post_brc) in test_type.get('dna', {}):
                    test_ordered = test_type['dna'][int(self.post_brc)]['tests_ordered']
            chimerism_result_entry = {
                'sequencer_name': self.sample_sequencer_name,
                'run_number': self.sample_run_number,
                'barcode': [self.post_brc],
                'tests_ordered': [test_ordered],
                'donor1_contribution': [round(donor1_contribution, 2)],
                'donor2_contribution': [round(donor2_contribution, 2)],
                'recipient_contribution': [round(recipient_contribution, 2)],
                'sd':round(sd,2),
                'informative':informative
            }

            print(chimerism_result_entry)

            df = pd.DataFrame(chimerism_result_entry)
            self.runParameters[self.Panel]['chimerism_results'] = df      

            Dic = {'sequencer_name': self.sample_sequencer_name,
                'run_number': self.sample_run_number}
            Dic['tests_ordered'] = self.Panel
            Dic['barcode'] = self.post_brc
            table = 'chimerism_results'
            dbs.InsertEntry(self.runParameters,table, self.Panel, Dic)
            self.runParameters['db_conn'].commit()
        self.reset_roles()
            
    def run(self):
        print("\n============ Starting Chimerism Calculations ============")

        rerun = self.runParameters.get("rerun", "")

        if rerun and not pd.isna(rerun) and rerun != "":
            roles = self.get_rerun_roles()
        else:
            roles= self.get_roles()

        self.roles = self.filter_roles(self.update_recipient_info(roles))
        self.roles = self.roles.drop_duplicates()

        results = {}
        folder = self.runParameters['folder']['output']

        priority_order = {'CHPE1': 1, 'Control': 2, 'PREMIX': 3}
        self.roles['sort_priority'] = self.roles['tests_ordered'].map(priority_order)
        self.roles['sort_priority'].fillna(999, inplace=True)
        self.roles.sort_values('sort_priority', ascending=True, inplace=True)
        self.roles.drop('sort_priority', axis=1, inplace=True)

        self.roles = self.roles.fillna('')

        print(self.roles)
        #exit()

        for index, row in self.roles.iterrows():
            test_code = row['tests_ordered']
            brc = row['barcode']
            sample_sequencer_name = row['sequencer_name']
            sample_run_number = row['run_number']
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

            self.sample_sequencer_name = sample_sequencer_name
            self.sample_run_number = int(sample_run_number)
            self.recip_runid = recip_runid
            self.recip_brc = int(recip_brc)
            self.donor1_runid = donor1_runid
            self.donor1_brc = int(donor1_barcode)
            self.post_brc = brc
            self.donor1update = None
            self.donor2update = None

            if rerun and not pd.isna(rerun) and rerun != "":
                self.pre = False
                self.control = False
                print('Donor 1:', self.donor1_runid, self.donor1_brc)
                if donor2_runid and donor2_barcode:
                    self.donor2_runid = donor2_runid
                    self.donor2_brc = int(donor2_barcode)
                    print('Donor 2:', self.donor2_runid, self.donor2_brc)
                    print("Double Donor Analysis:")
                    self.process_double_donor(results)
                elif not donor2_runid and not donor2_barcode:
                    print("Single Donor Analysis:")
                    self.donor2_runid = None
                    self.donor2_brc = None
                    self.process_single_donor(results)

            elif test_code == 'CHPE1':
                self.pre = True
                self.control = False
                print("Pre-Transplant Analysis:")
                print('Donor 1:', self.donor1_runid, self.donor1_brc)
                if donor2_runid and donor2_barcode:
                    self.donor2_runid = donor2_runid
                    self.donor2_brc = int(donor2_barcode)
                    print('Donor 2:', self.donor2_runid, self.donor2_brc)
                    self.process_double_donor(results)
                self.donor2_runid = None
                self.donor2_brc = None
                self.process_single_donor(results)

            elif test_code == 'ZYGOSITY':
                self.pre = True
                self.control = False
                print("Zygosity Study:")
                print('Donor 1:', self.donor1_runid, self.donor1_brc)
                if donor2_runid and donor2_barcode:
                    self.donor2_runid = donor2_runid
                    self.donor2_brc = int(donor2_barcode)
                    print('Donor 2:', self.donor2_runid, self.donor2_brc)
                    self.process_double_donor(results)
                self.donor2_runid = None
                self.donor2_brc = None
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
                self.process_double_donor(results)

            elif test_code == 'Control' and not (donor2_runid and donor2_barcode):
                self.pre = False
                self.control = True
                print("Running QC:")
                self.donor2_runid = None
                self.donor2_brc = None
                print("Single Donor Analysis:")
                print('Donor:', self.donor1_runid, self.donor1_brc)
                self.process_single_donor(results)
                
            elif donor2_runid and donor2_barcode:
                self.pre = False
                self.control = False
                self.donor2_runid = donor2_runid
                self.donor2_brc = int(donor2_barcode)
                print("Double Donor Analysis:")
                print('Donor 1:', self.donor1_runid, self.donor1_brc)
                print('Donor 2:', self.donor2_runid, self.donor2_brc)
                self.process_double_donor(results)

            else:
                self.control = False
                self.pre = False
                self.donor2_runid = None
                self.donor2_brc = None
                print("Single Donor Analysis:")
                print('Donor:', self.donor1_runid, self.donor1_brc)
                self.process_single_donor(results)

        if not recip_brc:
            print("No Pre-Transplant Information is Available for this patient")

        self.runParameters['db_conn'].close()
        print("\n================ Chimerism Run Completed ================")
        YELLOW = '\033[93m'
        RESET_COLOR = '\033[0m'
        print(YELLOW + "Note: Open '/media/data/Output/logs' to see detailed logging." + RESET_COLOR)
