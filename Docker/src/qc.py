import os
import subprocess
import pandas as pd
import dbs
import utils

class Qc(object):
    def __init__(self, runParameters):
        self.runParameters = runParameters
        self.coverage_file = "coverage.txt"
        self.results = {}
        self.failed_amplicons = []
        self.bed_file = os.path.join(self.runParameters['file']['targetregion'])     
        self.thresholds = self.get_thresholds()
        self.initialize_parameters()

    def get_thresholds(self):
        params_df = self.runParameters['local_db']['params_parameters']
        return params_df.set_index('key')['value'].to_dict()

    def initialize_parameters(self):
        self.minReadUniform = 0.01 * float(self.thresholds.get('min_read_uniformity', 0))
        self.minSampleCov = float(self.thresholds.get('min_sample_coverage', 0))
        self.minAmpliconCov = float(self.thresholds.get('min_amplicon_coverage', 0))
        self.minReadTargetOverlap = float(self.thresholds.get('min_read_target_overlap', 0))

    def calculate_mapped_reads(self):
        cmd = "samtools view -F 4 -c {}".format(self.bam_file)
        result = subprocess.check_output(cmd, shell=True).strip()
        self.results['mapped_reads'] = int(result)

    def calculate_on_target_reads(self):
        cmd = "bedtools intersect -abam {} -b {} -bed | wc -l".format(self.bam_file, self.bed_file)
        result = subprocess.check_output(cmd, shell=True).strip()
        self.results['on_target_reads'] = int(result)

    def calculate_on_target_percentage(self):
        mapped_reads = self.results.get('mapped_reads', 0)
        on_target_reads = self.results.get('on_target_reads', 0)

        if mapped_reads > 0:
            self.results['on_target_percentage'] = (on_target_reads / float(mapped_reads)) * 100
        else:
            print("Warning: Mapped reads are zero or missing. Setting on_target_percentage to None.")
            self.results['on_target_percentage'] = None

    def calculate_mean_depth(self):
        cmd = "bedtools coverage -a {} -b {} > {}".format(self.bed_file, self.bam_file, self.coverage_file)
        subprocess.call(cmd, shell=True)
        coverage_data = pd.read_csv(self.coverage_file, sep='\t', header=None)
        self.results['mean_depth'] = coverage_data[6].mean()

    def calculate_uniformity(self):
        threshold = self.results['mean_depth'] * self.minReadUniform
        coverage_data = pd.read_csv(self.coverage_file, sep='\t', header=None)
        total_bases = len(coverage_data)
        uniform_bases = len(coverage_data[coverage_data[6] >= threshold])
        self.results['uniformity'] = (uniform_bases / float(total_bases)) * 100

    def identify_failed_amplicons(self):
        threshold = self.minAmpliconCov
        coverage_data = pd.read_csv(self.coverage_file, sep='\t', header=None)
        failed_amplicons = coverage_data[coverage_data[6] < threshold]
        self.failed_amplicons = failed_amplicons.values.tolist()
        self.results['failed_amplicons'] = len(failed_amplicons)

    def qcpass_fail_coverage_summary(self):
        sample_coverage_pass = self.results.get('mean_depth', 0) >= self.minSampleCov
        read_uniformity_pass = self.results.get('uniformity', 0) >= self.minReadUniform
        target_overlap_pass = self.results.get('on_target_percentage', 0) >= self.minReadTargetOverlap

        return 'Pass' if sample_coverage_pass and read_uniformity_pass and target_overlap_pass else 'Fail'

    def qcpass_fail_coverage_amplicons(self, amplicon_coverage):
        return 'Pass' if amplicon_coverage >= self.minAmpliconCov else 'Fail'

    def insert_into_coverage_summary(self):
        full_dict = {
            'sequencer_name': self.runParameters['sequencer_name'],
            'run_number': int(self.runParameters['run_number']),
            'barcode': int(self.Brc),
            'tests_ordered': self.Panel,
            'qc': self.qcpass_fail_coverage_summary(),
            'uniformity': self.results.get('uniformity', None),
            'on_target': self.results.get('on_target_percentage', None),
            'mapped_reads': int(self.results.get('mapped_reads', None)),
            'mean_depth': self.results.get('mean_depth', None)
        }
        table = 'coverage_summary'
        df = pd.DataFrame([full_dict])
        self.runParameters = utils.resetPanelParameters(self.runParameters, self.Panel)
        self.runParameters[self.Panel][table] = df
        Dic = {
            'sequencer_name': self.runParameters['sequencer_name'],
            'run_number': int(self.runParameters['run_number']),
            'barcode': int(self.Brc),
            'tests_ordered': self.Panel
        }
        dbs.InsertEntry(self.runParameters, table, self.Panel, Dic)
        self.runParameters['db_conn'].commit()

    def insert_into_coverage_amplicons(self):
        sequencer_name = self.runParameters['sequencer_name']
        run_number = int(self.runParameters['run_number'])
        barcode = int(self.Brc)
        tests_ordered = self.Panel

        coverage_data = pd.read_csv(self.coverage_file, sep='\t', header=None)
        amplicons_data = []

        for _, amplicon in coverage_data.iterrows():
            target = amplicon[3]
            coverage = amplicon[6]
            qc = self.qcpass_fail_coverage_amplicons(coverage)
            full_dict = {
                'sequencer_name': sequencer_name,
                'run_number': run_number,
                'barcode': barcode,
                'tests_ordered': tests_ordered,
                'target': target,
                'coverage': coverage,
                'qc': qc
            }
            amplicons_data.append(full_dict)

            table = 'coverage_amplicons'
            df = pd.DataFrame(amplicons_data)
            self.runParameters[self.Panel][table] = df
            Dic = {
                'sequencer_name': sequencer_name,
                'run_number': run_number,
                'barcode': barcode,
                'tests_ordered': tests_ordered,
                'target': target
            }
            dbs.InsertEntry(self.runParameters, table, self.Panel, Dic)
            self.runParameters['db_conn'].commit()

    def run(self):

        barcodes = self.runParameters['bam_files'].keys()
        
        for brc in barcodes:
            self.Brc = brc
            if 'realigned_bams' not in self.runParameters:
                self.runParameters['realigned_bams'] = {}
        
            ou_bam_dir = os.path.join(self.runParameters['folder']['output'], self.runParameters['runid'], 'bam', str(self.Brc))
            in_bam = str(self.runParameters['bam_files'][self.Brc])
            base_filename = os.path.basename(in_bam).replace('.bam','.realigned.bam')
            ou_bam = os.path.join(ou_bam_dir,  base_filename)
            
            self.runParameters['realigned_bams'][self.Brc] = ou_bam
            self.bam_file = str(self.runParameters['realigned_bams'][self.Brc]) 
            
            print("\nRunning QC Analysis on {} for Barcode {}".format(self.bam_file,self.Brc))

            for test_type in self.runParameters['run_barcodes'].values():
                if int(self.Brc) in test_type.get('dna', {}):
                    self.Panel = test_type['dna'][int(self.Brc)]['tests_ordered']
            self.calculate_mapped_reads()
            self.calculate_on_target_reads()
            self.calculate_on_target_percentage()
            self.calculate_mean_depth()
            self.calculate_uniformity()
            self.identify_failed_amplicons()
            self.print_results()
            self.insert_into_coverage_summary()
            self.insert_into_coverage_amplicons()

    def print_results(self):
        print("Mapped Reads: {}".format(self.results['mapped_reads']))
        print("On Target Reads: {}".format(self.results['on_target_reads']))
        if self.results['on_target_percentage'] is not None:
            print("On Target Percentage: {:.2f}%".format(self.results['on_target_percentage']))
        else:
            print("On Target Percentage: Not calculated")
        print("Mean Depth: {:.2f}".format(self.results['mean_depth']))
        print("Uniformity: {:.2f}%".format(self.results['uniformity']))
        print("Failed Amplicons: {}".format(self.results['failed_amplicons']))
        print("Failed Amplicons List: {}".format(self.failed_amplicons))