__author__ = "David Alouani, david.j.alouani@gmail.com"
__date__ = "January 01, 2017 10:00:00 AM"

import os
import re
import time
import subprocess
import multiProcess
from filesmodule import Filesmodule

class Torrentsuite(object):
    def __init__(self,runParameters):
        self.runParameters  = runParameters
        self.runParameters['vcfs'] = {}
        self.Cores = int(self.runParameters['cores']['total']/self.runParameters['cores']['vcf'])

    def extract(self, Brc, ReturnedData):
        if not Brc in self.runParameters['bams'].keys():
            print '... Warning: No realigned bam found for : ', bam
            return ReturnedData
        bam_dir = os.path.join(self.runParameters['folder']['output'],self.runParameters['runid'])
        bam_dir = os.path.join(bam_dir,'bam/'+str(Brc))
        cmd = '''python  %s -N %s --input-bam %s --primer-trim-bed %s --generate-gvcf on --postprocessed-bam %s \
        --reference-fasta %s --parameters-file %s --output-dir %s --bin-dir %s \
        --error-motifs-dir %s --hotspot-vcf %s''' % (self.runParameters['ts']['variant_caller'],
                                                     str(self.runParameters['cores']['vcf']),
                                                     self.runParameters['bams'][Brc],
                                                     self.runParameters['file']['targetregion'],
                                                     self.runParameters['bams'][Brc].replace('.realigned.bam', '.realigned_processed.bam'),
                                                     self.runParameters['file']['genome'],
                                                     self.runParameters['ts']['parameters'],
                                                     bam_dir,
                                                     self.runParameters['ts']['bin'],
                                                     bam_dir,
                                                     self.runParameters['file']['hotspots'])
        #try:
        subprocess.call(cmd, shell=True)
        #except:
        #    pass
        return ReturnedData


    def convert(self, Brc, ReturnedData):
        bam_dir = os.path.join(self.runParameters['folder']['output'],self.runParameters['runid'])
        bam_dir = os.path.join(bam_dir,'bam/'+str(Brc))
        in_vcf = os.path.join(bam_dir, 'TSVC_variants.vcf')
        if not os.path.exists(in_vcf):
            print '... Warning: No realigned bam found for : ', in_vcf
            return ReturnedData

        vcf_dir = os.path.join(self.runParameters['folder']['output'],self.runParameters['runid'])
        vcf_dir = os.path.join(vcf_dir,'vcf/'+str(Brc))
        subprocess.call('''mkdir -p %s'''%vcf_dir,shell=True)
        subprocess.call('''mv %s %s/'''%(in_vcf,vcf_dir),shell=True)

        in_vcf = os.path.join(vcf_dir, 'TSVC_variants.vcf')
        ou_vcf = os.path.join(vcf_dir,'vcf_Brc_'+str(Brc)+'.xls')
        cmd = '''python %s --suppress-no-calls off --input-vcf %s \
                 --region-bed %s --hotspots --output-xls %s --alleles2-xls %s \
                 --library-type AmpliSeq''' % (self.runParameters['ts']['vcf_to_xls'],
                                               in_vcf,
                                               self.runParameters['file']['targetregion'],
                                               in_vcf.replace('.vcf', '.1.log'),
                                               ou_vcf)
        try:
            subprocess.call(cmd, shell=True)
            files_module = Filesmodule([in_vcf])
            files_module.bgZip()
            files_module.Tabix()
            ReturnedData[Brc] = in_vcf.replace('.vcf','.vcf.gz') 
        except:
            pass
        return ReturnedData

    def gather(self,temporary_data):
        self.runParameters['vcfs'] = {Brc:temporary_data['returned_data'][Brc] for Brc in temporary_data['returned_data'].keys()}

    def run(self):
        temporary_data = {'function':self.extract,
                          'arguments':self.runParameters['barcodes'],
                          'nb_cores':self.Cores}
        temporary_data = multiProcess.MultiProcess(temporary_data).run()

        temporary_data = {'function':self.convert,
                          'arguments':self.runParameters['barcodes'],
                          'nb_cores':self.Cores}
        temporary_data = multiProcess.MultiProcess(temporary_data).run()
        self.gather(temporary_data)
