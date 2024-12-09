import os
import re
import time
import subprocess
import pandas as pd
from collections import Counter
import multiProcess
import dbs

class Realignment(object):
    def __init__(self, runParameters):
        self.runParameters = runParameters
        self.runParameters['bams'] = {}
        self.hotspot_pairs = self.runParameters['local_db']['hotspot_pairs'][['chromosome1', 'start1', 'ref_allele1',
                                                                             'alt_allele1', 'chromosome2', 'start2', 'ref_allele2',
                                                                             'alt_allele2']]
        self.Cores = int(self.runParameters['cores']['total'] / self.runParameters['cores']['alignment'])
        self.Options = '-o 2 -i bam -u -q 50000 --prefix-exclude 5 -Y -J 25 --end-repair 15 --do-repeat-clip --context stage1 map4'


    def realign(self, Brc, ReturnedData):
        try: 
            in_bam = str(self.runParameters['bam_files'][Brc])
            if not in_bam:
                return ReturnedData

            ou_bam_dir = os.path.join(self.runParameters['folder']['output'], self.runParameters['runid'], 'bam', str(Brc))
            if not os.path.exists(ou_bam_dir):
                subprocess.call('mkdir -p %s' % ou_bam_dir, shell=True)

            base_filename = os.path.basename(in_bam).replace('.bam','.realigned.bam')
            ou_bam = os.path.join(ou_bam_dir,  base_filename)

            log_file = ou_bam.replace('.bam', '.1.log')

            cmd = '''%s mapall -f %s -n %s -r %s %s > %s 2>>%s''' % (
                self.runParameters['ts']['aligner'],
                self.runParameters['file']['genome'],
                str(self.runParameters['cores']['alignment']),
                in_bam,
                self.Options,
                ou_bam,
                log_file)
            subprocess.call(cmd, shell=True)

            if not os.path.exists(ou_bam):
                return ReturnedData

            tmpfile = ou_bam.replace('.bam', '.bam.tmp')
            subprocess.call('samtools sort %s -o %s' % (ou_bam, tmpfile), shell=True)
            subprocess.call('mv %s %s' % (tmpfile, ou_bam), shell=True)
            subprocess.call('samtools index %s' % ou_bam, shell=True)

            
            if not os.path.exists(ou_bam):
                print("Realigned BAM file not created for barcode: {}".format(Brc))
                return ReturnedData

            if 'realigned_bams' not in self.runParameters:
                self.runParameters['realigned_bams'] = {}
            self.runParameters['realigned_bams'][Brc] = ou_bam

            ReturnedData[Brc] = ou_bam
        except Exception as e:
            print("Error in realigning BAM for Brc {}: {}".format(Brc, e))
            pass

        return ReturnedData

    def gather(self, temporary_data):
        self.runParameters['bams'] = {Brc: temporary_data['returned_data'][Brc] for Brc in temporary_data['returned_data'].keys()}

    def run(self):
        barcodes = self.runParameters['bam_files'].keys()
        temporary_data = {'function': self.realign,
                          'arguments': barcodes,
                          'nb_cores': self.Cores}
        temporary_data = multiProcess.MultiProcess(temporary_data).run()
        self.gather(temporary_data)