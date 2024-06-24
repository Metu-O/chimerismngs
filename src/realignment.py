import os
import re
import time
from bamsmodule import Bamsmodule
import subprocess
import multiProcess
import pysam

class Realignment(object):
    def __init__(self, runParameters):
        self.runParameters = runParameters
        self.runParameters['bams'] = {}
        self.hotspot_pairs = self.runParameters['local_db']['hotspot_pairs'][['chromosome1', 'start1', 'ref_allele1', 'alt_allele1', 'chromosome2', 'start2', 'ref_allele2', 'alt_allele2']]
        self.Cores = int(self.runParameters['cores']['total'] / self.runParameters['cores']['alignment'])
        self.Options = '-o 2 -i bam -u -q 50000 --prefix-exclude 5 -Y -J 25 --end-repair 15 --do-repeat-clip --context stage1 map4'

    def find_bam(self, folderName, include, exclude):
        Output = []
        if not os.path.exists(folderName):
            return Output
        try:
            StrgArr = subprocess.check_output('cd %s; ls' % folderName, shell=True).split('\n')
            Output = [x for x in StrgArr if (x != '')]
            if include:
                Output = [x for x in Output if (len([y for y in include if y in x]) == len(include))]
            if exclude:
                Output = [x for x in Output if (len([y for y in exclude if y in x]) == 0)]
        except:
            pass
        return Output

    def realign(self, Brc, ReturnedData):
        try:
            sBrc = str(Brc).zfill(3)
            Strg = 'IonXpress_' + sBrc
            in_bam_dir = os.path.join(self.runParameters['folder']['input'], self.runParameters['runid'])
            
            in_bam = self.find_bam(in_bam_dir, [Strg, '.bam'], ['.bai'])
            if not in_bam:
                return ReturnedData
            in_bam = os.path.join(in_bam_dir, in_bam[0])
            
            ou_bam_dir = os.path.join(self.runParameters['folder']['output'], self.runParameters['runid'], 'bam', str(Brc))
            subprocess.call('mkdir -p %s' % ou_bam_dir, shell=True)

            ou_bam = os.path.join(ou_bam_dir, Strg + '_rawlib.realigned.bam')

            log_file = ou_bam.replace('.bam', '.1.log')
            cmd = '''%s mapall -f %s -n %s -r %s %s > %s 2>>%s''' % (self.runParameters['ts']['aligner'],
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

            # Perform CASAL filtering
            filtered_bam, false_positive_percent = self.filter_bam_for_casal(ou_bam, self.hotspot_pairs)

            subprocess.call('samtools sort %s -o %s' % (filtered_bam, tmpfile), shell=True)
            subprocess.call('mv %s %s' % (tmpfile, filtered_bam), shell=True)
            subprocess.call('samtools index %s' % filtered_bam, shell=True)

            if not filtered_bam:
                return ReturnedData

            ReturnedData[Brc] = filtered_bam
        except Exception as e:
            print("Error in realigning BAM for Brc {}: {}".format(Brc, e))
            pass
        return ReturnedData

    def filter_bam_for_casal(self, filename, hotspot_pairs):
        """
        Filter a BAM file for reads containing mutations at paired locations (CASAL).
        """
        filtered_file = filename.replace('.bam', '_CASAL.bam')

        input_bam = pysam.AlignmentFile(filename, "rb")
        
        if not os.path.exists(filename + ".bai"):
            pysam.index(filename)
        
        output_bam = pysam.AlignmentFile(filtered_file, "wb", template=input_bam)
        
        total_reads = 0
        false_positives = 0
        true_positives = 0

        for row in hotspot_pairs.itertuples():
            chrom1 = row.chromosome1
            pos1 = row.start1
            ref1 = row.ref_allele1
            alt1 = row.alt_allele1
            chrom2 = row.chromosome2
            pos2 = row.start2
            ref2 = row.ref_allele2
            alt2 = row.alt_allele2

            for read in input_bam.fetch(chrom1, pos1, pos2):
                total_reads += 1
                if self.is_mutation_or_wildtype_present(read, pos1, pos2, ref1, ref2, alt1, alt2):
                    true_positives += 1
                    output_bam.write(read)
                else:
                    false_positives += 1

        input_bam.close()
        output_bam.close()
        false_positive_rate = false_positives / float(total_reads) if total_reads > 0 else 0
        false_positive_percent = false_positive_rate * 100

        print("\nFiltered_file: {}\nTotal reads: {}\nTrue positives: {}\nFalse positives: {}".format(filtered_file, total_reads, true_positives, false_positives))
        return filtered_file, false_positive_percent

    def is_mutation_or_wildtype_present(self, read, pos1, pos2, ref1, ref2, alt1, alt2):
        """
        Check if the read contains mutations or wildtype alleles at paired locations.
        Each hotspot pair contains two tuples: (chromosome, position, reference allele, alternate allele).
        """
        sequence = read.query_sequence
        if read.reference_start <= pos1 <= read.reference_end and read.reference_start <= pos2 <= read.reference_end:
            read_pos1 = pos1 - read.reference_start
            read_pos2 = pos2 - read.reference_start
            if read_pos1 < 0 or read_pos1 >= len(sequence) or read_pos2 < 0 or read_pos2 >= len(sequence):
                return False
            try:
                base_at_pos1 = sequence[read_pos1]
                base_at_pos2 = sequence[read_pos2]
            except:
                base_at_pos1 = None
                base_at_pos2 = None
            if (base_at_pos1 == ref1 and base_at_pos2 == ref2) or (base_at_pos1 == alt1 and base_at_pos2 == alt2):
                return True
        return False

    def gather(self, temporary_data):
        self.runParameters['bams'] = {Brc: temporary_data['returned_data'][Brc] for Brc in temporary_data['returned_data'].keys()}

    def run(self):
        barcodes = [key for category in self.runParameters['run_barcodes'].values() for sample_type in category.values() for key in sample_type.keys()]
        temporary_data = {'function': self.realign,
                          'arguments': barcodes,
                          'nb_cores': self.Cores}
        temporary_data = multiProcess.MultiProcess(temporary_data).run()
        self.gather(temporary_data)
