__author__ = "David Alouani, david.j.alouani@gmail.com"
__date__ = "January 01, 2017 10:00:00 AM"

import os
import subprocess
import re
import pysam
from Bio import SeqIO
import filesmodule

class Bamsmodule(object):
    def __init__(self, Args):
        self.Args = Args

    def sort(self):
        filename = self.Args[0]
        if not os.path.exists(filename):
            return
        if not filename.endswith('.bam'):
            return
        tmpfile = filename.replace('.bam','.bam.tmp')
        cmd = '''samtools sort %s -o %s''' % (filename,tmpfile)
        subprocess.call(cmd, shell=True)
        filesmodule.Filesmodule([tmpfile,filename]).rename()

    def indexing(self):
        filename = self.Args[0]
        if not filename.endswith('.bam'):
           return
        if not os.path.exists(filename):
           return
        cmd = '''samtools index %s''' %filename
        subprocess.call(cmd, shell=True)

    def variantfile(self):
        filename = self.Args[0]
        if not filename.endswith('.vcf.gz'):
           return
        if not os.path.exists(filename):
           return
        return pysam.VariantFile(filename)

    def alignmentfile(self):
        filename = self.Args[0]
        if not filename.endswith('.bam'):
           return
        if not os.path.exists(filename):
           return
        return pysam.AlignmentFile(filename, "rb")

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

    def filter_bam_for_casal(self):
        """
        Filter a BAM file for reads containing mutations at paired locations (CASAL).
        """
        filename = self.Args[0]
        hotspot_pairs = self.Args[1]
        filtered_file = filename.replace('.realigned.bam','.filtered_realigned.bam')

        input_bam = pysam.AlignmentFile(filename, "rb")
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

        #print "\nTotal reads: {}\nTrue positives: {}\nFalse positives: {}".format(total_reads, true_positives, false_positives)
        return filtered_file, false_positive_percent


