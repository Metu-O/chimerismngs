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




