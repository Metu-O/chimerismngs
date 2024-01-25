__author__ = "David Alouani, david.j.alouani@gmail.com"
__date__ = "January 01, 2017 10:00:00 AM"

import os
import subprocess
import re
import csv

class Filesmodule(object):
    def __init__(self, Args):
        self.Args = Args

    def isEmpty(self):
        fileName = self.Args[0]
        if os.stat(fileName).st_size == 0:
            return True
        return False

    def remove(self):
        files = self.Args
        for fl in files:
            try:
                cmd = '''rm -fr %s''' %(fl)
                subprocess.call(cmd, shell=True)
            except:
                pass

    def move(self):
        filename, destination = self.Args
        try:
           cmd = '''mv %s %s/''' %(filename, destination)
           subprocess.call(cmd, shell=True)
        except:
            pass

    def copy(self):
        filename, destination = self.Args
        try:
            cmd = '''cp %s %s/''' %(filename, destination)
            subprocess.call(cmd, shell=True)
        except:
            pass

    def rename(self):
        fileName, outfileName = self.Args
        try:
           cmd = '''mv %s %s''' %(fileName, outfileName)
           subprocess.call(cmd, shell=True)
        except:
            pass

    def copyTextToFile(self):
        Text, fileName, Option = self.Args
        if Option == 'append':
            try:
                cmd = '''echo %s >> %s''' % (Text, fileName)
                subprocess.call(cmd, shell=True)
            except:
                pass
        else:
            try:
                cmd = '''echo %s > %s''' % (Text, fileName)
                subprocess.call(cmd, shell=True)
            except:
                pass

    def gUnzip(self):
        fileName = self.Args[0]
        try:
           cmd = '''gunzip %s''' %(fileName)
           subprocess.call(cmd, shell=True)
        except:
            pass

    def Unzip(self):
        fileName,folderName = self.Args
        try:
           cmd = '''unzip -u -j %s -d %s''' %(fileName, folderName)
           subprocess.call(cmd, shell=True)
        except:
            pass

    def bgZip(self):
        fileName = self.Args[0]
        try:
            cmd = '''bgzip %s''' %(fileName)
            subprocess.call(cmd, shell=True)
        except:
            pass

    def Tabix(self):
        fileName = self.Args[0]
        if fileName.endswith('.gz'):
            cmd = '''tabix -f %s'''%fileName
        else:
            cmd = '''tabix -f %s'''%fileName+'.gz'
        try:
           subprocess.call(cmd, shell=True)
        except:
            pass

    def nblines(self):
        fileName = self.Args[0]
        cmd = '''wc -l %s''' %(fileName)
        try:
            return int([x.split('\t') for x in subprocess.check_output(cmd, shell=True).split('\n') if x.strip() != ''][0][0].split(' ')[0])
        except:
            return 0

    def tsv_to_vcf(self):
        filename, INFO, db = self.Args
        Strgs = ['"##INFO=<ID='+x+',Number=.,Type=,Description=>"' for x in INFO[::-1]]\
                +['"##ID=<Description="Variation ID">"','"##reference=GRCh37"',
                  '"##source="%s'%db,'"##fileDate=2020-06-02"','"##fileformat=VCFv4.1"']
        tmp = filename.replace('.vcf', '.tmp.vcf')
        for s in Strgs:
            cmd = '''echo %s > %s;cat %s>>%s''' %(s,tmp,filename,tmp)
            subprocess.call(cmd,shell=True)
            self.Args = [tmp,filename]
            self.rename()
        cmd = '''cat %s | awk '$1 ~ /^#/ {print $0;next} {print $0 | "sort -k1,1 -k2,2n"}' > %s'''%(filename,filename.replace('.vcf','.srt.vcf'))
        subprocess.call(cmd, shell=True)

        self.Args = [filename.replace('.vcf', '.srt.vcf'),filename]
        self.rename()

        cmd = '''bgzip -c %s > %s''' % (filename,filename+'.gz')
        subprocess.call(cmd, shell=True)
        filename = filename+'.gz'
        cmd = '''tabix -f %s''' % (filename)
        subprocess.call(cmd, shell=True)

    def removeInvisibleCharacters(self):
        filename = self.Args[0]
        cmd = """sed -e 's/\r//g' %s > %s""" % (filename, filename + '.tmp')
        subprocess.call(cmd, shell=True)
        self.Args = [filename + '.tmp', filename]
        self.rename()

    def extractVCFinfo(self):
        ID, INFO, Dic = self.Args
        INFO = INFO.split(';')
        if ID in Dic.keys():
            ID = Dic[ID]
        data = [y.split(ID + '=')[1] for y in INFO if y.startswith(ID + '=')]
        if not data:
            return ''
        return data[0]

    def getFirstVCFline(self):
        filename = self.Args[0]
        cmd = '''head -n 1000 %s|grep -n "##"''' % filename
        try:
            line = [int(x.split(':##')[0]) for x in subprocess.check_output(cmd, shell=True).split('\n') if x.strip() != ''][-1]
        except:
            line = -1
        return line

     
    def output_to_csv(self, results, columns):
        """Output results to a CSV file.
        Args:
            results (dict): The results data.
            columns (list): List of column names.
        """
        filename = self.Args[0]
        with open(filename, 'wb') as csvfile: 
            writer = csv.writer(csvfile)
            # Write the headers
            writer.writerow(columns)
            # Write the rows dynamically
            for key, data in results.items():
                row = [data.get(column, '') for column in columns]
                writer.writerow([key] + row)


