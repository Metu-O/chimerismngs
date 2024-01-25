__author__ = "David Alouani, david.j.alouani@gmail.com"
__date__ = "November 28, 2023"

import os
import re
import time
import subprocess
import multiProcess

class Realignment(object):
    def __init__(self, runParameters):
        self.runParameters = runParameters
        self.runParameters['bams'] = {}
        self.Cores = int(self.runParameters['cores']['total']/self.runParameters['cores']['alignment'])
        self.Options = '-o 2 -i bam -u -q 50000 --prefix-exclude 5 -Y -J 25 --end-repair 15 --do-repeat-clip --context stage1 map4'

    def find_bam(self,folderName,include,exclude):
        Output = [] 
        if not os.path.exists(folderName):
            return Output
        try:
            StrgArr = subprocess.check_output('''cd %s; ls'''%folderName,shell=True).split('\n')
            Output = [x for x in StrgArr if (x!='')]
            if include:
                Output = [x for x in Output if (len([y for y in include if y in x]) == len(include))]
            if exclude:
                Output = [x for x in Output  if (len([y for y in exclude if y in x])==0)]
        except:
            pass
        return Output

    def realign(self, Brc, ReturnedData):
        try:
            sBrc = str(Brc).zfill(3)
            Strg = 'IonXpress_'+sBrc
            in_bam_dir = os.path.join(self.runParameters['folder']['input'],self.runParameters['runid'])
            
            in_bam = self.find_bam(in_bam_dir,[Strg,'.bam',],['.bai']) 
            if not in_bam:
                return ReturnedData
            in_bam = in_bam[0]   
            ou_bam_dir = os.path.join(self.runParameters['folder']['output'],self.runParameters['runid'])
            ou_bam_dir = os.path.join(ou_bam_dir,'bam/'+str(Brc))
            subprocess.call('''mkdir -p %s'''%ou_bam_dir,shell=True)

            if in_bam != 'IonXpress_'+sBrc+'_rawlib.bam':
                ou_bam = os.path.join(ou_bam_dir,Strg+'_rawlib.realigned.bam')
            else:    
                ou_bam = os.path.join(ou_bam_dir,in_bam.replace('.bam', '.realigned.bam'))
            in_bam = os.path.join(in_bam_dir,in_bam)

            log_file = ou_bam.replace('.bam','.1.log')
            cmd = '''%s mapall -f %s -n %s -r %s %s > %s 2>>%s''' %(self.runParameters['ts']['aligner'],
                                                                    self.runParameters['file']['genome'],
                                                                    str(self.runParameters['cores']['alignment']),
                                                                    in_bam,
                                                                    self.Options,
                                                                    ou_bam,
                                                                    log_file)
            subprocess.call(cmd, shell=True)
            if not os.path.exists(ou_bam):
                return ReturnedData
            tmpfile = ou_bam.replace('.bam','.bam.tmp')
            subprocess.call('''samtools sort %s -o %s'''%(ou_bam,tmpfile), shell=True)
            subprocess.call('''mv %s %s'''%(tmpfile,ou_bam), shell=True)               
            subprocess.call('''samtools index %s''' %ou_bam, shell=True)
            ReturnedData[Brc] = ou_bam 
        except:
            pass
        return ReturnedData

    def gather(self,temporary_data):
       self.runParameters['bams'] = {Brc:temporary_data['returned_data'][Brc] for Brc in temporary_data['returned_data'].keys()}

    def run(self):
        temporary_data = {'function':self.realign,
                          'arguments':self.runParameters['barcodes'],
                          'nb_cores':self.Cores}
        temporary_data = multiProcess.MultiProcess(temporary_data).run()
        self.gather(temporary_data)

