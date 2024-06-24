import os
import re
import numpy
import pandas
import subprocess
import server
import foldersmodule
import filesmodule
import bamsmodule

class sshFiles(object):
    def __init__(self,runParameters):
        self.runParameters = runParameters
        self.Option = 'sequencer'
        self.runParameters['server'] = {}

    def initialize(self):
        df = self.runParameters['local_db']['mstl_servers']
        filtered_df = df[df['machine'] == self.runParameters['runid'].split('-')[0]+'-'+self.runParameters['runid'].split('-')[1]]
        self.main_bam_folder = os.path.join(filtered_df['target_folder'].iloc[0], self.runParameters['server']['run'])

    def getBams(self):
        self.BamFiles = []
        iterations = [1,2]
        folder = self.main_bam_folder
        List = server.Server(self.runParameters,self.Option,[folder]).getList() 
        barcodes =  [key for category in self.runParameters['run_barcodes'].values() for sample_type in category.values() for key in sample_type.keys()]
        for fl in List:
            filename = os.path.join(folder, fl)
            if (not fl.endswith('_rawlib.bam')):
                continue
            else:
                if not fl.startswith('IonXpress_'):
                    continue
            if 'IonXpress' in fl:
                Brc = int(re.findall('(\d+)', fl)[0])
            else:
                try:
                    Brc = int(fl.split('_')[1])
                except:
                    continue
            if Brc in barcodes:
                self.BamFiles.append(filename)
        if self.BamFiles:
            foldersmodule.Foldersmodule([os.path.join(self.runParameters['folder']['input'],self.runParameters['runid']), False]).create()

    def copy_filefromsequencer(self):
        if not self.BamFiles:
            return
        print 'Copying files from server ...'
        for fl in self.BamFiles:
            print '.... copy :',fl
            server.Server(self.runParameters,self.Option,[os.path.join(self.runParameters['folder']['input'],self.runParameters['runid']),fl]).Copy()
            if not fl in self.BamFiles:
                continue
            bamsmodule.Bamsmodule([os.path.join(self.runParameters['folder']['input'],self.runParameters['runid'],fl)]).indexing()

    def Run(self):
        server.Server(self.runParameters, 'sequencer', []).locateRun()
        self.initialize()
        self.getBams()
        self.copy_filefromsequencer()
    
