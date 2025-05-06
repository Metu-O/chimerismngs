__author__ = "David Alouani, david.j.alouani@gmail.com"
__date__ = "January 01, 2017 10:00:00 AM"

import os
import re
import sys
import json
from time import strftime
import pandas
import numpy
import generatereport

class Report(object):
    def __init__(self, runParameters):
        self.runParameters = runParameters

    def initialize(self):
        self.runParameters['reported_variants'] = []
        if self.runParameters['run_type'] == 'clinical':
            self.report_extension = '.txt'
        else:
            self.report_extension = '_'+self.runParameters['run_type']+'.txt'

    def checkQC(self):
        self.runParameters['run_id'] = self.runParameters['report']['sequencer_name']
        self.runParameters['run_id'] += '-' + str(self.runParameters['report']['run_number'])
        self.runParameters['timestamp']  = self.runParameters['run_id']
        self.runParameters['timestamp'] += '_Brc_' + str(self.runParameters['report']['barcode'])
        self.runParameters['timestamp'] += '_'+self.runParameters['report']['metadata']['tests_ordered']
        dnaQC = self.runParameters['report']['qc_metric']['DNA'].lower()
        if dnaQC == 'fail':
            self.runParameters['exit_flag'] = False

    def metaFunc(self,k):
        Flag,val = True,''
        dfMeta = self.runParameters['report']
        try:
            val = dfMeta[k]
        except:
            dfMeta = dfMeta['metadata']
            try:
               val = dfMeta[k]
               if (val == '') or (val == 'None'):
                   Flag = False
            except:
               Flag = False
        return Flag,val

    def getReportfile(self):
        self.runParameters['report_file'] = 'report_'
        features = [['tests_ordered', 'panel'], ['order_id', 'specimen_id'], ['barcode', 'rna_barcode']]
        for k1, k2 in features:
            Flag1, val = self.metaFunc(k1)
            Flag2 = True
            Strg1 = '' if k1 != 'barcode' else 'Brc_'
            Strg2 = '' if k2 != 'rna_barcode' else 'rnaBrc_'
            if not Flag1:
                Flag2, val = self.metaFunc(k2)
            else:
                self.runParameters['report_file'] += Strg1 + str(val) + '_'
            if Flag2 and (not Flag1):
                self.runParameters['report_file'] += Strg2 + str(val) + '_'
        self.runParameters['report_file'] += self.runParameters['run_id'] + self.report_extension
        self.runParameters['report_file'] = os.path.join('/media/external/Reports',
                                                          self.runParameters['report_file'])

    def run(self):
        try:
            self.initialize()
            self.checkQC()
            self.getReportfile()
            generatereport.GenerateReport(self.runParameters).run()

        except:
            self.runParameters['exit_flag'] = False
            print 'Failed in report ...'
        return self.runParameters