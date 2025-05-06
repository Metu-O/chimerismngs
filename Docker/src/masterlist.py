import os
import re
import sqlite3
import numpy
import pandas

class MasterList(object):
    def __init__(self, runParameters):
        self.runParameters = runParameters

    def initialize(self):
        self.runParameters['panels'] = []
        self.dfPanel = self.runParameters['local_db']['params_panels']
        self.okTestsOrdered = []
        
    def getTestsOrdered(self):
        TestsOrd = []
        for panel in list(self.dfPanel['panel']):
            TestsOrd += eval(self.dfPanel.loc[self.dfPanel['panel'] == panel]['tests_ordered'].values[0])
        self.okTestsOrdered = TestsOrd

    def query(self):
        key = 'metadata'
        self.runParameters[key] = {}
        tables = ['mstl_sequencer','mstl_control_sequencer', 'mstl_rnd']
        Data = {'dna':[]}
        Columns = {'dna': []}
        for tbl in tables:
            qr = self.runParameters['db_schema'] + '.' + tbl
            cmd = "select distinct * from %s;"%(qr)

            df = pandas.read_sql_query(cmd, self.runParameters['db_conn'])
            _, i = numpy.unique(df.columns, return_index=True)
            df = df.iloc[:, i]
            df['run_id'] = df['sequencer_name'] + '-' + df['run_number'].astype(str)
            df = df.loc[df['run_id']==self.runParameters['runid']]
            if self.runParameters.get('include'):
                df = df.loc[(df['run_id'] == self.runParameters['runid']) & (df['barcode'].isin(self.runParameters['include']))] 
            if not 'tests_ordered' in list(df.columns):
                df['tests_ordered'] = df['panel']
            
            df = df.loc[df['tests_ordered'].isin(self.okTestsOrdered)]
            if not 'order_id' in list(df.columns):
                df['sample_type'] = numpy.repeat('Control',len(df))
            else:
                if not 'sample_type' in list(df.columns):
                    df['sample_type'] = df['order_id'].apply(lambda x: 'clinical_control' if 'control' in x else 'clinical')
                else:
                    df['sample_type'] = df['sample_type'].apply(lambda x:'rnd'+x)
            df_dna = df.loc[~df['barcode'].isin(['nan', 'None', '', numpy.nan])]
            df_dna = df_dna.loc[df_dna['barcode']!=-1]
            if not "microdissection" in df_dna.columns:
                df_dna["microdissection"] = numpy.repeat('',len(df_dna))
            
            Data['dna'].append(df_dna)
            
            Columns['dna'] += list(df_dna.columns)
           
        self.runParameters[key] = {'dna':[]}
        Columns['dna'] = list(set(Columns['dna']))
        
        for tp in ['dna']:
            for df in Data[tp]:
                for ID,row in df.iterrows():
                    self.runParameters[key][tp] += [[row[x] if x in row.keys() else '' for x in Columns[tp]]]
            Index = 'barcode' 
            self.runParameters[key][tp] = pandas.DataFrame(self.runParameters[key][tp], columns=Columns[tp]).set_index(Index)
        
    def barcodeInfo(self):
        if not 'run_barcodes' in self.runParameters.keys():
            self.runParameters['run_barcodes'] = {}
        for k in ['dna']:
            try:
                dfMeta = self.runParameters['metadata'][k]
            except:
                continue
            for Brc,row in dfMeta.iterrows():
                Panel = ''
                try:
                    OrderID = row['order_id']
                except:
                    OrderID = ''
                try:
                    SpecimenID = row['specimen_id']
                except:
                    SpecimenID = ''
                try:
                    SampleType = str(row['sample_type']).lower()
                except:
                    SampleType = ''
                try:
                    if not row['control_version']:
                        ControlLabel = 'noControl'
                    else:
                        ControlLabel = '_'.join(row['control_version'].split('_')[:-1])
                except:
                    ControlLabel = 'noControl'
                try:
                    TestsOrd = row['tests_ordered']
                    Panel = [x for x in list(self.dfPanel['panel'].values) if
                             TestsOrd in eval(self.dfPanel.loc[self.dfPanel['panel'] == x]['tests_ordered'].values[0])][0]
                except:
                    Panel = row['panel']
                    TestsOrd = Panel
                try:
                    tumorPercentage = row['tumor_percentage']
                except:
                    tumorPercentage = ''
                if Panel == '':
                    print 'Warning: No panel is found for %s Barcode %s' % (k, str(Brc))
                    continue
                BrcType  = self.dfPanel.loc[self.dfPanel['panel']==Panel]['barcode_type'].values[0]
                Flag = self.get_TargetRegion_Hotspots(Brc, k, Panel)
                if not Flag:
                    continue
                self.runParameters['run_barcodes'][Panel][k][Brc]['tests_ordered'] = TestsOrd
                self.runParameters['run_barcodes'][Panel][k][Brc]['order_id'] = OrderID
                self.runParameters['run_barcodes'][Panel][k][Brc]['barcode_type'] = BrcType
                self.runParameters['run_barcodes'][Panel][k][Brc]['sample_type'] = SampleType
                self.runParameters['run_barcodes'][Panel][k][Brc]['specimen_id'] = SpecimenID
                self.runParameters['run_barcodes'][Panel][k][Brc]['control_label'] = ControlLabel
                self.runParameters['run_barcodes'][Panel][k][Brc]['tumor_percentage'] = tumorPercentage
                self.runParameters['panels'].append(Panel)

    def get_TargetRegion_Hotspots(self,Brc,dna,Panel):
        try:
            dfp = self.dfPanel.loc[self.dfPanel['panel'] == Panel]
            targetregionBed = dfp['targetregion'].values[0]
            if targetregionBed in ['','None',None]:
               if not Panel in self.runParameters['run_barcodes'].keys():
                   self.runParameters['run_barcodes'][Panel] = {}
               if not dna in self.runParameters['run_barcodes'][Panel].keys():
                   self.runParameters['run_barcodes'][Panel][dna] = {}
               if not Brc in self.runParameters['run_barcodes'][Panel][dna].keys():
                   self.runParameters['run_barcodes'][Panel][dna][Brc] = {}
               return True
            else:
                targetregionBed = os.path.join(self.runParameters['file']['targetregion'])
                if not os.path.exists(targetregionBed):
                    return False
            hotspotsBed = dfp['hotspot'].values[0]
            hotspotsVCF = os.path.join(self.runParameters['file']['hotspots'])
            if not os.path.exists(hotspotsVCF):
                return False
            if not Panel in self.runParameters['run_barcodes'].keys():
                self.runParameters['run_barcodes'][Panel] = {}
            if not dna in self.runParameters['run_barcodes'][Panel].keys():
                self.runParameters['run_barcodes'][Panel][dna] = {}
            if not Brc in self.runParameters['run_barcodes'][Panel][dna].keys():
                self.runParameters['run_barcodes'][Panel][dna][Brc] = {}
            self.runParameters['run_barcodes'][Panel][dna][Brc]['targetregion'] = targetregionBed
            self.runParameters['run_barcodes'][Panel][dna][Brc]['hotspots'] = hotspotsVCF
        except:
            return False
        return True


    def Run(self):
        self.initialize()
        self.getTestsOrdered()
        self.query()
        self.barcodeInfo()
        self.runParameters['panels'] = list(set(self.runParameters['panels']))
        if self.runParameters['metadata']['dna'].empty:
            self.runParameters['exit_flag'] = False
            print '!!! exited in masterlist !!!'
            return
        print 'Panels in this run: ', self.runParameters['panels']
        print
        print '###############################################'
        for Panel in self.runParameters['run_barcodes'].keys():
            for k in ['dna']:
                if not k in self.runParameters['run_barcodes'][Panel].keys():
                    continue
                for Brc in self.runParameters['run_barcodes'][Panel][k].keys():
                    if not 'sample_type' in self.runParameters['run_barcodes'][Panel][k][Brc].keys():
                         continue
                    else:
                       if 'cap' in self.runParameters['run_barcodes'][Panel][k][Brc]['sample_type'].lower():
                           del self.runParameters['run_barcodes'][Panel][k][Brc]
                           continue
                    print k.upper()+' barcodes : ',Brc, Panel
        print '###############################################'
        print

