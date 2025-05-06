import os
import re
import sys
import json
import time
from collections import OrderedDict
import sqlite3
import psycopg2
import numpy
import pandas

class DBs(object):

    def __init__(self, runParameters, Panel):
        self.runParameters = runParameters
        self.Panel =  Panel
        dfPanel = self.runParameters['local_db']['params_panels']
        self.TestsOrd = eval(dfPanel.loc[dfPanel['panel'] == self.Panel]['tests_ordered'].values[0])

    def get_specific_table(self,tabname):
        try:
            key = 'specific_table'
            self.runParameters[key] = {}
            cmd = """SELECT table_name FROM information_schema.tables WHERE table_schema = '%s'"""%self.runParameters['db_schema']
            self.runParameters['db_cur'].execute(cmd)
            Tables = [tabname]
            self.runParameters['db_table_columns'] = {}
            for tbl in Tables:
                cmd = "select * from %s.%s;"%(self.runParameters['db_schema'],tbl)
                self.runParameters[key][tbl] = pandas.read_sql_query(cmd, self.runParameters['db_conn'])
            return self.runParameters[key][tbl]
        except:
            return 

    def update_delete_entry(self):
        if not self.runParameters['db_flag']:
            return
        for tbl in self.runParameters['local_db'].keys():
            if ('mstl' in tbl) or (tbl in ['run_qc','report','version']):
                continue
            if not 'sequencer_name' in list(self.runParameters['local_db'][tbl].columns):
                continue
            for tp in ['dna','rna']:
                 df = self.runParameters['metadata'][tp].reset_index()
                 if not 'tests_ordered' in list(df.columns):
                     continue
                 df = df.loc[df['tests_ordered'].isin(self.TestsOrd)]
                 if len(df)==0:
                     continue
                 Dic = {'sequencer_name': self.runParameters['start']['sequencer_name'],
                        'run_number': self.runParameters['start']['run_number']}
                 if tp == 'dna':
                     if 'fusion' in tbl.lower():
                         continue
                     df['barcode_and_tests_ordered'] = df['barcode'].astype(str)+':'+df['tests_ordered']
                     BrcTests = list(set(df['barcode_and_tests_ordered']))
                     for BrcTest in BrcTests:
                         barcode,tests_ordered = BrcTest.split(':')
                         barcode = int(barcode)
                         Dic['barcode'], Dic['tests_ordered'] = barcode, tests_ordered
                         WhereClause=[]
                         prm_keys = list(Dic.keys())
                         for x in prm_keys:
                             y = Dic[x]
                             mystr = '''"%s" = '%s' '''%(x,y)
                             WhereClause.append(mystr)
                         Flag = DeleteEntry(self.runParameters, tbl, WhereClause)
                         if not Flag:
                             self.runParameters['db_flag'] = Flag
                             return
                 else:
                     if not 'fusion' in tbl.lower():
                         continue
                     df['rna_barcode_and_tests_ordered'] = df['rna_barcode'].astype(str)+':'+df['tests_ordered']
                     rnaBrcTests = list(set(df['rna_barcode_and_tests_ordered']))
                     for rnaBrcTest in rnaBrcTests:
                         rna_barcode,tests_ordered = rnaBrcTest.split(':')
                         rna_barcode = int(rna_barcode)
                         Dic['rna_barcode'], Dic['tests_ordered'] = rna_barcode, tests_ordered
                         WhereClause=[]
                         prm_keys = list(Dic.keys())
                         for x in prm_keys:
                             y = Dic[x]
                             mystr = '''"%s" = '%s' '''%(x,y)
                             WhereClause.append(mystr)
                         Flag = DeleteEntry(self.runParameters,tbl, WhereClause)
                         if not Flag:
                             self.runParameters['db_flag'] = Flag
                             return

    def update_insert_entry(self):
        if not self.runParameters['db_flag']:
            return
        for tbl in self.runParameters['local_db'].keys():
            if ('mstl' in tbl):
                continue
            Columns = list(self.runParameters['local_db'][tbl].columns)
            if not 'sequencer_name' in Columns:
                continue
            tblType = 'rna' if 'fusion' in tbl else 'dna'
            sequencer_name = self.runParameters['runid'].split('-')[0]+'-'+self.runParameters['runid'].split('-')[1]
            run_number = self.runParameters['runid'].split('-')[2]
            Dic = {'sequencer_name': sequencer_name,
                   'run_number': run_number}
            if tblType == 'dna':
                if 'fusion' in tbl.lower():
                    continue
                for Brc in self.runParameters['barcodes']['dna']:
                    Dic['tests_ordered'] = self.runParameters['barcodes'][tblType][Brc]['tests_ordered']
                    Dic['barcode'] = Brc
                    Flag = InsertEntry(self.runParameters, tbl, self.Panel, Dic)
                    if not Flag:
                        self.runParameters['db_flag'] = Flag
                        return
            else:
                if not 'fusion' in tbl.lower():
                    continue
                for rnaBrc in self.runParameters['barcodes']['rna']:
                    Dic['tests_ordered'] = self.runParameters['barcodes'][tblType][rnaBrc]['tests_ordered']
                    Dic['rna_barcode'] = rnaBrc
                    Flag = InsertEntry(self.runParameters, tbl, self.Panel, Dic)
                    if not Flag:
                        self.runParameters['db_flag'] = Flag
                        return


def DeleteEntry(runParameters, table, WhereClause):
     try:
        Query = "DELETE FROM %s.%s WHERE " % (runParameters['db_schema'], table)
        cmd = Query + " AND ".join(WhereClause) + ";"
        runParameters['db_conn'].cursor().execute(cmd)
     except:
        runParameters['db_conn'].rollback()
        return False
     return True


def getdefault(runParameters,table):
    cmd = """SELECT column_name,column_default from information_schema.columns WHERE table_name = '%s' and table_schema='%s'""" %(table,runParameters['db_schema'])
    df = pandas.read_sql_query(cmd,runParameters['db_conn'])
    table_defautl = {}
    clms = list(df['column_name'])
    for c in clms:
        v = df.loc[df['column_name']==c]['column_default'].values[0]
        if v == None:
            w = 'NULL'
        else:
            w = v.strip().split('::')
            if 'integer' in w:
                ww = int(w[0].replace("'",''))
            elif ('float' in w) or ('real' in w):
                ww = float(w[0].replace("'",''))
            else:
                ww = w[0]
            w = str(ww)
        c = '"'+c+'"'
        table_defautl[c] = w
    table_columns = list(table_defautl.keys())
    return table_columns, table_defautl

def getcolname(Args):
    conn,table = Args['conn'],Args['table']
    cmd = '''select * from INFORMATION_SCHEMA.COLUMNS where table_name = '%s' and table_schema = '%s' order by ordinal_position '''%(table,Args['schema'])
    df = pandas.read_sql_query(cmd, conn)
    df = df.to_dict('records')
    table_columns = ["\"" + row["column_name"] + "\"" for row in df]
    return table_columns

def convert_df_columns(df):
    clms = ['"' + c + '"' for c in list(df.columns)]
    df.columns = clms
    return df, clms

def filterdf(df,Dic,table):
    clms = list(df.columns)
    if 'run_id' in clms:
        if not 'sequencer_name' in clms:
            df['sequencer_name'] = df['run_id'].apply(lambda x:'-'.join(x.split('-')[:-1]))
        if not 'run_number' in clms:
            df['run_number'] = df['run_id'].apply(lambda x:int(x.split('-')[-1]))
        df = df.drop(columns=['run_id'])
    for c in list(Dic.keys()):
        try:
           if c in ['barcode','rna_barcode','run_number']:
               df = df.loc[df[c].astype(int)==int(Dic[c])]
           else:
               df = df.loc[df[c]==Dic[c]]
        except:
           pass
    return df

def InsertEntry(runParameters, table, Panel, Dic):
    try:
        df = runParameters[Panel][table]
    except:
        return True
    df = df.reset_index()
    df = filterdf(df, Dic,table)
    if len(df)==0:
        return True
    table_columns, table_defautl = getdefault(runParameters,table)
    df,clms = convert_df_columns(df)
    table_andin_df = list(set(table_columns).intersection(set(clms)))
    for ID, row in df.iterrows():
        values = ["'"+str(row[c])+"'" if str(row[c])!='' else table_defautl[c] for c in table_andin_df]
        cmd = '''INSERT INTO %s.%s (%s) VALUES (%s) ''' % (runParameters['db_schema'],table,', '.join(table_andin_df), ', '.join(values))
        try:
            runParameters['db_conn'].cursor().execute(cmd)
        except:
            print 'Failed table %s transfer to db'%table
            runParameters['db_conn'].rollback()
            return False
    print 'writing to db, table .... : ', table
    return True                            
    
   
