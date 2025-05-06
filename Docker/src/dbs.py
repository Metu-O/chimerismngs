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

class Dbs(object):

    def __init__(self, runParameters):
        self.runParameters = runParameters
        #self.Panel =  Panel
        #dfPanel = self.runParameters['local_db']['params_panels']
        #self.TestsOrd = eval(dfPanel.loc[dfPanel['panel'] == self.Panel]['tests_ordered'].values[0])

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
        for tbl in self.runParameters['local_db'].keys():
            if ('mstl' in tbl) or (tbl in ['run_qc','report']):
                continue
            if not 'sequencer_name' in list(self.runParameters['local_db'][tbl].columns):
                continue
            for tp in ['dna']:
                 df = self.runParameters['metadata'][tp].reset_index()
                 if not 'tests_ordered' in list(df.columns):
                     continue
                 Dic = {'sequencer_name': self.runParameters['sequencer_name'],
                        'run_number': self.runParameters['run_number']}
                 if tp == 'dna':
                     df['barcode_and_tests_ordered'] = df['barcode'].astype(str)+':'+df['tests_ordered']
                     BrcTests = list(set(df['barcode_and_tests_ordered']))
                     for BrcTest in BrcTests:
                        barcode,tests_ordered = BrcTest.split(':')
                        barcode = int(barcode)
                        if tbl in ['informative_alleles','full_markers']:
                            Dic['barcode'] = barcode
                        else:
                            Dic['barcode'], Dic['tests_ordered'] = barcode, tests_ordered

                         # **Check if this barcode has already been reported**
                        report_check = self.runParameters['local_db']['report']
                        exists_in_report = not report_check[
                            (report_check['sequencer_name'] == Dic['sequencer_name']) &
                            (report_check['run_number'] == int(Dic['run_number'])) &
                            (report_check['barcode'] == int(Dic['barcode']))
                        ].empty

                        if exists_in_report:
                            print("Skipping deletion: {} has already been reported.".format(Dic))
                            continue  

                        WhereClause=[]
                        prm_keys = list(Dic.keys())
                        for x in prm_keys:
                            y = Dic[x]
                            mystr = '''"%s" = '%s' '''%(x,y)
                            WhereClause.append(mystr)
                        Flag = DeleteEntry(self.runParameters, tbl, WhereClause)
                        self.runParameters['db_conn'].commit()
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
            tblType = 'dna'
            sequencer_name = self.runParameters['runid'].split('-')[0]+'-'+self.runParameters['runid'].split('-')[1]
            run_number = self.runParameters['runid'].split('-')[2]
            Dic = {'sequencer_name': sequencer_name,
                   'run_number': run_number}
            if tblType == 'dna':
                for Brc in self.runParameters['barcodes']['dna']:
                    Dic['tests_ordered'] = self.runParameters['barcodes'][tblType][Brc]['tests_ordered']
                    Dic['barcode'] = Brc
                    Flag = InsertEntry(self.runParameters, tbl, self.Panel, Dic)
                    self.runParameters['db_conn'].commit()
                    if not Flag:
                        self.runParameters['db_flag'] = Flag
                        return

    def run(self):
        self.update_delete_entry()
                        


def DeleteEntry(runParameters, table, WhereClause):
     try:
        Query = "DELETE FROM %s.%s WHERE " % (runParameters['db_schema'], table)
        cmd = Query + " AND ".join(WhereClause) + ";"
        runParameters['db_conn'].cursor().execute(cmd)
     except Exception as error:
        runParameters['db_conn'].rollback()
        print
        print 'Error :'
        print 'Class/Function: DBs/update_insert_entry'
        print 'Could not delete data from database table (%s)'%(table)
        print 'Error message : ',error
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
           if c in ['barcode','run_number']:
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
    
   

