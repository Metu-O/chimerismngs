__author__ = "David Alouani, david.j.alouani@gmail.com"
__date__ = "November 28, 2023"

from ConfigParser import ConfigParser
import dbs
import json
import os
import pandas as pd
import psycopg2
import re
import subprocess
import time

class Configuration(object):
    def __init__(self,runParameters):
        self.runParameters  = runParameters

    def localdb(self):
        try:
            key = 'local_db'
            self.runParameters[key] = {}
            cmd = """SELECT table_name FROM information_schema.tables WHERE table_schema = '%s'"""%self.runParameters['db_schema']
            self.runParameters['db_cur'].execute(cmd)
            Tables = [x[0] for x in self.runParameters['db_cur'].fetchall()]
            self.runParameters['db_table_columns'] = {}
            for tbl in Tables:
                cmd = "select * from %s.%s;"%(self.runParameters['db_schema'],tbl)
                self.runParameters[key][tbl] =pd.read_sql_query(cmd, self.runParameters['db_conn'])
                Args = {'conn':self.runParameters['db_conn'],'schema':self.runParameters['db_schema'],'table':tbl}
                self.runParameters['db_table_columns'][tbl] = dbs.getcolname(Args)
            return True
        except:
            return False

    def postgres_db(self):
        try:
            parser = ConfigParser()
            filename = '/media/config/database.ini'
            parser.read(filename)
            prs = {'main_db':{},'users_db':{}}
            if parser.has_section(self.runParameters['db_schema']):
                for db in ['main_db','users_db']:
                    params = parser.items(self.runParameters['db_schema'])
                    params.append(('database', self.runParameters[db]))
                    for param in params:
                        prs[db][param[0]] = param[1]
            else:
                raise Exception('Section {0} not found in the {1} file'.format(self.runParameters['db_schema'], filename))
            for db in ['main_db', 'users_db']:
                con_strg = 'db_conn'
                cur_strg = 'db_cur'
                if db != 'main_db':
                    con_strg = 'usr_'+con_strg
                    cur_strg = 'usr_'+cur_strg
                self.runParameters[con_strg] = psycopg2.connect(**prs[db])
                self.runParameters[cur_strg] = self.runParameters['db_conn'].cursor()
            return True
        except:
            return False

    def run(self):
        input_data = self.runParameters.get('report', {})
        for key, value in input_data.items():
            self.runParameters[key] = value

        self.runParameters['db_schema'] = self.runParameters.get('run_type', '')
        self.postgres_db()
        self.localdb()