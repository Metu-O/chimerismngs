from configparser import ConfigParser
import dbs
import json
import os
import pandas as pd
import psycopg2
import re
import subprocess
import sshfiles
import time
import masterlist

class Configuration(object):
    def __init__(self,runParameters):
        self.runParameters  = runParameters

    def bed_to_vcf(self):
        ouVCF = self.runParameters['file']['hotspots'].replace('.bed', '.vcf')
        if os.path.exists(ouVCF):
            self.runParameters['file']['hotspots'] = ouVCF
            return False
        try:
            ouBed = self.runParameters['file']['hotspots'].replace('.bed', '.left.bed')
            cmd = '''%s prepare_hotspots --input-bed %s\
                --reference %s --left-alignment on\
                --allow-block-substitutions on\
                --output-bed %s\
                --output-vcf %s\
                --unmerged-bed %s'''%(self.runParameters['ts']['bed_to_vcf'],
                                      self.runParameters['file']['hotspots'],
                                      self.runParameters['file']['genome'],
                                      ouBed,
                                      ouVCF,
                                      self.runParameters['file']['targetregion'])
            FNULL = open(os.devnull, 'w')
            subprocess.call(cmd, shell=True, stdout=FNULL, stderr=subprocess.STDOUT)
            self.runParameters['file']['hotspots'] = ouVCF
            return True
        except:
            return False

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

    def getMeta(self):
        try:
            masterlist.MasterList(self.runParameters).Run()
            rerun = self.runParameters.get("rerun", "")
            if rerun and not pd.isna(rerun) and rerun != "":
                return True
            else:
                sshfiles.sshFiles(self.runParameters).Run()
                return True
        except:
            return False

    def getBams(self):
        in_bam_dir = os.path.join(self.runParameters['folder']['input'], self.runParameters['runid'])
        barcodes = self.runParameters['metadata']['dna'].index.tolist() 
        bam_dict = {}

        if not os.path.exists(in_bam_dir):
            print("Input BAM directory does not exist: {}".format(in_bam_dir))
            return bam_dict

        if self.runParameters.get('include'):
            barcodes = [Brc for Brc in barcodes if Brc in self.runParameters['include']]

        try:
            for Brc in barcodes:
                sBrc = str(Brc).zfill(3)
                Strg = 'IonXpress_' + sBrc
                bam_files = [
                    f for f in os.listdir(in_bam_dir)
                    if Strg in f]
                if bam_files:
                    bam_dict[Brc] = os.path.join(in_bam_dir, bam_files[0])
                else:
                    print("No BAM file found for barcode: {}".format(Brc))

        except Exception as e:
            print("Error while fetching BAM files: {}".format(e))
            return False
        self.runParameters['bam_files'] = bam_dict
        return True
            
    def run(self):
        
        runinfofile = '/media/data/runinfo.json'
        with open(runinfofile, 'r') as f:
            data = json.load(f)
        input_data = pd.DataFrame([data])
        for index, row in input_data.iterrows():
            for col in input_data.columns:
                self.runParameters[col] = row[col]

        self.runParameters['include'] = []

        if self.runParameters['barcode'] != -1:
            if isinstance(self.runParameters['barcode'], list):  
                self.runParameters['include'].extend(self.runParameters['barcode'])
            else:
                self.runParameters['include'].extend([int(b.strip()) for b in str(self.runParameters['barcode']).split(',') if b.strip()])

        self.runParameters['db_schema'] = self.runParameters['run_type']

        self.postgres_db()
        self.localdb()

        external = self.runParameters['local_db']['external']

        try:
           self.runParameters = eval(self.runParameters)
        except:
           pass        

        
        for index, row in external.iterrows():
            if isinstance(row['value'], basestring) and row['value'].startswith('{'):  
                try:
                    dict_value = json.loads(row['value'])
                except ValueError: 
                    dict_value = row['value']
            else:
                dict_value = row['value']
            self.runParameters[row['key']] = dict_value

        self.runParameters['folder']['ts'] = os.path.join(self.runParameters['folder']['ts'],self.runParameters['ts_version'])
        self.runParameters['runid'] = self.runParameters['sequencer_name'] + '-' + str(self.runParameters['run_number'])
        
        parameters = self.runParameters['ts_parameters']
        self.runParameters['ts'] = {
                'bin':os.path.join(self.runParameters['folder']['ts'],'build/Analysis'),
                'variant_caller':os.path.join(self.runParameters['folder']['ts'],'plugin/variantCaller/bin/variant_caller_pipeline.py'),
                'vcf_to_xls':os.path.join(self.runParameters['folder']['ts'],'plugin/variantCaller/scripts/generate_variant_tables.py'),
                'aligner':os.path.join(self.runParameters['folder']['ts'],'build/Analysis/TMAP/tmap'),
                'bed_to_vcf': os.path.join(self.runParameters['folder']['ts'],'build/Analysis/tvcutils'),
                'parameters':os.path.join(self.runParameters['folder']['ts'],'plugin/variantCaller/pluginMedia/parameter_sets/'+parameters)
            }
        
        self.bed_to_vcf()
        if self.getMeta() and self.getBams():
            CYAN = '\033[96m'
            RESET_COLOR = '\033[0m'
            STAR_LINE = '*' * 67
            print '\n'
            print CYAN + STAR_LINE
            pipeline_version = self.runParameters.get('pipeline_version', 'Unknown')
            print '*' + '{:^62}'.format("CHIMERISM NGS PIPELINE dev%s")%(pipeline_version) + '*'
            print STAR_LINE + RESET_COLOR
            print '\nChimerism db schema: ',self.runParameters['db_schema']
            print '\nRun: ',self.runParameters['runid']
