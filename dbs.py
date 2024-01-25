__author__ = "Metu Osele, metuosele97@gmail.com"
__date__ = "November 17, 2023"

import json
import pandas
import psycopg2

class Utils(object):
    def __init__(self, Args):
        self.Args = Args
    
    def getcolname(self):
        conn,table = self.Args['conn'],self.Args['table']
        cmd = '''select * from INFORMATION_SCHEMA.COLUMNS where table_name = '%s' and table_schema = '%s' order by ordinal_position '''%(table,self.Args['schema'])
        df = pandas.read_sql_query(cmd, conn)
        df = df.to_dict('records')
        table_columns = ["\"" + row["column_name"] + "\"" for row in df]
        return table_columns

class DBs(object):

    def __init__(self, runParameters):
        self.runParameters = runParameters
        self.cur = self.runParameters['db_cur']
        self.conn = self.runParameters['db_conn']
        self.schema = self.runParameters['db_schema']

    def update_informative_markers(self,allele_dict,role):
        for hotspot_key, values in allele_dict.items():
            chrom, start = hotspot_key
            value_str = json.dumps(values)

            # Fetch the corresponding position column
            pos_query = "SELECT position FROM {}.hotspots WHERE chromosome = %s AND start_position = %s".format(self.schema)
            self.cur.execute(pos_query, (chrom, start))
            result = self.cur.fetchone()
            print(result)
        
            if result:
                pos_column = result[0]
                update_query = """
                UPDATE {}.informative_markers
                SET {} = %s
                WHERE role = '{}'
                """.format(self.schema,pos_column, role)
                self.cur.execute(update_query, (value_str,))
        self.conn.commit()

    def informative_alleles(self, run, brc, allele_dict):
        sequencer_name = run.split('-')[0] + '-' + run.split('-')[1]
        run_number = run.split('-')[2]
        test_ordered = 'CHPE1'

        for hotspot_key, values in allele_dict.items():
            chrom, start = hotspot_key
            value_str = json.dumps({'donor_allele': values['donor_allele'], 'recipient_allele': values['recipient_allele']})
            zygosity = values['recipient_zygosity']
            # Fetch the corresponding position column
            pos_query = "SELECT position FROM {}.hotspots WHERE chromosome = %s AND start_position = %s".format(self.schema)
            self.cur.execute(pos_query, (chrom, start))
            result = self.cur.fetchone()

            if result:
                position = result[0]
                insert_query = '''INSERT INTO {}.informative_alleles (sequencer_name, run_number, barcode, test_ordered, position, informative_allele, zygosity) VALUES (%s, %s, %s, %s, %s, %s, %s) 
                                ON CONFLICT (sequencer_name, run_number, barcode, test_ordered, position) 
                                DO UPDATE 
                                SET informative_allele = EXCLUDED.informative_allele, zygosity = EXCLUDED.zygosity'''.format(self.schema)
                self.cur.execute(insert_query, (sequencer_name, run_number, brc, test_ordered, position, value_str, zygosity))
        self.conn.commit()

    
    
   
