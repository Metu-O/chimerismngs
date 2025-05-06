import os
import re
import sys
import time
import dbs
import json
import configuration
import qc
import casal
import realignment
import runchimerism
import pandas as pd

if __name__=='__main__':
    runParameters = {}

    runinfofile = '/media/data/runinfo.json'
    with open(runinfofile, 'r') as f:
        data = json.load(f)
    input_data = pd.DataFrame([data])
    for index, row in input_data.iterrows():
        for col in input_data.columns:
            runParameters[col] = row[col]

    rerun = runParameters.get("rerun", "")
        
    if rerun and not pd.isna(rerun) and rerun != "":
        classes = ['configuration','runchimerism']    
    else:
        classes = ['configuration','dbs','realignment','qc','casal','runchimerism']
        
    for cls in classes:
        strObj = cls+'.'+cls.title()
        obj = eval(strObj)(runParameters)
        obj.run()
        runParameters = obj.runParameters

    runid = input_data['sequencer_name'].iloc[0] + '_' + str(input_data['run_number'].iloc[0])
    renamedruninfofile = os.path.join('/media/data', runid + '_runinfo.json')
    os.rename(runinfofile, renamedruninfofile)
    os.remove(renamedruninfofile)
