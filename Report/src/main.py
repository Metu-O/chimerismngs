import os
import re
import sys
import time
import json
import configuration
import filesmodule
import report
import pandas as pd

if __name__=='__main__':
    runParameters = {}
    runParameters['main_file'] ='/media/data/report.json'
    Strg = "Report (report.json) not found..."
    if not os.path.exists(runParameters['main_file']):
        print Strg
        exit()

    outputfilename = runParameters['main_file']
    runParameters['report'] = json.loads(open(outputfilename, 'r').read())
    try:
        runParameters['report'] = eval(runParameters['report'])
    except:
       pass

    classes = ['configuration','report']
    for cls in classes:
        strObj = cls+'.'+cls.title()
        obj = eval(strObj)(runParameters)
        obj.run()
        runParameters = obj.runParameters
        filesmodule.Filesmodule([outputfilename]).remove()
