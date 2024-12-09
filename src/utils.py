import os
import re
import regex
import numpy
import pandas
import subprocess
import collections
import foldersmodule
import filesmodule
import random
import string
import dbs
import server

def resetPanelParameters(runParameters, Panel):
    runParameters[Panel] = {}
    runParameters['barcodes'] = {'dna': {}}
    for k in ['dna']:
        if not k in runParameters['run_barcodes'][Panel].keys():
            continue
        try:
            runParameters['barcodes'][k] = {Brc:runParameters['run_barcodes'][Panel][k][Brc] for Brc in runParameters['run_barcodes'][Panel][k].keys()}
        except:
            pass
    return runParameters

