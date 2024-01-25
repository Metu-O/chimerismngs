__author__ = "David Alouani, david.j.alouani@gmail.com"
__date__ = "November 28, 2023"

import os
import re
import time
import configuration
import realignment
import torrentsuite
import runchimerism

if __name__=='__main__':

    runParameters = {}
    #classes = ['configuration','realignment','torrentsuite','runchimerism']
    classes = ['configuration','runchimerism']
    for cls in classes:
        strObj = cls+'.'+cls.title()
        obj = eval(strObj)(runParameters)
        obj.run()
        runParameters = obj.runParameters
