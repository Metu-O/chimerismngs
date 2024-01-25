__author__ = "David Alouani, david.j.alouani@gmail.com"
__date__ = "January 01, 2017 10:00:00 AM"

import os
import subprocess
import re

class Foldersmodule(object):
    def __init__(self, Args):
        self.Args = Args

    def create(self):
        folderName,Option = self.Args
        if not Option:
            if os.path.exists(folderName):
                return
        cmd = '''mkdir -p %s''' %(folderName)
        subprocess.call(cmd, shell=True)

    def remove(self):
        folderName = self.Args[0]
        cmd = '''rm -fr %s''' %(folderName)
        subprocess.call(cmd, shell=True)

    def move(self):
        folderName, destination = self.Args
        cmd = '''mv %s %s/''' %(folderName, destination)
        subprocess.call(cmd, shell=True)

    def copy(self):
        folderName, destination = self.Args
        cmd = '''cp %s %s/''' %(folderName, destination)
        subprocess.call(cmd, shell=True)

    def items(self):
        Output = []
        folderName, include, exclude = self.Args
        if not os.path.exists(folderName):
            return Output
        try:
            StrgArr = subprocess.check_output('''cd %s; ls'''%folderName,shell=True).split('\n')
            Output = [x for x in StrgArr if (x!='')]
            if include:
                Output = [x for x in Output if (len([y for y in include if y in x]) == len(include))]
            if exclude:
                Output = [x for x in Output  if (len([y for y in exclude if y in x])==0)]
        except:
            pass
        return Output

    def getLastPlugginVersion(self):
        searchString, folders = self.Args
        folder = ''
        try:
            arr = []
            for x in folders:
               if not searchString in x:
                  continue 
               if '/' in x:
                   x = x.split('/')[-1].split(searchString)[1] 
               else:
                   x = x.split(searchString)[1]
               arr.append(x) 
            fldCounter = map(int,arr)
            fldCounter.sort()
            searchString += str(fldCounter[-1])
            folder = [f for f in folders if searchString in f][0]
        except:
            pass
        return folder
