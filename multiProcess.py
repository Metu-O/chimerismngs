__author__ = "David Alouani, david.j.alouani@gmail.com"
__date__ = "November 28, 2023"

import os
import re
import time
from multiprocessing import Process, Manager

class MultiProcess(object):
    def __init__(self, temporary_data):
        self.temporary_data = temporary_data
        self.mainDict = Manager().dict()
        self.temporary_data['returned_data'] = {}

    def parallelProcess(self, start, end, func, Args):
        prc = []
        ReturnedData = {}
        try:
            ReturnedData = self.mainDict
            manager = Manager()
            ReturnedData = manager.dict()
            if len(Args) == 0:
                for it in xrange(start, end+1):
                    try:
                        p = Process(target=func,args=(it,ReturnedData,))
                    except:
                        p = Process(target=func, args=(it,))
                    prc.append(p)
            else:
                for it in xrange(start, end+1):
                    try:
                        p = Process(target=func,args=(Args[it-1],ReturnedData,))
                    except:
                        p = Process(target=func, args=(Args[it - 1],))
                    prc.append(p)
            for p in prc:
                p.start()
            for p in prc:
                p.join()
        except:
            pass
        return ReturnedData

    def clean(self):
        self.temporary_data = {}

    def run(self):
        func    = self.temporary_data['function']
        args    = self.temporary_data['arguments']
        NbCores = self.temporary_data['nb_cores']
        Nb = len(args)
        if Nb == 0:
            Tmp = self.parallelProcess(1, NbCores, func, args)
            for k in Tmp.keys():
                self.temporary_data['returned_data'][k] = Tmp[k]
        elif Nb > NbCores:
            N = Nb/NbCores
            Tmpp = [] 
            for it in xrange(N):
                start,end=1+it*NbCores, NbCores*(1+it)
                Tmp = self.parallelProcess(start, end, func, args)
                keys = list(Tmp.keys())
                Tmpp.append([Tmp,keys])
            if Nb > NbCores*N:
                start,end=1+NbCores*N, Nb
                Tmp = self.parallelProcess(start,end, func, args)
                keys = list(Tmp.keys())
                Tmpp.append([Tmp,keys])
            for Tmp,keys in Tmpp:
                for k in keys:
                    self.temporary_data['returned_data'][k] = Tmp[k]
        else:
            Tmp = self.parallelProcess(1, Nb, func, args)
            for k in Tmp.keys():
                self.temporary_data['returned_data'][k] = Tmp[k]
        return self.temporary_data

