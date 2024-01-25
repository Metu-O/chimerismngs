__author__ = "David Alouani, david.j.alouani@gmail.com"
__date__ = "Oct 11, 2019 10:00:00 AM"

import os
import subprocess
import re

class Server(object):

    def __init__(self, runParameters, Option, Args):
        self.runParameters = runParameters
        self.Option = 'sequencer'
        self.Args = Args
        self.initialize()

    def initialize(self):
        df = self.runParameters['local_db']['mstl_servers']
        filtered_df = df[df['machine'] == self.runParameters['runid'].split('-')[0]+'-'+self.runParameters['runid'].split('-')[1]]
        if not filtered_df.empty:
            self.runParameters['server']['comm'] = filtered_df['address'].iloc[0]
        else:
            print("No matching server found in database")
        self.runParameters['server']['pswd'] = ''
        if ':' in self.runParameters['server']['comm']:
            ip1, ip2 = self.runParameters['server']['comm'].split(':')
            self.runParameters['server']['comm'] = '-o ProxyCommand="ssh ' + ip1 + ' -W %h:%p" ' + ip2
            self.runParameters['server']['pswd'] = filtered_df['pswd'].iloc[0]
        self.runParameters['server']['folder'] = filtered_df['target_folder'].iloc[0]
        
    def locateRun(self):
        folderList = self.getList()
        SearchStrings = [self.runParameters['runid']+'-',
                             self.runParameters['runid']+'_',
                             self.runParameters['runid'].replace('S5','S5PLUS')+'-',
                             self.runParameters['runid'].replace('S5','S5PLUS')+'_',
                             self.runParameters['runid'].replace('S5','GSS5PR')+'-',
                             self.runParameters['runid'].replace('S5','GSS5PR')+'_']
        Folders = [x for x in folderList if (not '_tn_' in x) and [y for y in SearchStrings if (y in x) and (x.startswith('Auto_user'))]]
        if len(Folders) != 1:
            print 'Warning: more than one ssh input folder found! : '
            self.runParameters['exit_flag'] = False
            print '!!!exited in server!!!'
            return
        self.runParameters['server']['run'] = Folders[0]
        #self.runParameters['date_sequenced'] = self.sequencingTime()

    def getList(self):
        if not self.Args:
            folder = self.runParameters['server']['folder']
        else:
            folder = os.path.join(self.runParameters['server']['folder'],self.Args[0])
        if self.runParameters['server']['pswd'] != '':
            cmd = '''sshpass -p %s ssh %s ls %s''' % (self.runParameters['server']['pswd'].lower().strip(),
                                                      self.runParameters['server']['comm'],
                                                      folder)
        else:
            cmd = '''ssh %s ls %s''' % (self.runParameters['server']['comm'], folder)
        itemList = []
        try:
            itemList = [x for x in subprocess.check_output(cmd, shell=True, stderr=subprocess.STDOUT).split('\n') if x.strip() != '']
        except:
            pass
        return itemList

    def getData(self):
        filename = self.Args[0]
        if self.runParameters['server']['pswd'] != '':
            cmd = '''sshpass -p %s ssh %s cat %s''' %(self.runParameters['server']['pswd'].lower().strip(),
                                                      self.runParameters['server']['comm'],
                                                      filename)
        else:
            cmd = '''ssh %s cat %s''' % (self.runParameters['server']['comm'],filename)
        itemData = []
        try:
            Items = subprocess.check_output(cmd, shell=True)
        except:
            return itemData
        try:
            itemData = [x for x in Items.split('\n') if x.strip() != '']
        except:
            pass
        return itemData

    def sequencingTime(self):
        filename = os.path.join(self.runParameters['server']['folder'],self.runParameters['server']['run']+'/explog.txt')
        self.Args = [filename]
        itemData = self.getData()
        if not itemData:
            filename = os.path.join(self.runParameters['server']['folder'],self.runParameters['server']['run'] + '/explog_final.txt')
            self.Args = [filename]
            itemData = self.getData()
            if itemData:
                itemData = [x.split('Start Time:')[1].split(' ')[0].strip() for x in itemData if x.startswith('Start Time:')][0]
            else:
                itemData = ''
        else:
            itemData = [x.split('Start Time:')[1].split(' ')[0].strip() for x in itemData if x.startswith('Start Time:')][0]
        return itemData

    def Copy(self):
        folder,filename = self.Args
        if self.runParameters['server']['pswd'] != '':
            cmd = '''sshpass -p %s scp %s:%s %s/''' % (self.runParameters['server']['pswd'].lower().strip(),
                                                       self.runParameters['server']['comm'],
                                                       filename,
                                                       folder)
        else:
            cmd = '''scp %s:%s %s/''' % (self.runParameters['server']['comm'],
                                         filename,
                                         folder)
        try:
            subprocess.call(cmd, shell=True)
        except:
            pass
