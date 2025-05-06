import os
import subprocess
import pandas as pd
from collections import Counter
import dbs

class Casal(object):

    def __init__(self, runParameters):
        self.runParameters = runParameters
        self.hotspot_pairs = self.runParameters['local_db']['hotspot_pairs'][[
            'chromosome1', 'start1', 'ref_allele1', 'alt_allele1', 
            'chromosome2', 'start2', 'ref_allele2', 'alt_allele2'
        ]]

    def tview(self, Brc, bam_file):
        """
        Use the tview script to filter BAM file.
        """
        results = {}
        base_count_results = []

        for index, row in enumerate(self.hotspot_pairs.itertuples(), start=1):
            chrom = row.chromosome1
            pos1 = row.start1
            pos2 = row.start2
            alt1 = row.alt_allele1
            alt2 = row.alt_allele2

            print("Position pair: ({}, {})".format(pos1 + 1, pos2 + 1))

            try:
                start0, start, end, ref, reads = self.extract_tview(bam_file, chrom, pos1 + 1, pos2 + 1)
                loc_i, loc_f = self.get_loccoord(start0, start, end, ref)

                positions = {loc_i: pos1 + 1, loc_f: pos2 + 1}

                total_reads, c_wt, c_mt, base_counts = self.workflow_tview(
                    loc_i, loc_f, ref, alt1, alt2, reads, chrom, start, positions)

                results[(chrom, pos1 + 1, pos2 + 1)] = {
                    'total_reads': total_reads,
                    'c_wt': c_wt,
                    'c_mt': c_mt
                }

                base_count_results.extend(base_counts)

            except subprocess.CalledProcessError as e:
                print("Error processing position pair ({}, {}): {}".format(pos1 + 1,pos2 + 1,e))
            except Exception as e:
                print("Unexpected error at position pair ({}, {}): {}".format(pos1 + 1,pos2 + 1,e))

        self.output_results_tview(Brc, results, base_count_results)

        return results, sum(result['total_reads'] for result in results.values())

    def extract_tview(self, bam, chrom, start, end):
        W = 200
        genome = self.runParameters['file']['genome']
        buf = 0
        coordinates = '"%s:%s-%s"' % (chrom, str(start - buf), str(end + buf))
        cmd = '''export COLUMNS=%s;samtools tview -p %s -d t %s %s''' % (str(W), coordinates, bam, genome)

        try:
            seq = [x for x in subprocess.check_output(cmd, shell=True).decode().split('\n') if x.strip() != '']
            ref = seq[1]
            reads = [s for s in seq[3:]]

            start0 = start - buf
        
        except subprocess.CalledProcessError as e:
            print("Command failed: {}".format(cmd))
            print("Error: {}".format(e))
            return None, None, None, None, None

        return start0, start, end, ref, reads

    def get_loccoord(self, start0, start, end, ref):
        ix, iy = -1, start0 - 1
        loc_i, loc_f = 0, 0
        iz = 0

        for r in ref:
            ix += 1
            if iy < start:
                if r == '*':
                    continue
                iy += 1
                continue
            else:
                if iz == 0:
                    loc_i = ix - 1
                    iz = 1
                if r == '*':
                    continue
                iy += 1
                if iy == end:
                    loc_f = ix
                    break

        return loc_i, loc_f

    def workflow_tview(self, loc_i, loc_f, ref, alt1, alt2, reads, chrom, start, positions):
        WT = ref[loc_i:loc_f + 1]
        MT = alt1 + WT[1:-1] + alt2

        rds = [r[loc_i:loc_f + 1] for r in reads]
        rds = [self.conv(WT, r) for r in rds]
        rds = [r.upper() for r in rds if ' ' not in r]

        nb_wt = [self.sync(WT, r, 'wt') for r in rds]
        nb_mt = [self.sync(MT, r, 'mt') for r in rds]

        c_wt = sum(nb_wt)
        c_mt = sum(nb_mt)

        total_reads = len(rds)

        print('Total number of reads covering both loci:', total_reads)
        total_reads_mt_wt = c_wt + c_mt

        print('Total number of reads matching WT or MT:', total_reads_mt_wt)
        print('#match WT:', c_wt)
        print('#match MT:', c_mt)
        print("-" * 50)

        base_counts = self.count_bases_at_positions([r for i, r in enumerate(rds) if nb_wt[i] or nb_mt[i]], positions, chrom)

        return total_reads, c_wt, c_mt, base_counts

    def conv(self, sx, rx):
        ix = 0
        s = ''
        for r in rx:
            if r in [',', '.']:
                s += sx[ix]
            else:
                s += r
            ix += 1
        return s

    def sync(self, sx, rx, tx):
        if (rx[0] == sx[0]) and (rx[-1] == sx[-1]):
            return 1
        return 0

    def count_bases_at_positions(self, rds, positions, chrom):
        base_counts = []
        for i in positions:
            bases_at_pos = [r[i] for r in rds if i < len(r)]
            count = Counter(bases_at_pos)
            genomic_position = positions[i]
            base_counts.append({
                'Chromosome': '{}'.format(chrom),
                'Position': '{}'.format(genomic_position),
                'A': count.get('A', 0),
                'C': count.get('C', 0),
                'G': count.get('G', 0),
                'T': count.get('T', 0),
                'N': count.get('N', 0)
            })
        return base_counts

    def output_results_tview(self, Brc, results, base_count_results):
        for test_type in self.runParameters['run_barcodes'].values():
            if int(Brc) in test_type.get('dna', {}):
                self.Panel = test_type['dna'][int(Brc)]['tests_ordered']

        try:
            self.runParameters = utils.resetPanelParameters(self.runParameters, self.Panel)
        except:
            self.runParameters[self.Panel] = {}

        results_list = []
        for key, value in results.items():
            chrom, pos1, pos2 = key
            results_list.append({
                'Chromosome': chrom,
                'Position': '{}-{}'.format(pos1, pos2),
                'Total Number of Reads': value['total_reads'],
                'True Positives WT': value['c_wt'],
                'True Positives MT': value['c_mt']
            })

        df = pd.DataFrame(results_list)
        print(df)

        base_count_df = pd.DataFrame(base_count_results, columns=['Chromosome', 'Position', 'A', 'C', 'G', 'T', 'N'])

        base_counts_entries = []
        for index, row in base_count_df.iterrows():
            base_count_entry = {
                'sequencer_name': self.runParameters['sequencer_name'],
                'run_number': self.runParameters['run_number'],
                'barcode': Brc,
                'tests_ordered': self.Panel,
                'chromosome': row['Chromosome'],
                'position': row['Position'],
                'a_count': row['A'],
                'c_count': row['C'],
                'g_count': row['G'],
                't_count': row['T'],
                'n_count': row['N']
            }
            base_counts_entries.append(base_count_entry)

        base_counts_df = pd.DataFrame(base_counts_entries, columns=[
            'sequencer_name', 'run_number', 'barcode', 'tests_ordered',
            'chromosome', 'position', 'a_count', 'c_count', 'g_count',
            't_count', 'n_count'
        ])

        print(base_counts_df)

        self.runParameters[self.Panel]['base_counts'] = base_counts_df

        Dic = {
            'sequencer_name': self.runParameters['sequencer_name'],
            'run_number': self.runParameters['run_number'],
            'tests_ordered': self.Panel,
            'barcode': Brc
        }

        table = 'base_counts'

        try:
            for entry in base_counts_entries:
                dbs.InsertEntry(self.runParameters, table, self.Panel, entry)

            self.runParameters['db_conn'].commit()

        except Exception as e:
            print("Error inserting data for Brc {}: {}".format(Brc, e))
            try:
                self.runParameters['db_conn'].rollback()
            except Exception as rollback_e:
                print("Error during rollback for Brc {}: {}".format(Brc, rollback_e))

    def run(self):
        #barcodes = [47,48,49]
        #bam_files = ['/media/data/Output/S5-0571-96/bam/47/IonXpress_047_rawlib.realigned.bam',
        #            '/media/data/Output/S5-0571-96/bam/48/IonXpress_048_rawlib.realigned.bam',
        #            '/media/data/Output/S5-0571-96/bam/49/IonXpress_049_rawlib.realigned.bam']
        barcodes = self.runParameters['bam_files'].keys()
        
        for brc in barcodes:
            self.Brc = brc
            if 'realigned_bams' not in self.runParameters:
                self.runParameters['realigned_bams'] = {}
        
            ou_bam_dir = os.path.join(self.runParameters['folder']['output'], self.runParameters['runid'], 'bam', str(self.Brc))
            in_bam = str(self.runParameters['bam_files'][self.Brc])
            base_filename = os.path.basename(in_bam).replace('.bam','.realigned.bam')
            ou_bam = os.path.join(ou_bam_dir,  base_filename)
            
            self.runParameters['realigned_bams'][self.Brc] = ou_bam
            self.bam_file = str(self.runParameters['realigned_bams'][self.Brc])
            
            print("\nRunning CASAL Analysis on {} for Barcode {} using Tview".format(self.bam_file,self.Brc))

            for test_type in self.runParameters['run_barcodes'].values():
                if int(self.Brc) in test_type.get('dna', {}):
                    self.Panel = test_type['dna'][int(self.Brc)]['tests_ordered']
                else: 
                    continue

                # Call the tview function here
                self.tview(self.Brc, self.bam_file)