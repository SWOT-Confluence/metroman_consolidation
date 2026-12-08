#!/usr/bin/env python3
"""
Author : Travis Simmons
Date   : July 31, 2024
Purpose: Rock the Casbah
"""
# Sample deployment

# python3 prepare.py -i /home/u24/travissimmons/cjx/season10/50_hand_label_test_2020_03_02 -o /home/u24/travissimmons/cjx/season10/gifs
# makeflow process.makeflow -j 1
import argparse
import os
import glob
import json
import time
import netCDF4 as ncf
import numpy as np


# --------------------------------------------------
def get_args():
    """Get command-line arguments"""

    parser = argparse.ArgumentParser(
        description='Rock the Casbah',
        formatter_class=argparse.ArgumentDefaultsHelpFormatter)

    parser.add_argument('-i',
                        '--index',
                        help='index of continent to process',
                        metavar='int',
                        type=int,
                        )


    return parser.parse_args()


class process_reaches():

    def __init__(self, indir, input_mnt_path, index, output_dir):
        self.indir = indir
        self.input_mnt_path = input_mnt_path
        self.index = index
        self.output_dir = output_dir
        self.cont, self.cont_number = self.get_cont_info()
        self.all_reach_ids = self.find_reach_ids()
        self.parse_data()

    def get_cont_info(self):
        with open(os.path.join(self.input_mnt_path,'continent.json')) as f:
            cont_data = json.load(f)
        cont = list(cont_data[self.index].keys())[0]
        cont_number = cont_data[self.index][cont]
        return cont, cont_number

    def find_reach_ids(self):
        # One directory listing for the whole run. Builds a reach_id -> [set files]
        # index so parse_data doesn't need to glob the directory once per reach.
        all_output_files = glob.glob(os.path.join(self.indir, f'{self.cont_number}*.nc'))
        print(f'Found {len(all_output_files)} set files for continent {self.cont_number}', flush=True)
        self.reach_files = {}
        for path in all_output_files:
            for reach_id in os.path.basename(path).split('_')[0].split('-'):
                self.reach_files.setdefault(reach_id, []).append(path)
        return list(self.reach_files.keys())

    def find_reach_nt(self, reach_id):
                # open swot file for this reach
        swotfname=os.path.join(self.input_mnt_path, 'swot', f'{reach_id}_SWOT.nc')
        swotfile=ncf.Dataset(swotfname)
        
        # get swot file times
        self.tswot=list(np.round(swotfile['reach']['time'][:].filled(np.nan)/3600.))
        ntswot=len(self.tswot)    
        
        self.tswot_str=list(swotfile['reach']['time_str'][:].filled(np.nan))
        
        swotfile.close()
        return ntswot
    
    
    def generate_outfile(self,reach_id, data_dict ):
        # output     
        outfile= os.path.join(self.output_dir, f'{reach_id}_metroman.nc')     
        dsout = ncf.Dataset(outfile, 'w', format="NETCDF4") #output dataset
        # dsout.createDimension("nr", nr)
        dsout.createDimension("nt", self.reach_nt)

        fillvalue = np.nan
        
        t = dsout.createVariable("nt","f8",("nt"),fill_value=fillvalue)
        t.long_name= 'swot timeseries "time" variable converted to hours and rounded to integer'
        t[:] = self.tswot
    
        t_str = dsout.createVariable("time_str",str,("nt"),fill_value=fillvalue)
        t_str.long_name= 'swot timeseries "time" variable.'

        time_str = [''.join([b.decode('utf-8') for b in sublist]) for sublist in self.tswot_str]
        t_str[:] = np.array(time_str, dtype=object)  # single write instead of one per time step
            
        for key in list(data_dict[reach_id].keys()):
            set_group = dsout.createGroup(key)
            allq = set_group.createVariable("allq", "f8", ( "nt"), fill_value=fillvalue)
            allq[:] = data_dict[reach_id][key]['Qsetfile']
            A0 = set_group.createVariable("A0hat", "f8", fill_value=fillvalue)
            A0[:]= data_dict[reach_id][key]['A0hat']
            na = set_group.createVariable("nahat", "f8", fill_value=fillvalue)
            na[:]=data_dict[reach_id][key]['nahat']
            x1 = set_group.createVariable("x1hat", "f8",  fill_value=fillvalue)
            x1[:]=data_dict[reach_id][key]['x1hat']
            allqu = set_group.createVariable("q_u", "f8", ("nt"), fill_value=fillvalue)
            allqu[:]=data_dict[reach_id][key]['qu_setfile']

        return dsout 

    def extract_mm_data(self, a_file, reach_id):
        mm_data=ncf.Dataset(a_file)
        present_reaches = os.path.basename(a_file).split('_')[0].split('-')
        reach_index = os.path.basename(a_file).split('_')[0].split('-').index(str(reach_id))

        # nr=np.max(mm_data['nr'][:].data)
        nr=mm_data.dimensions['nr'].size

        # setfile times - same for all reaches
        tsf = np.array(mm_data['t'][:].data)
        tswot = np.array(self.tswot)

        # Read this reach's rows once instead of once per time step
        allq_row = mm_data['allq'][reach_index, :]
        qu_row = mm_data['q_u'][reach_index, :]
        if np.ma.isMaskedArray(allq_row):
            allq_row = allq_row.astype(float).filled(np.nan)
        if np.ma.isMaskedArray(qu_row):
            qu_row = qu_row.astype(float).filled(np.nan)

        # Match each SWOT time to the first equal setfile time (vectorized).
        # np.unique returns sorted unique times plus the first index of each.
        uniq_t, first_idx = np.unique(tsf, return_index=True)

        # np.nan wherever a SWOT time has no matching setfile time
        output_Qsetfile = np.full(len(tswot), np.nan)
        output_qu_setfile = np.full(len(tswot), np.nan)

        # An empty setfile time axis (or empty SWOT times) matches nothing; skip
        # the lookup, since clipping to len(uniq_t) - 1 would index an empty array.
        if len(uniq_t) > 0 and len(tswot) > 0:
            pos = np.searchsorted(uniq_t, tswot)
            pos_clipped = np.clip(pos, 0, len(uniq_t) - 1)
            matched = (pos < len(uniq_t)) & (uniq_t[pos_clipped] == tswot)
            src = first_idx[pos_clipped]
            output_Qsetfile[matched] = allq_row[src[matched]]
            output_qu_setfile[matched] = qu_row[src[matched]]


        self.data_dict[reach_id][os.path.basename(a_file).split('_')[0]] = {
                'A0hat': mm_data['A0hat'][reach_index],
                'nahat': mm_data['nahat'][reach_index],
                'x1hat': mm_data['x1hat'][reach_index],
                'qu_setfile': output_qu_setfile,
                'Qsetfile':output_Qsetfile,
            }
        mm_data.close()

    def create_average_group(self):
        for a_set in list(self.data_dict[self.reach_id].keys()):
            if a_set != 'average':
                for a_var in list(self.data_dict[self.reach_id][a_set].keys()):
                    self.data_dict[self.reach_id]['average'][a_var].append(self.data_dict[self.reach_id][a_set][a_var])
        for a_var in list(self.data_dict[self.reach_id]['average'].keys()):
            if len(self.data_dict[self.reach_id]['average'][a_var])>1:
                if not np.isnan(self.data_dict[self.reach_id]['average'][a_var]).all():
                    average_array_axis0 = np.nanmean(self.data_dict[self.reach_id]['average'][a_var][:], axis=0)
                    self.data_dict[self.reach_id]['average'][a_var] = average_array_axis0
                else:
                    self.data_dict[self.reach_id]['average'][a_var] = self.data_dict[self.reach_id]['average'][a_var][0]
            else:
                self.data_dict[self.reach_id]['average'][a_var] = self.data_dict[self.reach_id]['average'][a_var][0]

    def parse_data(self):


        total = len(self.all_reach_ids)
        start = time.time()
        for n, reach_id in enumerate(self.all_reach_ids, start=1):
            if n == 1 or n % 25 == 0 or n == total:
                print(f'[{time.time() - start:8.1f}s] reach {n}/{total} ({reach_id})', flush=True)
            self.reach_id = reach_id

            self.data_dict = {

            }
            self.data_dict[reach_id] = {}
            self.data_dict[reach_id]['average'] = {
                'A0hat': [],
                'nahat': [],
                'x1hat': [],
                'qu_setfile': [],
                'Qsetfile': [],
            } 
            self.reach_nt = self.find_reach_nt(reach_id = reach_id)

            
            self.reach_outfiles = self.reach_files[reach_id]

            for a_file in self.reach_outfiles:
                self.extract_mm_data(a_file = a_file, reach_id = reach_id)
            
            self.create_average_group()

            outfile = self.generate_outfile(reach_id = reach_id, data_dict = self.data_dict)

            outfile.close()


def main():
    """Make a jazz noise here"""
    args = get_args() 
    indir = '/mnt/data/flpe/sets'
    input_mnt_path = '/mnt/data/input'
    output_dir = '/mnt/data/flpe'
    index = args.index
    process_reaches(indir, input_mnt_path, index, output_dir)

# --------------------------------------------------
if __name__ == '__main__':
    main()