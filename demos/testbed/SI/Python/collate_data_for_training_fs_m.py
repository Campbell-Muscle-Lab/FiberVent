"""
@author: Ken Campbell
"""

import copy

import numpy as np
import pandas as pd

def collate_data(sim_file_strings,
                 col_names,
                 output_file_string):
    """ Collates data """

    input_col_names = ["m_length", "hs_pCa", "a_k_on", "m_kinetics_1_1_1_1", "m_force"]
    input_no_of_time_points = 2
    output_col_names = ["m_force"]
    output_no_of_time_points = 1

    # Cycle through the 
    for fs in sim_file_strings:

        print(col_names)
        print(col_names[:,0])

        # Load the full file
        d = pd.read_csv(fs, sep='\t')

        # Drop anything that is not a full dump and reindex
        d = d[d['summary_full_dump'] == 1]
        d = d.reset_index(drop=True)

        # Set a time difference
        d['dt'] = d['time'].diff()

        # Find big time differences - these mark bursts
        burst_ends = np.nonzero(d['dt'] > (3 * d['dt'][1]))

        burst_ends = burst_ends[0]

        # Filter to the columns
        d = d.filter(items = col_names[:, 0])

        # Rename
        d = d.rename(columns=dict(zip(col_names[:,0], col_names[:,1])))

        # 

        # d2 = d.iloc[0:25000]
        d2 = d

        print(d2)

        for cn in d2.columns:
            if ('pCa' in cn):
                d2[cn] = -np.log10(d[cn])


        d2.to_csv('clean_m.txt', sep='\t')

        return

        # Work out how big the output should be
        out = dict()
        out['no_of_input_cols'] = input_no_of_time_points * \
                                    len(input_col_names)
        out['no_of_output_cols'] = output_no_of_time_points * \
                                    len(output_col_names)
        out['no_of_cols'] = out['no_of_input_cols'] + \
                                out['no_of_output_cols']
        out['no_of_rows'] = len(d)

        # Assign a nan matrix to hold data
        m = np.full((out['no_of_rows'], out['no_of_cols']), np.nan)

        # Now loop through the bursts
        start_i = 1
        out_i = 0

        for (burst_i, stop_i) in enumerate(burst_ends):

            bi = list(range(start_i, stop_i))

            d_burst = copy.deepcopy(d.iloc[bi]).reset_index(drop=True)

            print(d_burst.head())

            for ri in range(1, len(d_burst)-1):
                # First the inputs
                for (ni, cn) in enumerate(input_col_names):
                    for ti in range(input_no_of_time_points):
                        # Set the r_offset
                        r_offset = ti
                        if (cn in output_col_names):
                            r_offset = r_offset - 1
                        c = (ti * len(input_col_names)) + ni

                        # Extract the value
                        val = d_burst[cn].iloc[ri + r_offset]

                        # Apply conversions
                        if ('pCa' in cn):
                            val = -np.log10(val)

                        m[out_i][c] = val

                # Now the outputs
                for (ni, cn) in enumerate(output_col_names):
                    for ti in range(output_no_of_time_points):
                        # Set the r_offset
                        r_offset = ti + 1
                        c = out['no_of_input_cols'] + (ti * len(output_col_names)) + ni

                        m[out_i][c] = d_burst[cn].iloc[ri + r_offset]

                # Update the output row
                out_i = out_i + 1

            # Update for the next burst
            start_i = stop_i + 1

        # Convert data to pandas and drop nans
        df_m = pd.DataFrame(m)
        df_m = df_m.dropna()

        print(df_m)

        print('Writing to: %s' % output_file_string)
        df_m.to_csv(output_file_string, index=False, sep='\t')

        
        # # Rename the columns
        # d = d.rename(columns = dict(zip(col_names[:,0],
        #                                 col_names[:,1])))

        print(d.head())
        print(d.tail())


if __name__ == "__main__":

    sim_file_strings = ["d:/ken/github/campbellmusclelab/models/FiberVent/manuscripts/2026a/sim_data/scan/sim_output/366/sim_output.txt"]

    col_names = np.array([["muscle_length", "m_length"],
                 ["memb_Ca_cytosol", "hs_pCa"],
                 ["rc_FiberSim_half_sarcomere_k_on", "a_k_on"],
                 ["rc_FiberSim_half_sarcomere_m_state_1_trans_1_param_1", "m_kinetics_1_1_1_1"],
                 ["fs_muscle_stress", "m_stress"],
                 ["time", "time"],
                 ["dt", "dt"]])

    output_file_string = "c:/temp/output_.txt"

    collate_data(sim_file_strings,
                 col_names,
                 output_file_string)





