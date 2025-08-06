import pandas as pd
from MRS_QC import exclude_spectra
import os
import numpy as np

class MRSResults:
    """
    Class for storing MRS results and matching them to participant data.
    """
    def __init__(self, voi, exclude=None, remove_outliers=True):
        """
        Initialise the class with the VOI name and the path to the results file.
        Parameters
        ----------
        `voi` : str 
            Name of the volume of interest. Either `ACC` of `Hipp`. 
        Attributes
        ----------
        `results_path` : str
            Path to the results file. Accessed based on the name of voi supplied.
        `results` : pd.DataFrame
            Dataframe containing the results of MRS analysis.
        """
        self.voi = voi
        self._results_path = f"data/{self.voi}/A_TissCorrWaterScaled_Voxel_1_Basis_1.tsv"
        self.exclude = exclude
        self.remove_outliers = remove_outliers

    @property
    def results(self):
        """
        Match the anonymised results to the participant numbers and then obtain randomisation information data.

        Attributes
        ----------
        `participant_list` : str
            Path to a .tsv file containing participant numbers where lines containing participant ID and session number correspond to their results in the same line in the results file.
        `participant_data` : str
            Path to a .tsv file containing participant data. This should contain randomisation information so the script can identify if at a given session number the participant was given drug or placebo.   
        
        Returns
        -------
        pd.DataFrame
        """
        
        results = pd.read_csv(self._results_path, sep='\t')
        participants = pd.read_csv(f"data/{self.voi}/{self.voi}_mrs_participant_IDs.tsv", sep='\t')
        # Add a temporary index column
        results['temp_index'] = results.index
        participants['temp_index'] = participants.index
        
        # Merge on the temporary index column
        self._results_matched = participants.merge(results, on='temp_index')

        # Drop the temporary index column
        self._results_matched.drop(columns=['temp_index'], inplace=True)

        # exclude participants if specified
        if self.exclude is not None:
            for sub, ses in self.exclude:
                self._results_matched = self._results_matched[
                    ~(
                        (self._results_matched['sub'].astype(str) == str(sub)) &
                        (self._results_matched['ses'].astype(str) == str(ses))
                    )
                ]

        self._results_matched['dosing'] = None
        # Get randomisation data
        randomisation_data = pd.read_csv("data/participants.tsv", sep='\t')
        for idx in self._results_matched.index:
            col = f"{self._results_matched['ses'][idx]}_dosing"
            self._results_matched.loc[idx, 'dosing'] = randomisation_data[randomisation_data['participant_id'] == self._results_matched['sub'][idx]][col].values[0]
            self._results_matched.loc[idx, 'pathology'] = randomisation_data[randomisation_data['participant_id'] == self._results_matched['sub'][idx]]['pathology'].values[0]

        return self._results_matched
    
    @results.setter
    def results(self, value):
        self._results_matched = value

    # Function to detect outliers using IQR
    def detect_low_outliers_iqr(self, data):
        Q1 = data.quantile(0.25)
        Q3 = data.quantile(0.75)
        IQR = Q3 - Q1
        lower_bound = Q1 - 1.5 * IQR
        upper_bound = Q3 + 1.5 * IQR
        return (data < lower_bound) | (data > upper_bound)

    def metabolite_values(self, metabolite:str, exclude_single_session:bool=False):
        """
        Clean the data by removing single session participants.
        Parameters
        ----------
        `metabolite` : str
            Name of the metabolite to be extracted from the results file. Either `Glu` or `Glx`, but others outputted by Osprey will work too, idc.
        """
        metabolite_values = self.results[['sub', 'ses', 'pathology', 'dosing', metabolite]]
        
        # Remove outliers (before any reshaping)
        if self.remove_outliers:
            outliers = self.detect_low_outliers_iqr(metabolite_values[metabolite])
            if outliers.any():
                print(f"Outliers detected in {metabolite} values for {self.voi}:")
                print(metabolite_values[outliers])
                metabolite_values = metabolite_values[~outliers]
            else:
                print(f"No outliers detected in {metabolite} values for {self.voi}.")
        else:
            print(f"Outliers not removed for {metabolite} values for {self.voi}.")

        if exclude_single_session: # Drop participants with only one session
            metabolite_values = metabolite_values.pivot_table(index=['sub', 'pathology'], columns=['dosing'], values=metabolite, aggfunc='first').reset_index()
            metabolite_values.dropna(inplace=True)
            # back into the old shape
            metabolite_values = metabolite_values.melt(id_vars=['sub', 'pathology'], value_vars=['drug', 'placebo'], var_name='dosing')
        else:
            metabolite_values = metabolite_values.rename(columns={metabolite: 'value'})
        
        if not os.path.exists(f"output/{self.voi}"):
            os.makedirs(f"output/{self.voi}")
        metabolite_values.to_csv(f"output/{self.voi}/{self.voi}_{metabolite}_values.tsv", sep='\t', index=False)

        return metabolite_values
    
if __name__ == "__main__":
    voi = 'ACC' # change for 'Hipp' or 'ACC'
    metabolite = 'Glu' # change for 'Glu' or 'Glx'

    # find out which scans to exclude
    QM_exclude = exclude_spectra(voi)
    exclude_visual_df = pd.read_csv(f"data/{voi}/{voi}_exclude_visual_inspection.csv", sep=',')
    exclude_visual = [tuple(map(str, row)) for row in exclude_visual_df.values]
    # join excluded participants
    exclude = QM_exclude + exclude_visual

    mrs_results = MRSResults(voi, exclude=exclude, remove_outliers=True)
    # get data
    mrs_results.metabolite_values(metabolite=metabolite, exclude_single_session=False)

    