import pandas as pd
from MRS_QC import exclude_spectra
import os

class MRSResults:
    """
    Class for storing MRS results and matching them to participant data.
    """
    def __init__(self, voi, exclude=None):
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
                print(f"Excluding participant {sub} session {ses}")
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

    def metabolite_values(self, metabolite:str):
        """
        Clean the data by removing single session participants.
        Parameters
        ----------
        `metabolite` : str
            Name of the metabolite to be extracted from the results file. Either `Glu` or `Glx`, but others outputted by Osprey will work too, idc.
        """
        metabolite_values = self.results[['sub', 'ses', 'pathology', 'dosing', metabolite]]
        if os.path.exists(f"output/{self.voi}")==False:
            os.makedirs(f"output/{self.voi}")
        metabolite_values.to_csv(f"output/{self.voi}/{self.voi}_{metabolite}_values.tsv", sep='\t', index=False)

        return metabolite_values
    
if __name__ == "__main__":
    ACC_exclude = exclude_spectra('ACC')
    Hipp_exclude = exclude_spectra('Hipp')
    # Glu
    # MRSResults("ACC", exclude=ACC_exclude).metabolite_values(metabolite='Glu')
    MRSResults("Hipp", exclude=Hipp_exclude).metabolite_values(metabolite='Glu')
    # Glx
    # MRSResults("ACC", exclude=ACC_exclude).metabolite_values(metabolite='Glx')
    # MRSResults("Hipp", exclude=Hipp_exclude).metabolite_values(metabolite='Glx')
    