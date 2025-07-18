import pandas as pd

def exclude_spectra(roi):
    # exclusion criteria
    SNR_min = 25
    FWHM_Cr_max = 0.13
    # open file
    participants = pd.read_csv(f"data/{roi}/{roi}_mrs_participant_IDs.tsv", sep='\t')
    QM_values = pd.read_csv(f"data/{roi}/QM_processed_spectra.tsv", sep='\t')
    # Add a temporary index column
    QM_values['temp_index'] = QM_values.index
    participants['temp_index'] = participants.index
    # Merge on the temporary index column
    QMdf = participants.merge(QM_values, on='temp_index')
    # Drop the temporary index column
    QMdf.drop(columns=['temp_index'], inplace=True)
    # Filter out spectra based on SNR and FWHM criteria
    scanner_freq = 123.25
    bad_fwhm = QMdf["Cr_FWHM"] / scanner_freq > FWHM_Cr_max
    bad_snr = QMdf["Cr_SNR"] < SNR_min
    exclude = QMdf[bad_fwhm | bad_snr][["sub", "ses"]]
    to_exclude = [tuple(map(str, row)) for row in exclude.values]
    return to_exclude

if __name__ == "__main__":
    # Example usage
    a = exclude_spectra('Hipp')