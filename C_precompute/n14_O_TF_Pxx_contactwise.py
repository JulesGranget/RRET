

from A_config.n01_O_params import *
from A_config.n02_O_analysis_functions import *
from A_config.n03_X_manip_data import *


from scipy.stats import mannwhitneyu
from statsmodels.stats.multitest import multipletests







################################
######## EXTRACT POWER ########
################################


def extract_stats_contact_wise(sujet):

    print("COMPUTE STATS", flush=True)

    #### verify if already computed
    path_export = os.path.join(path_precompute, 'TF', 'contact_wise')

    if os.path.exists(os.path.join(path_export, f'{sujet}_df_stat_contacts.xlsx')):
        print(f'{sujet} ALREADY COMPUTED', flush=True)
        return

    #### params
    chanlist, localist = get_chanlist(sujet)

    idx = np.arange(stretch_point_TF)
    inspi_sel = idx <= stretch_point_TF / 2

    band_frex_sel = {band: (frex >= freq[0]) & (frex <= freq[-1])
                    for band, freq in freq_band_dict.items()}
    
    #### load TF
    tf_allcond = {cond : np.load(os.path.join(path_precompute, 'TF', 'session', f'{sujet}_{cond}_tf_allchan_stretch_post.npy')) for cond in conditions}

    #### load resp
    resp_allcond = {cond : np.load(os.path.join(path_precompute, 'RESP', 'session', f'{sujet}_{cond}_stretch_resp_post.npy')) for cond in conditions}

    #### extract inspi i max
    peak_list_allcond = {}
    
    for cond in conditions:

        _peak_list = np.array([np.argmin(resp_allcond[cond][cycle_i][inspi_sel]) for cycle_i in range(resp_allcond[cond].shape[0])])

        if debug:

            for cycle_i in range(resp_allcond[cond].shape[0]):
                plt.plot(resp_allcond[cond][cycle_i])
                plt.scatter(_peak_list[cycle_i], resp_allcond[cond][cycle_i][_peak_list[cycle_i]], color='r')
                plt.show()

        peak_list_allcond[cond] = _peak_list

    #### extract max inspi point OC cond
    print("Pxx OC")
    df_Pxx_peaks_OC = []
    extract_range = 5

    for cond in ['rsp_ctrl', 'oc_ctrl']:

        _pxx_extract_peak = np.zeros((len(freq_band_dict), len(chanlist), tf_allcond[cond].shape[1]))
        _peak_inspi_list = peak_list_allcond[cond]

        for band_i, band in enumerate(freq_band_dict):

            _tf_band = np.median(tf_allcond[cond][:,:,band_frex_sel[band]], axis=2)

            for chan_i in range(_tf_band.shape[0]):

                for cycle_i in range(_tf_band.shape[1]):

                    _pxx = np.median(_tf_band[chan_i, cycle_i, _peak_inspi_list[cycle_i]-extract_range:_peak_inspi_list[cycle_i]+extract_range])
                    _pxx_extract_peak[band_i,chan_i,cycle_i] = _pxx

        xr_dict = {'band' : list(freq_band_dict), 'chan' : chanlist, 'loca' : ('chan', localist), 'cycle_i' : range(tf_allcond[cond].shape[1])}
        _xr = xr.DataArray(data=_pxx_extract_peak, dims=['band', 'chan', 'cycle_i'], coords=xr_dict)
        _df = _xr.to_dataframe(name='Pxx').reset_index()
        _df['sujet'] = [sujet] * _df.shape[0]
        _df['cond'] = [cond] * _df.shape[0]
        df_Pxx_peaks_OC.append(_df)

    df_Pxx_peaks_OC = pd.concat(df_Pxx_peaks_OC)

    #### get stats OC
    print("Stats OC")
    df_stats_OC = []

    for band in freq_band_dict:

        for chan in chanlist:
            
            baseline_val = df_Pxx_peaks_OC.query(f"band == '{band}' and chan == '{chan}' and cond == 'rsp_ctrl'")['Pxx'].values
            cond_val = df_Pxx_peaks_OC.query(f"band == '{band}' and chan == '{chan}' and cond == 'oc_ctrl'")['Pxx'].values

            if debug:

                plt.hist(baseline_val)
                plt.hist(cond_val)
                plt.show()

            stat, pval = mannwhitneyu(baseline_val, cond_val, alternative='two-sided')

            df_stats_OC.append(pd.DataFrame({'sujet' : [sujet], 'factor' : ['OC'], 'band' : [band], 'chan' : [chan], 'stat' : [stat], 'pval' : [pval]}))

    df_stats_OC = pd.concat(df_stats_OC)

    reject, pvals_fdr, _, _ = multipletests(df_stats_OC['pval'].values, alpha=0.05, method='fdr_bh')
    df_stats_OC['pval_corr'] = pvals_fdr

    #### extract CHL cond
    print("Pxx CHL")
    df_Pxx_peaks_CHL = []

    for cond in ['rsp_ctrl', 'rsp_chl']:

        _pxx_extract_peak = np.zeros((len(freq_band_dict), len(chanlist), tf_allcond[cond].shape[1]))

        for band_i, band in enumerate(freq_band_dict):

            _tf_band = np.median(tf_allcond[cond][:,:,band_frex_sel[band]], axis=2)

            for chan_i in range(_tf_band.shape[0]):

                for cycle_i in range(_tf_band.shape[1]):

                    _pxx = np.median(_tf_band[chan_i, cycle_i, inspi_sel])
                    _pxx_extract_peak[band_i,chan_i,cycle_i] = _pxx

        xr_dict = {'band' : list(freq_band_dict), 'chan' : chanlist, 'loca' : ('chan', localist), 'cycle_i' : range(tf_allcond[cond].shape[1])}
        _xr = xr.DataArray(data=_pxx_extract_peak, dims=['band', 'chan', 'cycle_i'], coords=xr_dict)
        _df = _xr.to_dataframe(name='Pxx').reset_index()
        _df['sujet'] = [sujet] * _df.shape[0]
        _df['cond'] = [cond] * _df.shape[0]
        df_Pxx_peaks_CHL.append(_df)

    df_Pxx_peaks_CHL = pd.concat(df_Pxx_peaks_CHL)

    #### get stats CHL
    print("Stats CHL")
    df_stats_CHL = []

    for band in freq_band_dict:

        for chan in chanlist:
            
            baseline_val = df_Pxx_peaks_CHL.query(f"band == '{band}' and chan == '{chan}' and cond == 'rsp_ctrl'")['Pxx'].values
            cond_val = df_Pxx_peaks_CHL.query(f"band == '{band}' and chan == '{chan}' and cond == 'rsp_chl'")['Pxx'].values

            if debug:

                plt.hist(baseline_val)
                plt.hist(cond_val)
                plt.show()

            stat, pval = mannwhitneyu(baseline_val, cond_val, alternative='two-sided')

            df_stats_CHL.append(pd.DataFrame({'sujet' : [sujet], 'factor' : ['CHL'], 'band' : [band], 'chan' : [chan], 'stat' : [stat], 'pval' : [pval]}))

    df_stats_CHL = pd.concat(df_stats_CHL)

    reject, pvals_fdr, _, _ = multipletests(df_stats_CHL['pval'].values, alpha=0.05, method='fdr_bh')
    df_stats_CHL['pval_corr'] = pvals_fdr

    #### export
    df_export_stat = pd.concat([df_stats_OC, df_stats_CHL])
    df_export_stat.to_excel(os.path.join(path_export, f'{sujet}_df_stat_contacts.xlsx'))

    print("done")

    





################################
######## EXECUTE ########
################################


if __name__ == '__main__':
    
    #sujet = sujet_list[1]
    for sujet in sujet_list:

        extract_stats_contact_wise(sujet)




                        