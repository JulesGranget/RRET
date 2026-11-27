



from A_config.n01_O_params import *
from A_config.n02_O_analysis_functions import *
from A_config.n03_X_manip_data import *


from statsmodels.stats.anova import AnovaRM
import pingouin as pg
import statsmodels.formula.api as smf




########################################
######## PLOT RESPI MEAN ########
########################################


def export_allcycles_fig_for_allcond():

    #### load
    df_resp_allsujet_list = []

    for sujet in sujet_list:

        if sujet == 'NS215':

            path_respfeatures_sujet = os.path.join(path_precompute, 'RESP', 'respfeatures', f"{sujet}_cycles_info_cleaned.xlsx")
            df_resp_cycle_cleaned_sujet = pd.read_excel(path_respfeatures_sujet)
            df_resp_cycle_cleaned_sujet['sujet'] = df_resp_cycle_cleaned_sujet.shape[0] * [sujet]
            max_val_load = df_resp_cycle_cleaned_sujet[['challengeLoadMagInh', 'challengeLoadMagExh']].values.max(axis=1)
            df_resp_cycle_cleaned_sujet['challengeLoadMag'] = max_val_load
            df_resp_cycle_cleaned_sujet = df_resp_cycle_cleaned_sujet.drop(columns=['challengeLoadMagInh', 'challengeLoadMagExh'])
            df_resp_allsujet_list.append(df_resp_cycle_cleaned_sujet)

        else:

            path_respfeatures_sujet = os.path.join(path_precompute, 'RESP', 'respfeatures', f"{sujet}_cycles_info_cleaned.xlsx")
            df_resp_cycle_cleaned_sujet = pd.read_excel(path_respfeatures_sujet)
            df_resp_cycle_cleaned_sujet['sujet'] = df_resp_cycle_cleaned_sujet.shape[0] * [sujet]
            df_resp_allsujet_list.append(df_resp_cycle_cleaned_sujet)

    df_resp_allsujet = pd.concat(df_resp_allsujet_list)
    df_resp_allsujet = df_resp_allsujet.fillna(21) # fill NaN challengeO2conc no values
    df_resp_allsujet = df_resp_allsujet.query(f"isGoodBreath == 1 and challengeO2conc == 21")

    #### sort 4 conds
    df_control_count = df_resp_allsujet.query(f"isControl == 1 and isChallenge == 0 ").groupby(['sujet', 'occlusionType']).size().reset_index(name='ctrl')
    df_chl_BOTH_count = df_resp_allsujet.query(f"isControl == 0 and isChallenge == 1 ").groupby(['sujet', 'occlusionType']).size().reset_index(name='chl_BOTH')
    df_chl_MECA_count = df_resp_allsujet.query(f"isControl == 0 and isChallenge == 1 and challengeLoadMag != 0 and challengeCO2conc == 0").groupby(['sujet', 'occlusionType']).size().reset_index(name='chl_MECA')
    df_chl_CO2_count = df_resp_allsujet.query(f"isControl == 0 and isChallenge == 1 and challengeLoadMag == 0 and challengeCO2conc != 0").groupby(['sujet', 'occlusionType']).size().reset_index(name='chl_CO2')
    
    df_count_all_OC = df_control_count
    keys = ['sujet', 'occlusionType']
    df_count_all_OC = df_count_all_OC.merge(df_chl_MECA_count, on=keys, how='outer')
    df_count_all_OC = df_count_all_OC.merge(df_chl_CO2_count, on=keys, how='outer')
    df_count_all_OC = df_count_all_OC.merge(df_chl_BOTH_count, on=keys, how='outer')

    df_count_all_OC = pd.melt(df_count_all_OC, id_vars=keys, value_vars=['ctrl', 'chl_BOTH', 'chl_MECA', 'chl_CO2'], value_name='count', var_name='cond')

    # occlusionType	:  0 no occlusion, 1 control occulusion, 2 occlusion
    df_count_all_OC = df_count_all_OC.query(f"occlusionType != 1")

    df_plot_allOCtogether = df_count_all_OC.groupby(['sujet', 'cond']).sum('count').reset_index()

    #### plot 
    path_export_plot = os.path.join(path_results, 'respi', 'count_cycles')

    g = sns.catplot(kind='bar', data=df_count_all_OC, x='sujet', y="count", hue='occlusionType', col='cond', sharey=False)
    for ax in g.axes.flat:
        ax.set_xticklabels(ax.get_xticklabels(), rotation=45, ha='right')
        ax.axhline(10, color='red', linestyle='-', linewidth=1)
    g.savefig(os.path.join(path_export_plot, f"count_cycle_allcond_allpatient_allOC.png"))
    # plt.show()

    df_plot = df_count_all_OC.query(f"cond in ['ctrl', 'chl_BOTH']")
    df_plot['sujet'] = df_plot['sujet'].replace(sujet_anonym_dict)
    df_plot['cond'] = df_plot['cond'].replace({'ctrl' : 'unloaded', 'chl_BOTH' : 'loaded'})
    df_plot = df_plot.rename(columns={'occlusionType' : 'occlusion'})
    df_plot['occlusion'] = df_plot['occlusion'].replace({0 : 'no occlusion', 2 : 'occlusion'})

    g = sns.catplot(kind='bar', data=df_plot, x='sujet', y="count", hue='occlusion', col='cond', sharey=False)
    g.savefig(os.path.join(path_paper_figure_supp_export, f"count_OC_allpatient.png"))
    # plt.show()

    print(df_plot.query(f"occlusion == 'occlusion'").groupby("cond").median('count'))


    plt.close('all')

    #### supp figure
    df_resp_allsujet.groupby(['sujet', 'trial']).count().reset_index()[['sujet', 'trial']].groupby('sujet').count()

    # df_resp_allsujet[['sujet', 'isChallenge', 'trial', 'breathIdx']].groupby(['sujet', 'isChallenge', 'trial']).count().reset_index().query(f"sujet == 'NS215'")
    # df_resp_allsujet.groupby(['sujet', 'isChallenge', 'trial']).count().reset_index()[['sujet', 'trial', 'isChallenge']].groupby(['sujet', 'isChallenge']).count()

    df_count_trial = df_resp_allsujet[['sujet', 'isChallenge', 'trial', 'breathIdx']].groupby(['sujet', 'isChallenge', 'trial']).count().reset_index()

    df_plot = df_count_trial.groupby(['sujet', 'trial']).count().reset_index().groupby('sujet').count().reset_index()
    df_plot['sujet'] = df_plot['sujet'].replace(sujet_anonym_dict)
    sns.catplot(df_plot, kind='bar', x='sujet', y='trial')
    plt.savefig(os.path.join(path_paper_figure_supp_export, f"count_block.png"))
    # plt.show()

    df_count_trial_relabeled = []

    for sujet in sujet_list:

        trial_list = df_count_trial.query(f"sujet == '{sujet}'")['trial'].unique()

        for trial_i in trial_list:

            if df_count_trial.query(f"sujet == '{sujet}' and trial == {trial_i}").shape[0] == 1:
                df_count_trial_relabeled.append(df_count_trial.query(f"sujet == '{sujet}' and trial == {trial_i}"))
            else:
                df_count_trial_relabeled.append(df_count_trial.query(f"sujet == '{sujet}' and trial == {trial_i} and isChallenge == 1"))

    df_count_trial_relabeled = pd.concat(df_count_trial_relabeled)
    df_count_trial_relabeled = df_count_trial_relabeled.groupby(['sujet', 'isChallenge']).count().reset_index()[['sujet', 'isChallenge', 'trial']]

    df_plot = df_count_trial_relabeled.pivot(index='sujet', columns='isChallenge', values='trial').fillna(0)

    ax = df_plot.plot(kind='bar', stacked=True, figsize=(6,6))
    ax.set_xlabel('Sujet')
    ax.set_ylabel('Number of trials')
    ax.legend(title='isChallenge')
    plt.xticks(rotation=90)
    plt.tight_layout()
    plt.savefig(os.path.join(path_results, 'protocol', f"count_block.png"))
    # plt.show()







#sujet = sujet_list[0]
def export_resp_mean(sujet):

    #### load
    os.chdir(os.path.join(path_precompute, 'RESP', 'session'))
    
    cycles_allcond = {}
    
    for cond in conditions:

        cycles_allcond[cond] = np.load(f"{sujet}_{cond}_stretch_resp_post.npy")
    
    #### plot all cycles
    os.chdir(os.path.join(path_results, 'respi', 'session'))

    time_vec = np.arange(stretch_point_TF)

    for cond in conditions:
    
        data_plot = cycles_allcond[cond]
        fig_resp_control, ax = plt.subplots()
        for cycle_i in range(data_plot.shape[0]):  
            plt.plot(time_vec, data_plot[cycle_i])
        plt.title(f"{sujet} / {cond} / n:{data_plot.shape[0]}")
        plt.tight_layout()
        # plt.show()
        fig_resp_control.savefig(f"{sujet}_{cond}_allcycles.jpeg")

        plt.close('all')

    
    #### plot mean
    os.chdir(os.path.join(path_results, 'respi', 'session'))

    time_vec = np.arange(stretch_point_TF)

    label_line_cond_dict = {'rsp_ctrl' : {'linestyle' : '--', 'color' : 'r'}, 
                            'rsp_chl' : {'linestyle' : '-', 'color' : 'r'},
                            'oc_ctrl' : {'linestyle' : '--', 'color' : 'b'},
                            'oc_chl' : {'linestyle' : '-', 'color' : 'b'}
                            }

    fig_summary_mean, ax = plt.subplots()
    for cond in conditions:
        data_plot = cycles_allcond[cond]
        plt.plot(time_vec, np.median(data_plot, axis=0), label=f"{cond} {data_plot.shape[0]}", linestyle=label_line_cond_dict[cond]['linestyle'], color=label_line_cond_dict[cond]['color'])
    plt.title(f"{sujet} median allcond")
    plt.legend()
    plt.tight_layout()
    # plt.show()
    fig_summary_mean.savefig(f"summary_{sujet}.jpeg")

    if sujet == 'NS131_02':

        os.chdir(os.path.join(path_results, 'figure_paper'))

        vlim = []

        for cond in conditions:

            _med = np.median(cycles_allcond[cond], axis=0)
            vlim.append([_med.min(), _med.max()])

        vmin, vmax = np.array(vlim)[:,0].min()+np.array(vlim)[:,0].min()*0.1, np.array(vlim)[:,1].max() + np.array(vlim)[:,1].max()*0.1

        fig_summary_mean, ax = plt.subplots(figsize=(7,5))
        for cond in conditions:
            data_plot = cycles_allcond[cond]
            plt.plot(time_vec, np.median(data_plot, axis=0), label=f"{conditions_corresp[cond]} c({data_plot.shape[0]})", linestyle=label_line_cond_dict[cond]['linestyle'], color=label_line_cond_dict[cond]['color'])

        ax.tick_params(axis="x", labelsize=12)
        ax.tick_params(axis="y", labelsize=12)

        ax.vlines(int(stretch_point_TF/2), ymin=vmin, ymax=vmax, color='k')

        ax.set_ylabel('r-zscore', fontsize=16)
        ax.set_xlabel('phase', fontsize=16)

        plt.ylim(vmin, vmax)

        plt.title(f"patient {sujet_anonym_dict[sujet]} median allcond")
        plt.legend()
        plt.tight_layout()

        # plt.show()
        fig_summary_mean.savefig(f"fig02a_patient_example_{sujet}.svg")

    plt.close('all')





    


def export_respi_allsujet():

    resp_data = np.zeros((len(sujet_list), len(conditions), stretch_point_TF))

    path_extract_data = os.path.join(path_precompute, 'RESP', 'session')

    for sujet_i, sujet in enumerate(sujet_list):

        _sujet_allcycles = []
                
        for cond_i, cond in enumerate(conditions):

            file_name = f"{sujet}_{cond}_stretch_resp_post.npy"
            _sujet_cond_allcycles = np.load(os.path.join(path_extract_data, file_name))
            _sujet_allcycles.append(_sujet_cond_allcycles)

        _sujet_allcycles = np.concat(_sujet_allcycles)
        _med = np.median(_sujet_allcycles)
        _mad = np.median(np.abs(_sujet_allcycles - _med))

        for cond_i, cond in enumerate(conditions):

            file_name = f"{sujet}_{cond}_stretch_resp_post.npy"
            _sujet_cond_allcycles = np.load(os.path.join(path_extract_data, file_name))
            _rzscore = (_sujet_cond_allcycles - _med) * 0.6745 / _mad
            resp_data[sujet_i,cond_i] = np.median(_rzscore, axis=0)

    #### stats
    respfeatures = pd.concat([pd.read_excel(os.path.join(path_precompute, 'RESP', 'respfeatures', f'{sujet}_respfeatures_cleaned_label.xlsx')) for sujet in sujet_list])
    respfeatures = respfeatures[['sujet', 'cond', 'inspi_volume', 'expi_volume', 'cycle_duration']]
    
    df_stats_resp = []

    for resp_metric in ['inspi_volume', 'expi_volume', 'cycle_duration']:

        aov = pg.rm_anova(data=respfeatures[['sujet', 'cond', resp_metric]], dv=resp_metric, within="cond", subject="sujet", detailed=True)
        posthoc = pg.pairwise_tests(data=respfeatures, dv=resp_metric, within="cond", subject="sujet", parametric=False, padjust="holm")
        posthoc['pre_hoc'] = ['rmANOVA'] * posthoc.shape[0]
        posthoc['pre_hoc_stat'] = [aov['F'].iloc[0]] * posthoc.shape[0]
        posthoc['pre_hoc_pval'] = [aov["p_unc"].iloc[0]] * posthoc.shape[0]
        posthoc['cond'] = [resp_metric] * posthoc.shape[0]
        df_stats_resp.append(posthoc)
    
    df_stats_resp = pd.concat(df_stats_resp)

    #### plot supplementary
    cond_order = ["rsp_ctrl", "rsp_chl", "oc_ctrl", "oc_chl"]

    cond_labels = {"rsp_ctrl": "Rb", "rsp_chl":  "Ch", "oc_ctrl":  "O", "oc_chl":   "O+Ch"}

    param_info = {"inspi_volume":   "Inspiratory volume (L)", "expi_volume":    "Expiratory volume (L)", "cycle_duration": "Cycle duration (s)"}

    df_plot = respfeatures.groupby(["sujet", "cond"], as_index=False)[["inspi_volume", "expi_volume", "cycle_duration"]].median()


    def p_to_stars(p):
        if p < 0.001:
            return "***"
        elif p < 0.01:
            return "**"
        elif p < 0.05:
            return "*"
        return "ns"

    fig, axes = plt.subplots(1, 3, figsize=(15, 5))

    for ax, param in zip(axes, param_info):

        #### long format for current variable
        _df = df_plot[["sujet", "cond", param]].copy()

        #### boxplot
        sns.boxplot(data=_df, x="cond", y=param, order=cond_order, ax=ax, showfliers=False, width=0.55, color="white", linewidth=1.5)

        #### individual subjects
        sns.stripplot(data=_df, x="cond", y=param, order=cond_order, ax=ax, color="black", size=6, jitter=0.08, alpha=0.8)

        #### paired subject lines
        for sujet in _df["sujet"].unique():

            df_s = _df[_df["sujet"] == sujet].set_index("cond").reindex(cond_order)

            ax.plot(np.arange(len(cond_order)), df_s[param], color="grey", alpha=0.35, linewidth=1, zorder=0)

        ax.set_xlabel("")
        ax.set_ylabel(param_info[param], fontsize=15)

        ax.set_xticks(range(len(cond_order)))
        ax.set_xticklabels([cond_labels[c] for c in cond_order], fontsize=12)

        ax.tick_params(axis="y", labelsize=12)


        #### significance
        df_stat = df_stats_resp[
            (df_stats_resp["cond"] == param) &
            (df_stats_resp["p_corr"] < 0.05)
        ].copy()

        if len(df_stat) > 0:

            ymin, ymax = ax.get_ylim()
            yrange = ymax - ymin

            y = ymax + 0.05 * yrange
            h = 0.025 * yrange

            for _, row in df_stat.iterrows():

                x1 = cond_order.index(row["A"])
                x2 = cond_order.index(row["B"])

                ax.plot(
                    [x1, x1, x2, x2],
                    [y, y+h, y+h, y],
                    color="black",
                    linewidth=1.2
                )

                ax.text(
                    (x1+x2)/2,
                    y+h,
                    p_to_stars(row["p_corr"]),
                    ha="center",
                    va="bottom",
                    fontsize=14
                )

                y += 0.10 * yrange

            ax.set_ylim(ymin, y + 0.05 * yrange)


    sns.despine()

    plt.tight_layout()
    # plt.show()

    fig.savefig(os.path.join(path_results, 'figure_paper', 'supplementary', 'resp_features.png'))

    #### plot
    time_vec = np.arange(stretch_point_TF)
    label_line_cond_dict = {'rsp_ctrl' : {'linestyle' : '--', 'color' : 'r'}, 
                            'rsp_chl' : {'linestyle' : '-', 'color' : 'r'},
                            'oc_ctrl' : {'linestyle' : '--', 'color' : 'b'},
                            'oc_chl' : {'linestyle' : '-', 'color' : 'b'}
                            }

    lmin_cond, lmax_cond = [], []

    for cond_i, cond in enumerate(conditions):

        lmin_cond.append(resp_data[:,cond_i].min())
        lmax_cond.append(resp_data[:,cond_i].max()) 

    lmin, lmax = np.array(lmin_cond).min(), np.array(lmax_cond).max()

    #### allsujet
    fig_cond_allsujet, axs = plt.subplots(ncols=len(conditions), figsize=(25,5))

    #cond = 'VS'
    for cond_i, cond in enumerate(conditions):

        ax = axs[cond_i]

        for sujet_i, sujet in enumerate(sujet_list):

            ax.plot(time_vec, resp_data[sujet_i,cond_i])

        ax.vlines(stretch_point_TF/2, ymin=lmin, ymax=lmax, color='r')
        ax.set_title(f'{cond}')

    plt.suptitle('allsujet')

    # fig_cond_allsujet.show()

    os.chdir(os.path.join(path_results, 'respi', 'plot_median'))
    fig_cond_allsujet.savefig(f"allsujet_respi_median.png")

    plt.close('all')

    #### median
    ymin, ymax = [], []

    for cond_i, cond in enumerate(conditions):

        ymin.append(np.median(resp_data[:,cond_i], axis=0).min())
        ymax.append(np.median(resp_data[:,cond_i], axis=0).max())

    ymin, ymax = np.array(ymin).min()+np.array(ymin).min()/10, np.array(ymax).max()+np.array(ymax).max()/10

    fig_median, ax = plt.subplots(figsize=(7,5))

    #cond = 'VS'
    for cond_i, cond in enumerate(conditions):

        ax.plot(time_vec, np.median(resp_data[:,cond_i], axis=0), color=label_line_cond_dict[cond]['color'], linestyle=label_line_cond_dict[cond]['linestyle'], label=f"{conditions_corresp[cond]}")

    ax.vlines(stretch_point_TF/2, ymin=ymin, ymax=ymax, color='k')

    ax.tick_params(axis="x", labelsize=12)
    ax.tick_params(axis="y", labelsize=12)

    ax.set_ylabel('r-zscore', fontsize=16)
    ax.set_xlabel('phase', fontsize=16)
    
    plt.ylim(ymin, ymax)
    plt.title('median')
    plt.tight_layout()
    plt.legend()

    # fig_median.show()

    os.chdir(os.path.join(path_results, 'respi', 'plot_median'))
    fig_median.savefig(f"respi_median.png")

    fig_median.savefig(os.path.join(path_paper_figure_export, f"fig02b_respi_median.svg"))

    
    





################################
######## CO2 ########
################################

def export_CO2_res():

    #### load
    os.chdir(os.path.join(path_precompute, 'RESP', 'respfeatures')) 
    df_respfeatures = pd.concat([pd.read_excel(f"{sujet}_respfeatures_cleaned_label.xlsx") for sujet in sujet_list])[['sujet', 'cond', 'etCO2']]
    df_respfeatures = df_respfeatures.query(f"cond in ['rsp_ctrl', 'rsp_chl']")

    #### stats
    stat, pval = scipy.stats.wilcoxon(x=df_respfeatures.query(f"cond == 'rsp_chl'").groupby('sujet').median('etCO2')['etCO2'].values, 
                                      y=df_respfeatures.query(f"cond == 'rsp_ctrl'").groupby('sujet').median('etCO2')['etCO2'].values, alternative='two-sided')

    # one mean etCO2 per subject and condition
    df_sub = df_respfeatures.groupby(["sujet", "cond"], as_index=False)["etCO2"].mean()

    conds = ["rsp_ctrl", "rsp_chl"]
    labels = ["R", "Ch"]
    x = np.arange(2)

    fig, ax = plt.subplots(figsize=(4, 6))

    # group means
    means = df_sub.groupby("cond")["etCO2"].mean().reindex(conds)
    ax.bar(x, means, width=0.8, alpha=0.5)

    # paired individual subjects
    df_wide = df_sub.pivot(index="sujet", columns="cond", values="etCO2")

    for sujet, row in df_wide.iterrows():
        if row[conds].notna().all():
            ax.plot(x, row[conds].values, "-o", alpha=0.6, linewidth=1.5, markersize=6)

    ax.set_xticks(x)
    ax.set_xticklabels(labels, fontsize=20)
    ax.set_ylabel(r"etCO$_2$ (%)", fontsize=22)
    ax.tick_params(axis="y", labelsize=16)
    ax.set_title("Hypercapnia", fontsize=26)
    plt.tight_layout()

    # plt.show()

    os.chdir(os.path.join(path_results, 'respi', 'rf_analysis')) 
    fig.savefig(f"etCO2.png")
    fig.savefig(os.path.join(path_paper_figure_export, f"fig02e_etCO2.svg"))








################################
######## EXECUTE ########
################################


if __name__ == '__main__':

    export_allcycles_fig_for_allcond()

    for sujet in sujet_list:

        export_resp_mean(sujet)

    export_respi_allsujet()

    export_CO2_res()
    



                        