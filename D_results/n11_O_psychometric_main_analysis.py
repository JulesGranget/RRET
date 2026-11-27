



from A_config.n01_O_params import *
from A_config.n02_O_analysis_functions import *
from A_config.n03_X_manip_data import *






################################
######## EXPORT FIG ########
################################

def export_fig_psychometric():

    #### load
    os.chdir(os.path.join(path_precompute, 'PSYCHO', 'df_export')) 
    df_psycho = pd.concat([pd.read_excel(f"{sujet}_df_psycho.xlsx") for sujet in sujet_list])[['sujet', 'cond', 'trial', 'trialUnpleasantness', 'trialAnxiety', 'trialAnxietySource']]
    df_psycho = df_psycho.groupby(['cond', 'sujet', 'trial']).median().reset_index()
    df_psycho = df_psycho.query(f"cond in ['rsp_ctrl', 'rsp_chl']")

    sujet_list_psycho = ['NS131_02', 'NS203', 'NS205', 'NS206', 'NS208',
              'NS211',  'NS213',  'NS215']

    #### generate summary df
    df_psycho_trial_corr = []
    
    for sujet in sujet_list:

        trial_list = df_psycho.query(f"sujet == '{sujet}'")['trial'].unique()

        for trial_i in trial_list:

            if 'rsp_chl' in df_psycho.query(f"sujet == '{sujet}' and trial == {trial_i}")['cond'].values:

                df_psycho_trial_corr.append(df_psycho.query(f"sujet == '{sujet}' and trial == {trial_i} and cond == 'rsp_chl'"))

            else:

                df_psycho_trial_corr.append(df_psycho.query(f"sujet == '{sujet}' and trial == {trial_i} and cond == 'rsp_ctrl'"))

    df_psycho_trial_corr_allsujet = pd.concat(df_psycho_trial_corr)

    df_psycho_2states_allsujet = df_psycho_trial_corr_allsujet.copy()
    df_psycho_2states_allsujet['resp'] = df_psycho_2states_allsujet['cond'].str.split('_').str[1]
    df_psycho_2states_allsujet = df_psycho_2states_allsujet.drop(columns='cond')
    df_psycho_2states_allsujet = pd.melt(df_psycho_2states_allsujet, id_vars=['sujet', 'trial', 'resp'], value_vars=['trialUnpleasantness', 'trialAnxiety', 'trialAnxietySource'], var_name='psychometric', value_name='val')

    df_psycho_trial_corr = []

    for sujet in sujet_list_psycho:

        trial_list = df_psycho.query(f"sujet == '{sujet}'")['trial'].unique()

        for trial_i in trial_list:

            if 'rsp_chl' in df_psycho.query(f"sujet == '{sujet}' and trial == {trial_i}")['cond'].values:

                df_psycho_trial_corr.append(df_psycho.query(f"sujet == '{sujet}' and trial == {trial_i} and cond == 'rsp_chl'"))

            else:

                df_psycho_trial_corr.append(df_psycho.query(f"sujet == '{sujet}' and trial == {trial_i} and cond == 'rsp_ctrl'"))

    df_psycho_trial_corr = pd.concat(df_psycho_trial_corr)

    df_psycho_tidy = pd.melt(df_psycho_trial_corr, id_vars=['cond', 'sujet', 'trial'], value_vars=['trialUnpleasantness', 'trialAnxiety', 'trialAnxietySource'], var_name='psychometric', value_name='val')

    df_psycho_2states = df_psycho_trial_corr.copy()
    df_psycho_2states['resp'] = df_psycho_2states['cond'].str.split('_').str[1]
    df_psycho_2states = df_psycho_2states.drop(columns='cond')
    df_psycho_2states = pd.melt(df_psycho_2states, id_vars=['sujet', 'trial', 'resp'], value_vars=['trialUnpleasantness', 'trialAnxiety', 'trialAnxietySource'], var_name='psychometric', value_name='val')
    df_psycho_med_patientwise = df_psycho_2states.groupby(['sujet', 'resp', 'psychometric']).median('trial').drop(columns='trial').reset_index()

    #### plot
    os.chdir(os.path.join(path_results, 'Psycho')) 

    df_plot = df_psycho_tidy
    g = sns.catplot(data=df_plot, kind='strip', x='sujet', y='val', hue='cond', col='psychometric', dodge=True)
    g.fig.suptitle("alltrial")
    g.fig.subplots_adjust(top=0.90)
    # plt.show()
    g.fig.savefig("psycho_alltrial.png")

    df_plot = df_psycho_tidy
    g = sns.catplot(data=df_plot, kind='bar', dodge=True, x='cond', y='val', col='psychometric')
    g.fig.suptitle("median_trial_allsujet")
    g.fig.subplots_adjust(top=0.90)
    # plt.show()
    g.fig.savefig("psycho_median_trial_allsujet.png")

    df_plot = df_psycho_2states.copy()
    df_plot = df_plot.query(f"psychometric in ['trialUnpleasantness', 'trialAnxiety']")
    df_plot['sujet'] = df_plot['sujet'].replace(sujet_anonym_dict)
    df_plot['psychometric'] = df_plot['psychometric'].replace({'trialUnpleasantness': 'Breathing unpleasantness', 'trialAnxiety': 'Breathing anxiety'})
    df_plot['resp'] = df_plot['resp'].replace({'chl': 'loaded', 'ctrl': 'unloaded'})

    g = sns.catplot(
        data=df_plot,
        kind='bar',
        dodge=True,
        x='sujet',
        y='val',
        hue='resp',
        col='psychometric',
        hue_order=['unloaded', 'loaded'],
        palette={'unloaded': 'black', 'loaded': 'red'}
    )

    g.fig.subplots_adjust(top=0.90)

    g.set_axis_labels("", "VAS 0-10")
    g.set_titles("{col_name}")

    for ax in g.axes.flat:
        ax.tick_params(axis='x', labelsize=16)
        ax.tick_params(axis='y', labelsize=16)
        ax.yaxis.label.set_size(18)
        ax.title.set_size(20)

    if g.legend is not None:
        g.legend.set_title(None)
        for text in g.legend.texts:
            text.set_fontsize(14)

    g.legend.set_bbox_to_anchor((1.01, 0.5))
    g.fig.subplots_adjust(right=0.85)

    # plt.show()
    g.fig.savefig("psycho_median_trial.png")

    df_plot = df_psycho_2states_allsujet.query(f"psychometric == 'trialUnpleasantness'").drop(columns=['psychometric', 'val']).groupby(['sujet', 'resp']).count().reset_index()
    df_plot['sujet'] = df_plot['sujet'].replace(sujet_anonym_dict)
    df_plot['resp'] = df_plot['resp'].replace({'chl': 'loaded', 'ctrl': 'unloaded'})

    g = sns.catplot(
            data=df_plot,
            kind='bar',
            dodge=True,
            x='sujet',
            y='trial',
            hue='resp',
            hue_order=['unloaded', 'loaded'],
            palette={'unloaded': 'black', 'loaded': 'red'}
        )

    g.fig.subplots_adjust(top=0.90)
    
    g.set_axis_labels("", "Blocks (n)")
    g.set_titles("{col_name}")

    for ax in g.axes.flat:
        ax.tick_params(axis='x', labelsize=16)
        ax.tick_params(axis='y', labelsize=16)
        ax.yaxis.label.set_size(18)
        ax.title.set_size(20)

    if g.legend is not None:
        g.legend.set_title(None)
        for text in g.legend.texts:
            text.set_fontsize(14)

    g.legend.set_bbox_to_anchor((1.01, 0.5))
    g.fig.subplots_adjust(right=0.85)

    # plt.show()
    g.fig.savefig("psycho_trial_number.png")


    #### stats
    psychometric_list = ['trialAnxiety', 'trialAnxietySource', 'trialUnpleasantness']

    stat_dict = {}

    for psychometric in psychometric_list:

        _df_stats = df_psycho_med_patientwise.query(f"psychometric == '{psychometric}'")
        stat_val, pval = scipy.stats.wilcoxon(x=_df_stats.query(f"resp == 'chl'")['val'].values, y=_df_stats.query(f"resp == 'ctrl'")['val'].values, alternative='two-sided')

        # _df_stats = df_psycho_tidy.query(f"psychometric == '{psychometric}'")
        # stat_val, pval = scipy.stats.mannwhitneyu(x=_df_stats.query(f"cond == 'rsp_chl'")['val'].values, y=_df_stats.query(f"cond == 'rsp_ctrl'")['val'].values, alternative='two-sided')

        stat_dict[psychometric] = {'stat_val' : stat_val, 'pval' : pval}

    #### patient linked
    df_plot = df_psycho_med_patientwise

    cond_order = ['ctrl', 'chl']
    psychometric_order = ['trialUnpleasantness', 'trialAnxiety', 'trialAnxietySource']

    df_plot['resp'] = pd.Categorical(df_plot['resp'], categories=cond_order, ordered=True)
    df_plot['psychometric'] = pd.Categorical(df_plot['psychometric'], categories=psychometric_order, ordered=True)

    fig, ax = plt.subplots(figsize=(7, 6))

    palette = {'ctrl': 'tab:blue', 'chl': 'tab:orange'}

    sns.barplot(data=df_plot, x='psychometric', y='val', hue='resp', order=psychometric_order, hue_order=cond_order,
        palette=palette, errorbar=None, alpha=0.4, dodge=True, ax=ax)

    psycho_x = {phase: i for i, phase in enumerate(psychometric_order)}

    cond_offset = {'ctrl': -0.2, 'chl': 0.2}

    for (sujet, phase), df_sub in df_plot.groupby(['sujet', 'psychometric'],observed=True):

        df_sub = df_sub.sort_values('resp')

        if df_sub['resp'].nunique() != len(cond_order):
            continue

        x = [psycho_x[phase] + cond_offset[cond] for cond in df_sub['resp']]

        y = df_sub['val'].to_numpy()

        ax.plot(x, y, color='gray', alpha=0.45, linewidth=1, zorder=2)

    for cond in cond_order:

        df_cond = df_plot[df_plot['resp'] == cond]

        x = [psycho_x[phase] + cond_offset[cond] for phase in df_cond['psychometric']]

        ax.scatter(x, df_cond['val'], color=palette[cond], edgecolor='black', linewidth=0.4, s=45, zorder=3)

    ax.set_xlabel('cond')
    ax.set_ylabel('val')
    ax.legend(title='Condition')

    plt.suptitle(f"psychometric")
    plt.tight_layout()

    # plt.show()

    os.chdir(os.path.join(path_results, 'Psycho')) 
    # fig.savefig(f"psycho_patientlinked.png")

    #### patient linked seaborn sauce
    df_plot = df_psycho_med_patientwise.query("psychometric in ['trialAnxiety', 'trialUnpleasantness']").copy()
    df_plot['resp'] = df_plot['resp'].replace({'chl': 'Ch', 'ctrl': 'RB'})
    df_plot['psychometric'] = df_plot['psychometric'].replace({'trialAnxiety': 'Anxiety', 'trialUnpleasantness': 'Unpleasantness'})

    cond_order = ["RB", "Ch"]
    psychometric_order = ["Anxiety", "Unpleasantness"]

    palette = {"RB": "tab:blue", "Ch": "tab:orange"}

    g = sns.catplot(
        data=df_plot,
        kind="bar",
        x="resp",
        y="val",
        hue="resp",
        col="psychometric",
        col_order=psychometric_order,
        order=cond_order,
        estimator=np.median,
        errorbar=None,
        palette=palette,
        alpha=0.4,
        legend=False,
        height=8,
        aspect=0.5
    )

    for psychometric, ax in zip(g.col_names, g.axes.flat):
        sns.pointplot(
            data=df_plot.query("psychometric == @psychometric"),
            x="resp",
            y="val",
            hue="sujet",
            order=cond_order,
            estimator=np.mean,
            errorbar=None,
            palette=["gray"] * df_plot["sujet"].nunique(),
            markers="o",
            markersize=8,
            linestyles="-",
            linewidth=2,
            alpha=0.7,
            legend=False,
            ax=ax
        )

        # significance
        stat_key = {'Anxiety': 'trialAnxiety', 'Unpleasantness': 'trialUnpleasantness'}[psychometric]
        pval = stat_dict[stat_key]['pval']

        if pval < 0.001:
            sig = "***"
        elif pval < 0.01:
            sig = "**"
        elif pval < 0.05:
            sig = "*"
        else:
            sig = "ns"

        y = 8.5
        h = 0.2
        ax.plot([0, 0, 1, 1], [y, y+h, y+h, y], c="black", lw=1.5)
        ax.text(0.5, y+h+0.05, sig, ha="center", va="bottom", fontsize=18)

    g.set_axis_labels("", "Value")
    g.set_titles("{col_name}")
    g.set(ylim=(0, 10))

    for ax in g.axes.flat:
        ax.xaxis.label.set_size(20)
        ax.yaxis.label.set_size(20)
        ax.tick_params(axis="x", labelsize=20)
        ax.tick_params(axis="y", labelsize=20)

    g.axes.flat[0].set_title("Anxiety", fontsize=20)
    g.axes.flat[1].set_title("Unpleasantness", fontsize=20)

    # plt.show()

    os.chdir(os.path.join(path_results, 'Psycho')) 
    g.savefig(f"Psycho_res_allpatient.png")
    df_plot.to_excel(f"Psycho_res_allpatient.xlsx")
    g.savefig(os.path.join(path_paper_figure_export, f"fig02e_psycho.svg"))

    
        



################################
######## EXECUTE ########
################################


if __name__ == '__main__':

    export_fig_psychometric()

    
    






















    


    


















