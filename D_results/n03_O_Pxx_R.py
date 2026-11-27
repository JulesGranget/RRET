



from A_config.n01_O_params import *
from A_config.n02_O_analysis_functions import *
from A_config.n03_X_manip_data import *


import plotly.express as px
from plotly.subplots import make_subplots


from reportlab.lib import colors
from reportlab.lib.pagesizes import landscape, letter
from reportlab.lib.styles import getSampleStyleSheet, ParagraphStyle
from reportlab.lib.enums import TA_CENTER
from reportlab.platypus import SimpleDocTemplate, Table, TableStyle, Paragraph, Spacer, PageBreak
from reportlab.lib.units import inch







################################
######## GENERATE ALLDF ########
################################

def generate_all_df_Pxx_wholecycle():

    phase_cycle_list = ['inspi', 'expi']

    path_load_LMM_res = os.path.join(path_results, 'LMM', 'df')

    df_R_Pxx = []

    for phase_cycle in phase_cycle_list:

        for band in freq_band_dict:

            for ROI in ROI_short_list:

                _df = pd.read_excel(os.path.join(path_load_LMM_res, f"RES_{band}_{phase_cycle}_{ROI}_Pxx.xlsx"))
                _df_add = pd.concat([pd.DataFrame({'phase_cycle' : [phase_cycle]*_df.shape[0], 'band' : [band]*_df.shape[0], 'ROI' : [ROI]*_df.shape[0]}), _df[['term', 'estimate', 'p.value', 'std.error']]], axis=1)
                
                df_R_Pxx.append(_df_add)

    df_R_Pxx = pd.concat(df_R_Pxx)
    df_R_Pxx = df_R_Pxx.rename(columns={'p.value' : 'pvalue', 'std.error' : 'std_error'})

    return df_R_Pxx




def generate_all_df_Pxx_MECACO2():

    phase_cycle_list = ['inspi', 'expi']

    os.chdir(os.path.join(path_results, 'LMM', 'df'))

    df_R_Pxx = []

    for phase_cycle in phase_cycle_list:

        for band in freq_band_dict:

            for ROI in ROI_short_list_MECACO2:

                _df = pd.read_excel(f"MECACO2_{band}_{phase_cycle}_{ROI}_LMM.xlsx")
                _df_add = pd.concat([pd.DataFrame({'phase_cycle' : [phase_cycle]*_df.shape[0], 'band' : [band]*_df.shape[0], 'ROI' : [ROI]*_df.shape[0]}), _df[['term', 'estimate', 'p.value']]], axis=1)
                
                df_R_Pxx.append(_df_add)

    df_R_Pxx = pd.concat(df_R_Pxx)
    df_R_Pxx = df_R_Pxx.rename(columns={'p.value' : 'pvalue'})

    return df_R_Pxx


    


def generate_all_df_Pxx_MECACO2_REG():

    phase_cycle_list = ['inspi', 'expi']

    os.chdir(os.path.join(path_results, 'LMM', 'MECACO2', 'df'))

    df_R_Pxx = []

    for phase_cycle in phase_cycle_list:

        for band in freq_band_dict:

            for ROI in ROI_short_list_MECACO2:

                _df = pd.read_excel(f"RES_{phase_cycle}_{band}_{ROI}_Pxx_OC_LMM.xlsx")
                _df_add = pd.concat([pd.DataFrame({'phase_cycle' : [phase_cycle]*_df.shape[0], 'band' : [band]*_df.shape[0], 'ROI' : [ROI]*_df.shape[0]}), _df[['term', 'estimate', 'p.value', 'std.error']]], axis=1)
                
                df_R_Pxx.append(_df_add)

    df_R_Pxx = pd.concat(df_R_Pxx)
    df_R_Pxx = df_R_Pxx.rename(columns={'p.value' : 'pvalue'})

    return df_R_Pxx


    





def p_to_stars(p):
    if p < 0.001:
        return '***'
    elif p < 0.01:
        return '**'
    elif p < 0.05:
        return '*'
    else:
        return ''












########################
######## PXX ########
########################




def export_res_Pxx_general():

    #### load df
    df_R_Pxx = generate_all_df_Pxx_wholecycle()
    df_R_Pxx.to_excel(os.path.join(path_results, 'figure_paper', 'df', 'fig04.xlsx'))

    df_loca_allsujet = get_df_loca_allsujet()

    label_name_nsujet = {}
    
    for ROI in ROI_short_list:

        _nsujet = df_loca_allsujet.query(f"loca == '{ROI}'")['sujet'].unique().size
        label_name_nsujet[ROI] = f"{ROI} s({_nsujet})"

    for ROI in ROI_short_list:
        df_R_Pxx['ROI'] = df_R_Pxx['ROI'].replace({ROI: label_name_nsujet[ROI]})

    df_ROI_scount = df_loca_allsujet.groupby('loca').nunique('sujet')['sujet'].reset_index(name='count')

    for ROI in ROI_short_list:
        df_ROI_scount['loca'] = df_ROI_scount['loca'].replace({ROI: label_name_nsujet[ROI]})

    localist_thresh = df_ROI_scount.query(f"count >= {sujet_thresh}")['loca'].values.tolist()

    ROI_plot_short_list = []

    for _ROI_thresh in localist_thresh:
        for _ROI_short in ROI_short_list:
            if _ROI_thresh.find(_ROI_short) != -1:
                ROI_plot_short_list.append(_ROI_thresh)

    


    #### main plot
        #### inspi/expi
    df_main_plot = df_R_Pxx.copy()
    df_main_plot['term'] = df_main_plot['term'].replace({'respoc' : 'Occlusion', 'statechl' : 'Loading', 'respoc:statechl' : 'Occlusion * Loading'})

    # color_map = {
    #     "inspi": "#1f77b4",
    #     "expi":  "#d62728" 
    # }

    color_map = {
        "inspi": "#2ca02c",  # green
        "expi":  "#9467bd"   # purple
    }

    LMM_param_list = ['Occlusion', 'Loading', 'Occlusion * Loading']
    
    ROI_order = ['Amygdala s(8)', 'Hippocampus s(7)', 'insula-ant s(5)', 'insula-pos s(4)', 'lateralorbitofrontal s(5)', 'medialorbitofrontal s(5)', 'postcentral s(3)', 'precentral s(4)']

    #band = 'theta'
    for band in freq_band_dict:

        fig = make_subplots(
            rows=1,
            cols=len(LMM_param_list),
            shared_xaxes=True,
            subplot_titles=LMM_param_list
        )

        for c, LMM_param in enumerate(LMM_param_list, start=1):

            _df_plot = df_main_plot.query(
                f"band == '{band}' and term == '{LMM_param}' and phase_cycle != 'whole' and ROI in {ROI_plot_short_list}"
            ).copy()

            _df_plot["sig"] = _df_plot["pvalue"].apply(p_to_stars)

            phases = list(_df_plot["phase_cycle"].unique())

            # keep phase/hue points close together within each ROI
            phase_offsets = dict(zip(phases, np.linspace(-0.12, 0.12, len(phases))))

            # ROI positions remain clearly separated
            roi_to_x = {roi: i for i, roi in enumerate(ROI_order)}

            y_min = (_df_plot["estimate"] - _df_plot["std_error"]).min()
            y_max = (_df_plot["estimate"] + _df_plot["std_error"]).max()

            y_range = y_max - y_min
            star_offset = 0.04 * y_range
            margin = 0.15 * y_range

            for phase_cycle in phases:

                df_term = _df_plot[_df_plot["phase_cycle"] == phase_cycle].copy()

                x_pos = np.array([roi_to_x[roi] for roi in df_term["ROI"]]) + phase_offsets[phase_cycle]

                # estimate + SE
                fig.add_scatter(
                    x=x_pos,
                    y=df_term["estimate"],
                    mode="markers",
                    name=phase_cycle,
                    marker=dict(
                        color=color_map[phase_cycle],
                        size=10
                    ),
                    error_y=dict(
                        type="data",
                        array=df_term["std_error"],
                        visible=True,
                        color=color_map[phase_cycle],
                        thickness=1.5,
                        width=4
                    ),
                    showlegend=(c == 1),
                    row=1,
                    col=c
                )

                # significance stars above error bar
                fig.add_scatter(
                    x=x_pos,
                    y=df_term["estimate"] + df_term["std_error"] + star_offset,
                    mode="text",
                    text=df_term["sig"],
                    textposition="top center",
                    textfont=dict(size=16),
                    showlegend=False,
                    hoverinfo="skip",
                    row=1,
                    col=c
                )

            fig.update_yaxes(
                range=[y_min - margin, y_max + 2 * margin],
                zeroline=True,
                zerolinecolor="grey",
                zerolinewidth=1,
                tickfont=dict(size=16),
                row=1,
                col=c
            )

            fig.update_xaxes(
                tickmode="array",
                tickvals=list(range(len(ROI_order))),
                ticktext=ROI_order,
                tickfont=dict(size=16),
                tickangle=-45,
                row=1,
                col=c
            )

        fig.update_layout(
            title=f"{band} all ROI",
            template="simple_white",
            yaxis_title="<i>β</i> estimate",
            legend_title="phase_cycle",
            height=500,
            width=500 * len(LMM_param_list)
        )

        # fig.show()

        outdir = os.path.join(path_results, "LMM", "fig", "Pxx", "summary")
        fig.write_html(
            os.path.join(outdir, f"{band}_threshROI_LMM.html"),
            include_plotlyjs="cdn"
        )

        if band in ['theta', 'beta', 'gamma']:

            fig.write_image(
                os.path.join(path_paper_figure_export, f"fig04_{band}_threshROI_LMM.svg")
            )

    #### example plot
    df_example_plot = df_R_Pxx.copy()
    df_example_plot['term'] = df_example_plot['term'].replace({'respoc' : 'O-effect', 'statechl' : 'Ch-effect', 'respoc:statechl' : 'Ch:O interaction'})

    color_map = {
        "inspi": "#1f77b4",
        "expi":  "#d62728" 
    }

    LMM_param_list = ['O-effect', 'Ch-effect', 'Ch:O interaction']
    
    ROI_sel = 'Amygdala s(8)'
    band_sel = 'theta'

    fig = make_subplots(
        rows=1,
        cols=len(LMM_param_list),
        shared_xaxes=False,
        subplot_titles=LMM_param_list,
        horizontal_spacing=0.1
    )

    _df_max = df_example_plot.query(
        f"band == '{band_sel}' and term != '(Intercept)' and phase_cycle != 'whole' and ROI == '{ROI_sel}'"
    ).copy()

    y_min = (_df_max["estimate"] - _df_max["std_error"]).min()
    y_max = (_df_max["estimate"] + _df_max["std_error"]).max()
    y_range = y_max - y_min if y_max != y_min else 1

    star_offset = 0.04 * y_range
    margin = 0.15 * y_range

    for c, LMM_param in enumerate(LMM_param_list, start=1):

        _df_plot = df_example_plot.query(
            f"band == '{band_sel}' and term == '{LMM_param}' and phase_cycle != 'whole' and ROI == '{ROI_sel}'"
        ).copy()

        _df_plot["sig"] = _df_plot["pvalue"].apply(p_to_stars)

        phases = list(_df_plot["phase_cycle"].unique())
        _offset = 0.15
        phase_offsets = {'inspi' : -_offset, 'expi' : _offset}

        for phase_cycle in phases:

            df_term = _df_plot[_df_plot["phase_cycle"] == phase_cycle].copy()
            x_pos = np.zeros(len(df_term)) + phase_offsets[phase_cycle]

            fig.add_scatter(
                x=x_pos,
                y=df_term["estimate"],
                mode="markers",
                name=phase_cycle,
                marker=dict(color=color_map[phase_cycle], size=10),
                error_y=dict(
                    type="data",
                    array=df_term["std_error"],
                    visible=True,
                    color=color_map[phase_cycle],
                    thickness=1.5,
                    width=4
                ),
                showlegend=(c == 1),
                row=1,
                col=c
            )

            fig.add_scatter(
                x=x_pos,
                y=df_term["estimate"] + df_term["std_error"] + star_offset,
                mode="text",
                text=df_term["sig"],
                textposition="top center",
                textfont=dict(size=16),
                showlegend=False,
                hoverinfo="skip",
                row=1,
                col=c
            )

        fig.update_yaxes(
            range=[y_min - margin, y_max + 2 * margin],
            tickfont=dict(size=14),
            title_text="β estimate" if c == 1 else None,
            zeroline=True,
            zerolinecolor="grey",
            zerolinewidth=1,
            row=1,
            col=c
        )

        fig.update_xaxes(
            range=[-1, 1],
            tickmode="array",
            tickvals=[0],
            ticktext=[ROI_sel],
            tickfont=dict(size=14),
            row=1,
            col=c
        )

    fig.update_layout(
        title=f"{band_sel} {ROI_sel}",
        template="simple_white",
        legend_title="phase_cycle",
        height=500,
        width=200 * len(LMM_param_list)
    )

    # fig.show()

    fig.write_image(
        os.path.join(path_paper_figure_export, f"fig03b_{band_sel}_Pxx_LMM.svg")
    )

    #### export df data
    df_export = df_R_Pxx.query(f"phase_cycle != 'whole' and ROI in {ROI_plot_short_list} and term != '(Intercept)'")
    
    output_df = os.path.join(path_results, "LMM", "fig", "Pxx", "summary")
    filename = os.path.join(output_df, "df_Pxx_LMM.xlsx")
    df_export.to_excel(filename)






def export_supplementary_table_OC_effect():

    df_R_Pxx = generate_all_df_Pxx_wholecycle()

    #### for supp fig
    df_R_Pxx_table = df_R_Pxx.copy()
    df_R_Pxx_table = df_R_Pxx_table.query(f"term == 'respoc'")
    df_R_Pxx_table = df_R_Pxx_table.query(f"ROI in {ROI_short_list}")
    df_R_Pxx_table = df_R_Pxx_table.rename(columns={'std_error' : 'STD', 'phase_cycle' : 'respiratory_phase', 'estimate' : 'β Occlusion'})
    df_R_Pxx_table = df_R_Pxx_table[['ROI', 'band', 'respiratory_phase', 'β Occlusion', 'STD', 'pvalue']]
    df_R_Pxx_table['ROI'] = df_R_Pxx_table['ROI'].replace({'Amygdala' : 'AMY', 'Hippocampus' : 'HIP', 'insula-ant' : 'aINS', 'insula-pos' : 'pINS', 'lateralorbitofrontal' : 'lOFC', 
                                                           'medialorbitofrontal' : 'mOFC', 'postcentral' : 'sensory', 'precentral' : 'motor'})
    df_R_Pxx_table['β Occlusion'] = np.round(df_R_Pxx_table['β Occlusion'], 4)
    df_R_Pxx_table['STD'] = np.round(df_R_Pxx_table['STD'], 4)
    df_R_Pxx_table['pvalue'] = np.round(df_R_Pxx_table['pvalue'], 4)
    
    output_file = os.path.join(path_results, 'figure_paper', 'supplementary', 'Pxx_occlusion_table.pdf')
    df = df_R_Pxx_table.copy()

    phase_order = ["inspi", "expi"]
    band_order = ["theta", "alpha", "beta", "gamma"]
    ROI_order = ["AMY", "aINS", "lOFC", "HIP", "pINS", "mOFC", "sensory", "motor"]

    def p_to_stars(p):
        if p < 0.001:
            return "***"
        elif p < 0.01:
            return "**"
        elif p < 0.05:
            return "*"
        return ""

    doc = SimpleDocTemplate(
        output_file,
        pagesize=landscape(letter),
        leftMargin=0.45 * inch,
        rightMargin=0.45 * inch,
        topMargin=0.4 * inch,
        bottomMargin=0.4 * inch
    )

    styles = getSampleStyleSheet()

    title_style = ParagraphStyle(
        "title",
        parent=styles["Heading1"],
        alignment=TA_CENTER,
        fontName="Helvetica-Bold",
        fontSize=17,
        leading=20,
        spaceAfter=12
    )

    cell_style = ParagraphStyle(
        "cell",
        parent=styles["Normal"],
        alignment=TA_CENTER,
        fontName="Helvetica",
        fontSize=10,
        leading=12
    )

    note_style = ParagraphStyle(
        "note",
        parent=styles["Normal"],
        alignment=TA_CENTER,
        fontName="Helvetica",
        fontSize=9,
        textColor=colors.HexColor("#444444")
    )

    story = []

    for phase_i, phase in enumerate(phase_order):

        df_phase = df[df["respiratory_phase"] == phase].copy()

        table_data = [
            [
                Paragraph("<b>ROI</b>", cell_style),
                Paragraph("<b>Theta</b>", cell_style),
                Paragraph("<b>Alpha</b>", cell_style),
                Paragraph("<b>Beta</b>", cell_style),
                Paragraph("<b>Gamma</b>", cell_style)
            ]
        ]

        for ROI in ROI_order:

            row = [Paragraph(f"<b>{ROI}</b>", cell_style)]

            for band in band_order:

                df_val = df_phase.query("ROI == @ROI and band == @band")

                if df_val.shape[0] == 0:
                    row.append(Paragraph("-", cell_style))
                    continue

                estimate = df_val["β Occlusion"].iloc[0]
                se = df_val["STD"].iloc[0]
                pval = df_val["pvalue"].iloc[0]

                stars = p_to_stars(pval)

                value = f"{estimate:.3f} ± {se:.3f}{stars}"

                if pval < 0.05:
                    value = f"<b>{value}</b>"

                row.append(Paragraph(value, cell_style))

            table_data.append(row)

        phase_name = "Inspiration" if phase == "inspi" else "Expiration"

        story.append(
            Paragraph(
                f"Occlusion - {phase_name}",
                title_style
            )
        )

        table = Table(
            table_data,
            colWidths=[
                1.25 * inch,
                1.75 * inch,
                1.75 * inch,
                1.75 * inch,
                1.75 * inch
            ],
            rowHeights=0.38 * inch
        )

        table.setStyle(
            TableStyle([
                ("BACKGROUND", (0, 0), (-1, 0), colors.HexColor("#EAECEF")),
                ("ALIGN", (0, 0), (-1, -1), "CENTER"),
                ("VALIGN", (0, 0), (-1, -1), "MIDDLE"),

                ("GRID", (0, 0), (-1, -1), 0.5, colors.HexColor("#B8BDC5")),
                ("LINEBELOW", (0, 0), (-1, 0), 1.2, colors.HexColor("#666666")),

                ("ROWBACKGROUNDS", (0, 1), (-1, -1), [
                    colors.white,
                    colors.HexColor("#F8F9FA")
                ]),

                ("LEFTPADDING", (0, 0), (-1, -1), 6),
                ("RIGHTPADDING", (0, 0), (-1, -1), 6),
                ("TOPPADDING", (0, 0), (-1, -1), 5),
                ("BOTTOMPADDING", (0, 0), (-1, -1), 5)
            ])
        )

        story.append(table)
        story.append(Spacer(1, 0.18 * inch))

        story.append(
            Paragraph(
                "Values are β estimate ± SE. Significant effects are shown in bold. "
                "* p < .05; ** p < .01; *** p < .001.",
                note_style
            )
        )

        if phase_i < len(phase_order) - 1:
            story.append(PageBreak())

    doc.build(story)
    














def export_res_Pxx_MECACO2():

    #### config
    sujet_thresh_MECACO2 = 1

    #### load df
    df_R_Pxx = generate_all_df_Pxx_MECACO2()

    df_loca_allsujet = get_df_loca_allsujet()
    df_loca_allsujet = df_loca_allsujet.query(f"sujet in {sujet_list_interaction_analysis}")

    label_name_nsujet = {}
    
    for ROI in ROI_short_list_MECACO2:

        _nsujet = df_loca_allsujet.query(f"loca == '{ROI}'")['sujet'].unique().size
        label_name_nsujet[ROI] = f"{ROI} s({_nsujet})"

    for ROI in ROI_short_list_MECACO2:
        df_R_Pxx['ROI'] = df_R_Pxx['ROI'].replace({ROI: label_name_nsujet[ROI]})

    df_ROI_scount = df_loca_allsujet.query(f"loca in {ROI_short_list_MECACO2}").groupby('loca').nunique('sujet')['sujet'].reset_index(name='count')

    for ROI in ROI_short_list_MECACO2:
        df_ROI_scount['loca'] = df_ROI_scount['loca'].replace({ROI: label_name_nsujet[ROI]})

    localist_thresh = df_ROI_scount.query(f"count >= {sujet_thresh_MECACO2}")['loca'].values.tolist()

    ROI_plot_short_list = []

    for _ROI_thresh in localist_thresh:
        for _ROI_short in ROI_short_list_MECACO2:
            if _ROI_thresh.find(_ROI_short) != -1:
                ROI_plot_short_list.append(_ROI_thresh)

        #### inspi/expi
    color_map = {
        "inspi": "#1f77b4",
        "expi":  "#d62728" 
    }

    LMM_param_list = ['oc_condoc', 'condBOTH', 'condCO2', 'condMECA',
       'oc_condoc:condBOTH', 'oc_condoc:condCO2', 'oc_condoc:condMECA']

    LMM_param_list_corres = {'oc_condoc' : 'O', 'condBOTH' : 'MECA+CO2', 'condCO2' : 'CO2', 'condMECA' : 'CO2', 
                            'oc_condoc:condBOTH' : 'O:MECA+CO2', 'oc_condoc:condCO2' : 'O:CO2', 'oc_condoc:condMECA' : 'O:MECA'}
    
    ROI_order = ['Amygdala s(3)', 'Hippocampus s(2)', 'insula-ant s(1)', 'lateralorbitofrontal s(2)', 'medialorbitofrontal s(1)', 'postcentral s(1)']

    #band = 'theta'
    for band in freq_band_dict:

        fig = make_subplots(
            rows=len(LMM_param_list),
            cols=1,
            shared_xaxes=False,
            subplot_titles=list(LMM_param_list_corres.values()),
            vertical_spacing=0.07
        )

        for r, LMM_param in enumerate(LMM_param_list, start=1):

            _df_plot = df_R_Pxx.query(f"band == '{band}' and term == '{LMM_param}' and ROI in {ROI_plot_short_list}").copy()
            y_min, ymax = _df_plot["estimate"].min()*2, _df_plot["estimate"].max()*2
            
            _df_plot['term'] = _df_plot['term'].replace(LMM_param_list_corres)

            _df_plot["sig"] = _df_plot["pvalue"].apply(p_to_stars)

            for phase_cycle in _df_plot["phase_cycle"].unique():

                df_term = _df_plot[_df_plot["phase_cycle"] == phase_cycle]

                fig.add_bar(
                    x=df_term["ROI"],
                    y=df_term["estimate"],
                    name=phase_cycle,
                    text=df_term["sig"],
                    textposition="outside",
                    marker_color=color_map[phase_cycle],
                    row=r,
                    col=1
                )

                fig.update_yaxes(
                    range=[y_min, ymax],
                    tickfont=dict(size=14),
                    row=r,
                    col=1
                )

                fig.update_xaxes(
                    categoryorder="array",
                    categoryarray=ROI_order,
                    tickangle=-45,
                    tickfont=dict(size=14),
                    row=r,
                    col=1
                )

        fig.update_layout(
            title=f"{band} all ROI",
            template="simple_white",
            barmode="group",
            yaxis_title="estimate",
            legend_title="phase_cycle",
            height=450 * len(LMM_param_list),  # scale height
            width=500,
        )

        # fig.show()

        outdir = os.path.join(path_results, "LMM", "fig", "Pxx", "summary")
        fig.write_html(
            os.path.join(outdir, f"{band}_MECACO2_threshROI_LMM.html"),
            include_plotlyjs="cdn"
        )

        fig.write_image(
            os.path.join(path_paper_figure_export, f"{band}_MECACO2_threshROI_LMM.svg")
        )

    #### export df data
    df_export = df_R_Pxx.query(f"ROI in {ROI_plot_short_list} and term != '(Intercept)'")
    
    output_df = os.path.join(path_results, "LMM", "fig", "Pxx", "summary")
    filename = os.path.join(output_df, "df_Pxx_MECACO2_LMM.xlsx")
    df_export.to_excel(filename)






def export_res_Pxx_MECACO2_REG():

    #### config
    sujet_thresh_MECACO2 = 1

    #### load df
    df_R_Pxx = generate_all_df_Pxx_MECACO2_REG()
    # df_R_Pxx.to_excel(os.path.join(path_results, f"df_LMM_Pxx_OR_CO2.xlsx"))

    df_loca_allsujet = get_df_loca_allsujet()
    df_loca_allsujet = df_loca_allsujet.query(f"sujet in {sujet_list_interaction_analysis}")

    label_name_nsujet = {}
    
    for ROI in ROI_short_list_MECACO2:

        _nsujet = df_loca_allsujet.query(f"loca == '{ROI}'")['sujet'].unique().size
        label_name_nsujet[ROI] = f"{ROI} s({_nsujet})"

    for ROI in ROI_short_list_MECACO2:
        df_R_Pxx['ROI'] = df_R_Pxx['ROI'].replace({ROI: label_name_nsujet[ROI]})

    df_ROI_scount = df_loca_allsujet.query(f"loca in {ROI_short_list_MECACO2}").groupby('loca').nunique('sujet')['sujet'].reset_index(name='count')

    for ROI in ROI_short_list_MECACO2:
        df_ROI_scount['loca'] = df_ROI_scount['loca'].replace({ROI: label_name_nsujet[ROI]})

    localist_thresh = df_ROI_scount.query(f"count >= {sujet_thresh_MECACO2}")['loca'].values.tolist()

    ROI_plot_short_list = []

    for _ROI_thresh in localist_thresh:
        for _ROI_short in ROI_short_list_MECACO2:
            if _ROI_thresh.find(_ROI_short) != -1:
                ROI_plot_short_list.append(_ROI_thresh)

        #### inspi/expi
    color_map = {
        "inspi": "#1f77b4",
        "expi":  "#d62728" 
    }

    LMM_param_list = ['condBOTH', 'condCO2', 'condMECA', 'oc_ratio',
       'condBOTH:oc_ratio', 'condCO2:oc_ratio', 'condMECA:oc_ratio']

    #### all ROI
    ROI_order = ['Amygdala s(3)', 'Hippocampus s(2)', 'insula-ant s(1)', 'lateralorbitofrontal s(2)', 'medialorbitofrontal s(1)', 'postcentral s(1)']

    #band = 'theta'
    for band in freq_band_dict:


        fig = make_subplots(
            rows=len(LMM_param_list),
            cols=1,
            shared_xaxes=True,
            subplot_titles=LMM_param_list
        )

        y_max = df_R_Pxx.query(f"band == '{band}' and term != '(Intercept)' and ROI in {ROI_plot_short_list}").copy()["estimate"].abs().max()

        for r, LMM_param in enumerate(LMM_param_list, start=1):

            _df_plot = df_R_Pxx.query(f"band == '{band}' and term == '{LMM_param}' and ROI in {ROI_plot_short_list}").copy()

            _df_plot["sig"] = _df_plot["pvalue"].apply(p_to_stars)

            for phase_cycle in _df_plot["phase_cycle"].unique():

                df_term = _df_plot[_df_plot["phase_cycle"] == phase_cycle]

                fig.add_bar(
                    x=df_term["ROI"],
                    y=df_term["estimate"],
                    name=phase_cycle,
                    text=df_term["sig"],
                    textposition="outside",
                    marker_color=color_map[phase_cycle],
                    row=r,
                    col=1
                )

                margin = y_max * 0.50   # 15% extra space

                fig.update_yaxes(
                    range=[-y_max - margin, y_max + margin],
                    row=r,
                    col=1
                )

                fig.update_xaxes(
                    categoryorder="array",
                    categoryarray=ROI_order,
                    row=r,
                    col=1
                )

        fig.update_layout(
            title=f"{band} all ROI",
            template="simple_white",
            barmode="group",
            xaxis_tickangle=-45,
            yaxis_title="estimate",
            legend_title="phase_cycle",
            height=320 * len(LMM_param_list),  # scale height
            width=500,
        )

        # fig.show()

        outdir = os.path.join(path_results, "LMM", "MECACO2", "fig")
        fig.write_html(
            os.path.join(outdir, f"{band}_REG_MECACO2_threshROI_LMM.html"),
            include_plotlyjs="cdn"
        )

        fig.write_image(
            os.path.join(path_paper_figure_export, f"{band}_REG_MECACO2_threshROI_LMM.svg")
        )

    #### only one ROI example reg
    outdir = os.path.join(path_results, "LMM", "MECACO2", "fig")

    filename = os.path.join(path_precompute, 'TF', 'session', 'df_R', f"df_reg_MECACO2_R.xlsx")
    df_reg_MECACO2 = pd.read_excel(filename) #file with OC

    ROI_sel = 'Amygdala'

    df_plot_reg_one_ROI = df_reg_MECACO2.query(f"ROI == '{ROI_sel}'")
    # df_plot_reg_one_ROI.to_excel(os.path.join(path_results, f"df_plot_reg_AMYGDALA_Pxx_OC.xlsx"))

    band_sel = 'theta'
    sns.lmplot(df_plot_reg_one_ROI.query(f"band == '{band_sel}'"), x='oc_ratio', y='Pxx', hue='sujet', col='cond', col_order=['ctrl', 'MECA', 'CO2', 'BOTH'])
    plt.suptitle(band_sel)
    # plt.show()
    plt.savefig(os.path.join(outdir, f"{ROI_sel}_{band_sel}_reg_example.png"))

    df_median = df_plot_reg_one_ROI.drop(columns=['Unnamed: 0', 'chan_label', 'ROI']).groupby(['cond', 'band', 'phase_cycle', 'chan', 'sujet']).median().reset_index()
    df_median = df_median.query(f"band in ['theta', 'beta', 'gamma']")
    df_median['cond'] = df_median['cond'].replace({'ctrl' : 'O', 'MECA' : 'O+MECA', 'CO2' : 'O+CO2', 'BOTH' : 'O+MECA+CO2'})
    g = sns.lmplot(df_median, x='oc_ratio', y='Pxx', hue='cond', col='band', hue_order=['O', 'O+MECA', 'O+CO2', 'O+MECA+CO2'], ci=None)

    for ax in g.axes.flat:
        ax.tick_params(axis="x", labelsize=14)
        ax.tick_params(axis="y", labelsize=14)

        g.set_xlabels("OR", fontsize=16)
        g.set_ylabels("Pxx", fontsize=16)
    
    # plt.show()
    plt.savefig(os.path.join(outdir, f"{ROI_sel}_chanwise_reg_example.png"))
    plt.savefig(os.path.join(path_paper_figure_export, f"fig07b_{ROI_sel}_chanwise_reg_example.svg"))

    plt.close('all')

    #### only one ROI LMM
    LMM_param_list_corres = {'oc_ratio' : 'Oc slope', 'condMECA' : 'MECA', 'condCO2' : 'CO2', 'condBOTH' : 'MECA+CO2', 
                            'condMECA:oc_ratio' : 'Oc slope * Lo',  'condCO2:oc_ratio' : 'Oc slope * CO2', 'condBOTH:oc_ratio' : 'Oc slope * Lo+CO2'}
    
    ROI_sel = 'Amygdala s(3)'
    ROI_title = 'AMYGDALA'
    band_list = ['theta', 'alpha','beta', 'gamma']

    LMM_param_dict = {  'full' : ['oc_ratio', 'condMECA', 'condCO2', 'condBOTH', 
                                'condMECA:oc_ratio', 'condCO2:oc_ratio', 'condBOTH:oc_ratio'],
                        'COND' : ['condMECA', 'condCO2', 'condBOTH'],
                        'OC_RATIO' : ['oc_ratio', 'condMECA:oc_ratio', 'condCO2:oc_ratio', 'condBOTH:oc_ratio'],}

    effect_type_size = { 'full' : 300 * len(band_list), 'COND' : 300 * len(band_list), 'OC_RATIO' : 450 * len(band_list)}

    #effect_type = 'OC_RATIO'
    for effect_type in LMM_param_dict:

        fig = make_subplots(
            rows=1,
            cols=len(band_list),
            shared_xaxes=False,
            subplot_titles=band_list
        )

        for c, band in enumerate(band_list, start=1):

            _df_plot = df_R_Pxx.query(
                f"band == '{band}' and ROI == '{ROI_sel}' and term in {LMM_param_dict[effect_type]}"
            ).copy()

            _df_plot["term"] = _df_plot["term"].replace(LMM_param_list_corres)
            _df_plot["sig"] = _df_plot["pvalue"].apply(p_to_stars)

            terms_order = [LMM_param_list_corres[_param] for _param in LMM_param_dict[effect_type]]
            term_to_x = {term: i for i, term in enumerate(terms_order)}

            phases = list(_df_plot["phase_cycle"].unique())

            # phase/hue values close together within each term
            phase_offsets = dict(zip(phases, np.linspace(-0.12, 0.12, len(phases))))

            # include SE in y-axis limits
            y_min = (_df_plot["estimate"] - _df_plot["std.error"]).min()
            y_max = (_df_plot["estimate"] + _df_plot["std.error"]).max()

            y_range = y_max - y_min
            if y_range == 0:
                y_range = 1

            star_offset = 0.04 * y_range
            margin = 0.15 * y_range

            for phase_cycle in phases:

                df_term = _df_plot[_df_plot["phase_cycle"] == phase_cycle].copy()

                x_pos = np.array([term_to_x[term] for term in df_term["term"]]) + phase_offsets[phase_cycle]

                # beta estimate + SE
                fig.add_scatter(
                    x=x_pos,
                    y=df_term["estimate"],
                    mode="markers",
                    name=phase_cycle,
                    marker=dict(
                        color=color_map[phase_cycle],
                        size=10
                    ),
                    error_y=dict(
                        type="data",
                        array=df_term["std.error"],
                        visible=True,
                        color=color_map[phase_cycle],
                        thickness=1.5,
                        width=4
                    ),
                    showlegend=(c == 1),
                    row=1,
                    col=c
                )

                # significance stars above SE
                fig.add_scatter(
                    x=x_pos,
                    y=df_term["estimate"] + df_term["std.error"] + star_offset,
                    mode="text",
                    text=df_term["sig"],
                    textposition="top center",
                    textfont=dict(size=16),
                    showlegend=False,
                    hoverinfo="skip",
                    row=1,
                    col=c
                )

            y_lower = min(y_min - margin, -0.1)
            y_upper = max(y_max + 2 * margin, 0.1)

            fig.update_yaxes(
                range=[y_lower, y_upper],
                title_text="β estimate" if c == 1 else None,
                tickfont=dict(size=14),
                zeroline=True,
                zerolinecolor="grey",
                zerolinewidth=1,
                row=1,
                col=c
            )

            fig.update_xaxes(
                tickmode="array",
                tickvals=list(range(len(terms_order))),
                ticktext=terms_order,
                tickangle=-45,
                tickfont=dict(size=14),
                row=1,
                col=c
            )

        if effect_type == "COND":
            fig.update_layout(
                title=f"{ROI_title} all band",
                template="simple_white",
                legend_title="phase_cycle",
                height=500,
                width=400 * len(band_list)
            )

        if effect_type == "OC_RATIO":
            fig.update_layout(
                title=f"{ROI_title} all band",
                template="simple_white",
                legend_title="phase_cycle",
                height=500,
                width=effect_type_size[effect_type]
            )

        # fig.show()

        outdir = os.path.join(path_results, "LMM", "MECACO2", "fig")
        fig.write_html(
            os.path.join(outdir, f"{ROI_title}_{effect_type}_REG_MECACO2_threshROI_LMM.html"),
            include_plotlyjs="cdn"
        )

        if effect_type in ['COND', 'OC_RATIO']:

            fig.write_image(
                os.path.join(path_paper_figure_export, f"fig07b_{ROI_title}_{effect_type}_REG_MECACO2_threshROI_LMM.svg")
            )

    #### export df data
    df_export = df_R_Pxx.query(f"ROI == '{ROI_sel}' and term != '(Intercept)'")
    
    output_df = os.path.join(path_results, "LMM", "MECACO2", "fig")
    filename = os.path.join(output_df, f"df_Pxx_{ROI_title}_REG_MECACO2_LMM.xlsx")
    df_export.to_excel(filename)

    #### export table supp
    df_R_Pxx_table = df_R_Pxx.copy()
    df_R_Pxx_table = df_R_Pxx_table.query(f"term in ['condMECA', 'condCO2', 'condBOTH'] and ROI == 'Amygdala'")
    df_R_Pxx_table = df_R_Pxx_table.rename(columns={'term' : 'Condition', 'std.error' : 'SE', 'phase_cycle' : 'respiratory_phase', 'estimate' : 'β'})
    df_R_Pxx_table = df_R_Pxx_table[['Condition', 'band', 'respiratory_phase', 'β', 'SE', 'pvalue']]
    df_R_Pxx_table['Condition'] = df_R_Pxx_table['Condition'].replace({'condMECA' : 'resistance', 'condCO2' : 'CO2', 'condBOTH' : 'resistance+CO2'})
    df_R_Pxx_table['β'] = np.round(df_R_Pxx_table['β'], 4)
    df_R_Pxx_table['SE'] = np.round(df_R_Pxx_table['SE'], 4)
    df_R_Pxx_table['pvalue'] = np.round(df_R_Pxx_table['pvalue'], 4)
    
    output_file = os.path.join(path_results, 'figure_paper', 'supplementary', 'Pxx_MECACO2_table.pdf')
    df = df_R_Pxx_table.copy()

    phase_order = ["inspi", "expi"]
    band_order = ["theta", "alpha", "beta", "gamma"]
    cond_order = ["resistance", "CO2", "resistance+CO2"]

    def p_to_stars(p):
        if p < 0.001:
            return "***"
        elif p < 0.01:
            return "**"
        elif p < 0.05:
            return "*"
        return ""

    doc = SimpleDocTemplate(
        output_file,
        pagesize=landscape(letter),
        leftMargin=0.45 * inch,
        rightMargin=0.45 * inch,
        topMargin=0.4 * inch,
        bottomMargin=0.4 * inch
    )

    styles = getSampleStyleSheet()

    title_style = ParagraphStyle(
        "title",
        parent=styles["Heading1"],
        alignment=TA_CENTER,
        fontName="Helvetica-Bold",
        fontSize=17,
        leading=20,
        spaceAfter=12
    )

    cell_style = ParagraphStyle(
        "cell",
        parent=styles["Normal"],
        alignment=TA_CENTER,
        fontName="Helvetica",
        fontSize=10,
        leading=12
    )

    note_style = ParagraphStyle(
        "note",
        parent=styles["Normal"],
        alignment=TA_CENTER,
        fontName="Helvetica",
        fontSize=9,
        textColor=colors.HexColor("#444444")
    )

    story = []

    for phase_i, phase in enumerate(phase_order):

        df_phase = df[df["respiratory_phase"] == phase].copy()

        table_data = [
            [
                Paragraph("<b>Condition</b>", cell_style),
                Paragraph("<b>Theta</b>", cell_style),
                Paragraph("<b>Alpha</b>", cell_style),
                Paragraph("<b>Beta</b>", cell_style),
                Paragraph("<b>Gamma</b>", cell_style)
            ]
        ]

        for cond_sel in cond_order:

            row = [Paragraph(f"<b>{cond_sel}</b>", cell_style)]

            for band in band_order:

                df_val = df_phase.query("Condition == @cond_sel and band == @band")

                if df_val.shape[0] == 0:
                    row.append(Paragraph("-", cell_style))
                    continue

                estimate = df_val["β"].iloc[0]
                se = df_val["SE"].iloc[0]
                pval = df_val["pvalue"].iloc[0]

                stars = p_to_stars(pval)

                value = f"{estimate:.3f} ± {se:.3f}{stars}"

                if pval < 0.05:
                    value = f"<b>{value}</b>"

                row.append(Paragraph(value, cell_style))

            table_data.append(row)

        phase_name = "Inspiration" if phase == "inspi" else "Expiration"

        story.append(
            Paragraph(
                f"Occlusion - {phase_name}",
                title_style
            )
        )

        table = Table(
            table_data,
            colWidths=[
                1.25 * inch,
                1.75 * inch,
                1.75 * inch,
                1.75 * inch,
                1.75 * inch
            ],
            rowHeights=0.38 * inch
        )

        table.setStyle(
            TableStyle([
                ("BACKGROUND", (0, 0), (-1, 0), colors.HexColor("#EAECEF")),
                ("ALIGN", (0, 0), (-1, -1), "CENTER"),
                ("VALIGN", (0, 0), (-1, -1), "MIDDLE"),

                ("GRID", (0, 0), (-1, -1), 0.5, colors.HexColor("#B8BDC5")),
                ("LINEBELOW", (0, 0), (-1, 0), 1.2, colors.HexColor("#666666")),

                ("ROWBACKGROUNDS", (0, 1), (-1, -1), [
                    colors.white,
                    colors.HexColor("#F8F9FA")
                ]),

                ("LEFTPADDING", (0, 0), (-1, -1), 6),
                ("RIGHTPADDING", (0, 0), (-1, -1), 6),
                ("TOPPADDING", (0, 0), (-1, -1), 5),
                ("BOTTOMPADDING", (0, 0), (-1, -1), 5)
            ])
        )

        story.append(table)
        story.append(Spacer(1, 0.18 * inch))

        story.append(
            Paragraph(
                "Values are β estimate ± SE. Significant effects are shown in bold. "
                "* p < .05; ** p < .01; *** p < .001.",
                note_style
            )
        )

        if phase_i < len(phase_order) - 1:
            story.append(PageBreak())

    doc.build(story)








################################
######## EXECUTE ########
################################


if __name__ == '__main__':

    export_res_Pxx_general()
    export_res_Pxx_MECACO2()
    export_res_Pxx_MECACO2_REG()
            
        


    























