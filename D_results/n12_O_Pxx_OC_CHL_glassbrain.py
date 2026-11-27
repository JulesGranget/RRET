



from A_config.n01_O_params import *
from A_config.n02_O_analysis_functions import *
from A_config.n03_X_manip_data import *

import plotly.express as px
from nilearn import plotting
import nibabel as nib
from nibabel.affines import apply_affine

    




########################################
######## PXX GLASSBRAIN ########
########################################





def load_ielvis_coords(path_recon, sujet, coord_type="PIAL"):

    coord_type = coord_type.upper()

    valid_types = ["PIAL", "LEPTO", "POSTIMPLANT", "PIALVOX", "LEPTOVOX"]

    if coord_type not in valid_types:
        raise ValueError(f"coord_type must be one of {valid_types}")

    path_coords = os.path.join(path_recon, f"{sujet}.{coord_type}")

    coords = []

    with open(path_coords) as f:

        for line in f:

            vals = []

            for item in line.split():

                try:
                    vals.append(float(item))

                except ValueError:
                    pass

            if len(vals) >= 3:
                coords.append(vals[-3:])

    coords = np.asarray(coords)

    #### convert voxel coordinates to world coordinates
    if coord_type in ["PIALVOX", "LEPTOVOX"]:

        path_brainmask = os.path.join(path_recon, "brainmask.nii.gz")

        img = nib.load(path_brainmask)

        coords = apply_affine(img.affine, coords)

    return coords




def plot_glass_brain_test():

    #### config
    sujet = sujet_list[4]
    chanlist, localist = get_chanlist(sujet)

    #### load info
    path_coords = os.path.join(path_data, "anatomy", f"{sujet}_elec_recon", f"{sujet}.PIAL")
    coords = load_ielvis_coords(path_coords)

    #### plot
    display = plotting.plot_glass_brain(
        None,
        display_mode="xz",
        colorbar=False,
        black_bg=False
    )

    display.add_markers(
        coords,
        marker_color="black",
        marker_size=10
    )

    plt.show()






def plot_glass_brain():

    stat_thresh = 0.05

    for factor in ['OC', 'CHL']:

        for band in freq_band_dict:

            #### store all subjects
            all_coords_responsive = []
            all_coords_non_responsive = []
            sujet_data = {}

            #sujet = sujet_list[4]
            for sujet in sujet_list:

                #### load channel info
                chanlist, localist = get_chanlist(sujet)

                #### load coordinates
                path_recon = os.path.join(path_data, "anatomy", f"{sujet}_elec_recon", 'elec_recon')
                coords = load_ielvis_coords(path_recon, sujet, coord_type="PIAL") #"PIAL", "LEPTO", "POSTIMPLANT", "PIALVOX", "LEPTOVOX"

                #### load electrode names
                path_names = os.path.join(path_data, "anatomy", f"{sujet}.electrodeNames")
                with open(path_names, "r") as f:
                    channames_raw = [line.strip() for line in f if line.strip()]

                channames_raw = channames_raw[2:]

                #### match analysis channels with coordinate channels
                chanlist_coord_surf_i_list = []
                chanlist_corr = []
                chan_not_found = []

                for chan in chanlist:

                    _val = [(chan_i, chan_name) for chan_i, chan_name in enumerate(channames_raw) if chan_name.find(chan) != -1]

                    if len(_val) != 0:
                        chanlist_coord_surf_i_list.append(_val[0][0])
                        chanlist_corr.append(chan)
                    else:
                        chan_not_found.append(chan)

                img = nib.load(os.path.join(path_recon,"T1.nii.gz"))
                res_sujet = img.header.get_zooms()[:3]

                # if res_sujet == (1,1,1):
                if sujet == 'NS206':

                    center_vox = (np.array(img.shape[:3]) - 1) / 2
                    center_world = nib.affines.apply_affine(img.affine, center_vox)
                    coords_centered = coords - center_world
                    coords_corr = coords_centered[chanlist_coord_surf_i_list]

                else:

                    coords_corr = coords[chanlist_coord_surf_i_list]
                
                if debug:

                    display = plotting.plot_glass_brain(None, display_mode="xz", colorbar=False, black_bg=False)
                    display.add_markers(coords, marker_color="black", marker_size=10)
                    plt.show()

                    display = plotting.plot_glass_brain(None, display_mode="xz", colorbar=False, black_bg=False)
                    display.add_markers(coords_corr, marker_color="black", marker_size=10)
                    plt.show()

                    img = nib.load(os.path.join(path_recon, "brainmask.nii.gz"))
                    
                    center_vox = (np.array(img.shape[:3]) - 1) / 2
                    center_world = nib.affines.apply_affine(img.affine, center_vox)

                    coords_centered = coords_corr - center_world

                    display = plotting.plot_glass_brain(None, display_mode="xz", colorbar=False, black_bg=False)
                    display.add_markers(coords_centered, marker_color="black", marker_size=10)
                    plt.show()

                #### load statistics
                df_stats = pd.read_excel(os.path.join(path_precompute, 'TF', 'contact_wise', f"{sujet}_df_stat_contacts.xlsx"))
                df_stats_band_factor = df_stats.query("factor == @factor and band == @band")

                #### force same channel order as coords_corr
                df_stats_band_factor = df_stats_band_factor.set_index('chan').reindex(chanlist_corr)

                #### only keep channels for which stats exist
                valid = df_stats_band_factor['pval_corr'].notna().values

                coords_valid = coords_corr[valid]
                pvals = df_stats_band_factor.loc[valid, 'pval_corr'].values

                responsive = pvals < stat_thresh
                non_responsive = ~responsive

                coords_responsive = coords_valid[responsive]
                coords_non_responsive = coords_valid[non_responsive]

                #### store
                sujet_data[sujet] = {
                    'responsive': coords_responsive,
                    'non_responsive': coords_non_responsive
                }

                all_coords_responsive.append(coords_responsive)
                all_coords_non_responsive.append(coords_non_responsive)

            ####################################################################
            #### FIGURE 1 : ALL SUBJECTS ON SAME GLASS BRAIN
            ####################################################################

            all_coords_responsive = np.concatenate(all_coords_responsive, axis=0)
            all_coords_non_responsive = np.concatenate(all_coords_non_responsive, axis=0)

            fig = plt.figure(figsize=(14, 5))

            display = plotting.plot_glass_brain(
                None,
                display_mode="lyrz",
                colorbar=False,
                black_bg=False,
                figure=fig
            )

            if len(all_coords_non_responsive):
                display.add_markers(
                    all_coords_non_responsive,
                    marker_color="black",
                    marker_size=10
                )

            if len(all_coords_responsive):
                display.add_markers(
                    all_coords_responsive,
                    marker_color="red",
                    marker_size=15
                )

            fig.suptitle(f"{factor} - {band} - All subjects", fontsize=18)

            # plt.show()
            fig.savefig(os.path.join(path_results, 'Pxx', 'glassbrain_OC_CHL', f"{factor}_{band}_summary"))

            ########################################################################
            #### FIGURE 2 : ONE XZ GLASS BRAIN PER SUBJECT
            ########################################################################

            n_sujet = len(sujet_list)

            fig, axes = plt.subplots(
                n_sujet, 1,
                figsize=(6, 2.5 * n_sujet)
            )

            if n_sujet == 1:
                axes = [axes]

            for sujet, ax in zip(sujet_list, axes):

                display = plotting.plot_glass_brain(
                    None,
                    display_mode="xz",
                    colorbar=False,
                    black_bg=False,
                    axes=ax
                )

                coords_non_responsive = sujet_data[sujet]['non_responsive']
                coords_responsive = sujet_data[sujet]['responsive']

                if len(coords_non_responsive):
                    display.add_markers(
                        coords_non_responsive,
                        marker_color="black",
                        marker_size=10
                    )

                if len(coords_responsive):
                    display.add_markers(
                        coords_responsive,
                        marker_color="red",
                        marker_size=10
                    )

                # Subject name on the LEFT of the complete x/z row
                ax.text(
                    -0.08, 0.5,
                    sujet_anonym_dict[sujet],
                    transform=ax.transAxes,
                    ha="right",
                    va="center",
                    fontsize=14,
                    fontweight="bold"
                )

                ax.set_axis_off()

            fig.suptitle(f"{factor} - {band}", fontsize=20, y=0.995)

            # plt.show()

            fig.savefig(os.path.join(path_results, 'Pxx', 'glassbrain_OC_CHL', f"{factor}_{band}_allsujet"))

            plt.close('all')



################################
######## EXECUTE ########
################################


if __name__ == '__main__':

    plot_glass_brain()














