import xarray as xr
import numpy as np
import os
from schimpy.schism_mesh import read_mesh, write_mesh
import matplotlib.pyplot as plt  # , mpld3
from matplotlib.cm import coolwarm, Blues
from matplotlib.colors import LinearSegmentedColormap, TwoSlopeNorm
from vtools.functions.unit_conversions import psu_ec_25c
from scipy.spatial import cKDTree


os.chdir(os.path.dirname(__file__))

alternative_dict = {
    "Suisun": ["suisun-base", "suisun-suisun"],
    "SLR": ["slr-base", "slr-slr"],
}

altname_dict = {
    "suisun-base": "Base",
    "suisun-suisun": "Suisun Geometry",
    "slr-base": "Base",
    "slr-slr": "w/ Sea Level Rise",
}

working_dir = f"{os.path.dirname(__file__)}/data_out/schism_roundtrip"
plot_dir = f"{os.path.dirname(__file__)}/plots"

for ann, alternatives in alternative_dict.items():

    print(f"Making spatial plots for ANN basis: {ann}...")

    os.chdir(os.path.dirname(__file__))
    plotname = f"{plot_dir}/spatial_{ann}.png"

    base_alt = alternatives[0]
    alt_alt = alternatives[1]
    sal_base_fn = f"{working_dir}/{base_alt}.salinity_20150901-20150930.gr3"
    sal_alt_fn = f"{working_dir}/{alt_alt}.salinity_20150901-20150930.gr3"

    sal_base = read_mesh(sal_base_fn)
    sal_alt = read_mesh(sal_alt_fn)
    # Replace -999 with np.nan for both base and alt
    sal_base.nodes[:, 2] = psu_ec_25c(
        np.where(sal_base.nodes[:, 2] == -999, np.nan, sal_base.nodes[:, 2])
    )
    sal_alt.nodes[:, 2] = psu_ec_25c(
        np.where(sal_alt.nodes[:, 2] == -999, np.nan, sal_alt.nodes[:, 2])
    )

    # Mask values above 12psu
    masked_base_salinity = np.clip(sal_base.nodes[:, 2], 0, psu_ec_25c(15))
    masked_alt_salinity = np.clip(sal_alt.nodes[:, 2], 0, psu_ec_25c(15))
    if "suisun" in alternatives[1]:
        # need to do spatial translating to do difference. Mapp to nodes on base?

        # Build KDTree
        alt_idx = cKDTree(sal_alt.nodes[:, :2])
        print("\tinterpolating horizontal grid from %s" % (sal_alt_fn))
        dist, indices = alt_idx.query(sal_base.nodes[:, :2])
        print("\thorizontal interpolation completed!")
        dist = np.asarray(dist, dtype=float)
        indices = np.asarray(indices)

        sal_alt_to_base = sal_alt.nodes[:, 2][indices]

        diff = sal_alt_to_base - sal_base.nodes[:, 2]
    else:
        diff = sal_alt.nodes[:, 2] - sal_base.nodes[:, 2]

    # Plot
    fig, (ax1, ax2, ax3) = plt.subplots(1, 3, figsize=(15, 5))

    # Create a custom colormap from blue to dark red
    sal_cmap = LinearSegmentedColormap.from_list(
        "blue2red", ["#2166ac", "#1fc46c", "#c1c41f", "#c4561f", "#b2182b"]
    )
    vmax = np.nanmax(np.abs(diff))
    # Make sure vmax is at least as large as your largest bin edge
    vmax = max(vmax, 2000)

    # Define a colormap that transitions from blue to white to red
    diff_cmap = LinearSegmentedColormap.from_list(
        "blue_white_red",
        [
            (0.0, "#2166ac"),  # blue
            (0.45, "#67a9cf"),  # lighter blue
            (0.49, "#ffffff"),  # white start
            (0.51, "#ffffff"),  # white end
            (0.55, "#fbb4ae"),  # light red
            (1.0, "#b2182b"),  # red
        ],
    )

    # Use TwoSlopeNorm to center the white band at 0, with -50 and +50 as the transition points
    norm = TwoSlopeNorm(vmin=-1000, vcenter=0, vmax=1000)

    mappable1 = sal_base.plot_nodes(
        var=masked_base_salinity,
        ax=ax1,
        cmap=sal_cmap,
        edgecolors="none",
        linewidths=0,
    )
    mappable2 = sal_alt.plot_nodes(
        var=masked_alt_salinity,
        ax=ax2,
        cmap=sal_cmap,
        edgecolors="none",
        linewidths=0,
    )
    mappable3 = sal_base.plot_nodes(
        var=diff,
        ax=ax3,
        cmap=diff_cmap,
        norm=norm,
        edgecolors="none",
        linewidths=0,
    )

    # Set plot extents
    # Delta extent from Martinez over
    for ax in (ax1, ax2, ax3):
        for spine in ax.spines.values():
            spine.set_visible(False)
        ax.set_aspect("equal")
        ax.set_xlim(575235.168078402, 632181.633778429)
        ax.set_ylim(4205145.22856684, 4233703.3416598)
        ax.set_xticks([])
        ax.set_yticks([])
        ax.set_xticklabels([])
        ax.set_yticklabels([])
        ax.set_facecolor("#f0f0f0")
        ax.tick_params(left=False, bottom=False, labelleft=False, labelbottom=False)

    # Set titles
    ax1.set_title(altname_dict[alternatives[0]])
    ax2.set_title(altname_dict[alternatives[1]])
    ax3.set_title("Difference")

    # Add colorbars WITHOUT shrinking axes
    # For ax1 and ax2 (shared colorbar for salinity)
    cb1 = fig.colorbar(
        mappable1,
        ax=ax1,
        orientation="vertical",
        location="left",  # <--- This puts the colorbar to the left
        fraction=0.046,
        pad=0.04,
    )
    cb1.set_label("EC (μS/cm)")

    # For ax3 (difference)
    cb3 = fig.colorbar(
        mappable3,
        ax=ax3,
        orientation="vertical",
        fraction=0.046,
        pad=0.04,
    )
    cb3.set_label("EC Difference (μS/cm)")

    plt.tight_layout()
    # plt.show()
    print(f"\tSaving {plotname}...")
    plt.savefig(plotname)
