"""
python ../calculate_monthly_salt.py --sim_dir ../ --path_out2d out2d_100.nc --nc_path_pattern "depth_averaged_salinity_at_face_[0-9]*.nc" --target_dir "tmp_dir" --base_date 2024-04-06
"""

# Standard library imports
import os
from pathlib import Path
import logging

# Third-party library imports
import click
import xarray as xr
import numpy as np
import pandas as pd

logging.basicConfig(
    format="%(asctime)s %(levelname)s %(message)s",
    datefmt="%Y-%m-%d %H:%M:%S",
    level=logging.INFO,
)

logging.basicConfig(
    format="%(asctime)s %(levelname)s %(message)s",
    datefmt="%Y-%m-%d %H:%M:%S",
    level=logging.INFO,
)


def write_to_gr3(path_gr3, varname, ds_out2d, ds):
    with open(path_gr3, "w") as fout:
        line = f"{varname}_monthly_average\n"
        fout.write(line)
        n_elems = ds_out2d.nSCHISM_hgrid_face.size
        n_nodes = ds_out2d.nSCHISM_hgrid_node.size
        line = f"{n_elems} {n_nodes}\n"
        fout.write(line)

        x = ds_out2d.SCHISM_hgrid_node_x.values
        y = ds_out2d.SCHISM_hgrid_node_y.values
        z = ds[f"depth_averaged_{varname}"].values
        conn = ds_out2d.SCHISM_hgrid_face_nodes.values
        for i_node in range(n_nodes):
            line = f"{i_node+1} {x[i_node]} {y[i_node]} {z[i_node] if not np.isnan(z[i_node]) else -999}\n"
            fout.write(line)
        for i_elem in range(n_elems):
            # Filter -1 values
            valid = conn[i_elem, :] != -1
            c = conn[i_elem, valid]
            line = f"{i_elem+1} {len(c)} " + " ".join([str(i) for i in c]) + "\n"
            fout.write(line)


@click.command()
@click.option(
    "--sim_dir", type=click.Path(exists=True), help="Path to the simulation directory"
)
@click.option(
    "--path_out2d",
    type=click.Path(exists=True),
    help="Path to a single valid and available out2d file",
)
@click.option(
    "--nc_path_pattern",
    type=str,
    help="Path pattern to the NetCDF files to process (e.g., depth_averaged_salinity_[0-9]*.nc)",
)
@click.option(
    "--target_dir", type=click.Path(), help="Output directory for the gr3 files"
)
@click.option(
    "--base_date", type=str, help="Model base date 'YYYY-MM-DD' (e.g., 2020-01-01)"
)
@click.option(
    "--months",
    default="3,4,5,6,7,8,9,10,11,12",
    help="Comma-separated list of months (default: 3-12)",
)
@click.option(
    "--chunks", default="time:48", help="Chunk size for xarray (default: time:48)"
)
def calc_monthly_cli(
    sim_dir, path_out2d, nc_path_pattern, target_dir, base_date, months, chunks
):
    """Command line interface for calculating monthly averages."""
    # Parse months into a list of integers
    months = [int(m) for m in months.split(",")]

    # Parse chunks into a dictionary
    chunks = {k: int(v) for k, v in (chunk.split(":") for chunk in chunks.split(","))}

    calc_monthly_ave(
        sim_dir, path_out2d, nc_path_pattern, target_dir, base_date, months, chunks
    )


def calc_monthly_ave(
    sim_dir,
    path_out2d,
    nc_path_pattern,
    target_dir,
    base_date,
    months=range(3, 13),
    chunks={"time": 48},
):
    """Calculate monthly averages for the specified months."""
    if not os.path.exists(target_dir):
        os.makedirs(target_dir)

    logger = logging.getLogger()
    logger.info("Starting to calculate depth averaged monthly values...")

    logger.info("Reading out2d file...")
    ds_out2d = xr.open_dataset(path_out2d, mask_and_scale=False)

    # Get superset of simulation outputs
    nc_file_paths = sorted((Path(sim_dir) / "outputs").glob(nc_path_pattern))

    # Get variable names from the first file
    varname = "_".join(
        os.path.basename(nc_file_paths[0]).split("depth_averaged_")[-1].split("_")[:-1]
    )

    # Get model start date
    date_base = pd.to_datetime(base_date)
    year = date_base.year

    for month in months:
        logging.info(f"Calculating average for month {year}/{month}...")

        # Get the last day of the month
        end_day = pd.Period(f"{year}-{month:02d}").days_in_month
        date_start = pd.Timestamp(year=year, month=month, day=1)
        date_end = pd.Timestamp(year=year, month=month, day=end_day)
        file_nums = [(date_start - date_base).days, (date_end - date_base).days]

        filtered_nc_file_paths = [
            path
            for path in nc_file_paths
            if file_nums[0] <= int(path.stem.split("_")[-1]) <= file_nums[1]
        ]
        # get min and max file numbers and determine date range
        file_numbers = [
            int(path.stem.split("_")[-1]) for path in filtered_nc_file_paths
        ]
        min_number = min(file_numbers)
        max_number = max(file_numbers)
        date_string = [
            (date_base + pd.Timedelta(days=min_number)).strftime("%Y%m%d"),
            (date_base + pd.Timedelta(days=max_number)).strftime("%Y%m%d"),
        ]

        logger.info(f"Reading {len(filtered_nc_file_paths)} NetCDF files...")
        list_ds = []
        for nc_file_path in filtered_nc_file_paths:
            ds = xr.open_dataset(nc_file_path, chunks=chunks)
            # skip any older depth-averaged files that don't have the appropriate variable
            if "nMesh2_node" in ds.dims:
                ds = ds[f"depth_averaged_{varname}"]
                ds_interp = ds.chunk({"time": -1, "nMesh2_node": 2000}).interpolate_na(
                    dim="time", limit=4
                )
                ds_daily = ds_interp.resample(
                    time="1D", origin="start", skipna=False
                ).mean()
                list_ds.append(ds_daily)
        ds = xr.merge(list_ds)

        time_slice = slice(date_string[0], date_string[1])
        ave_ds = ds.sel(time=time_slice).mean(dim="time")
        path_gr3 = Path(target_dir) / f"{varname}_{date_string[0]}-{date_string[1]}.gr3"
        logger.info(f"Writing to {path_gr3}...")
        write_to_gr3(path_gr3, varname, ds_out2d, ave_ds)
        logger.info(f"\n===================================================\n")

    logging.info("Done")


if __name__ == "__main__":
    calc_monthly_cli()
    # os.chdir(os.path.dirname(__file__))
    # os.chdir("outputs/")
    # sim_dir = "../"
    # path_out2d = "out2d_100.nc"
    # nc_path_pattern = "depth_averaged_salinity_[0-9]*.nc"
    # target_dir = "tmp_dir"
    # base_date = "2016-04-27"

    # calc_monthly_ave(sim_dir, path_out2d, nc_path_pattern, target_dir, base_date)
