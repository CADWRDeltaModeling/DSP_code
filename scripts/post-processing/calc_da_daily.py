"""Calculate depth avearged values for later use.

Calculate depth-averaged values from SCHISM NetCDF output files.
Outputs will be in one NetCDF covering the whole processed period.

Usage
-----
$ python calc_da_daily --nc_filename /path/to/salinity_1.nc

NOTE: Use the master branch of suxarray as of 2023-06-30
and uxarray v2023.06.
"""

from pathlib import Path
import logging
import click
import xarray as xr
import suxarray as sx
import suxarray.helper
import os

logging.basicConfig(
    format="%(asctime)s %(levelname)s %(message)s",
    datefmt="%Y-%m-%d %H:%M:%S",
    level=logging.INFO,
)


@click.command()
@click.option(
    "--nc_filename",
    type=click.STRING,
    help="Variable nc filename to calculate depth average of",
)
def calculate_depth_average(nc_filename, chunks={"time": 2}):
    logger = logging.getLogger()
    logger.info("Starting to calculate depth averaged values...")

    # get variable and filename
    filename = os.path.basename(
        nc_filename
    )  # Extracts 'varname_fnumber.nc' ex: salinity_1.nc
    varname = filename.split("_")[
        0
    ]  # Extracts the variable name, ex: salinity from salinity_1.nc
    fnumber = filename.split("_")[1].split(".")[
        0
    ]  # Extracts the filenumber, ex: 1 from salinity_1.nc

    out2d = f"out2d_{fnumber}.nc"
    zcoord = f"zCoordinates_{fnumber}.nc"
    var_nc = f"{filename}"

    logger.info("Reading NetCDF files...")
    list_ds = []
    list_ds.append(suxarray.helper.read_schism_nc(out2d, chunks=chunks))
    list_ds.append(suxarray.helper.read_schism_nc(zcoord, chunks=chunks))
    list_ds.append(suxarray.helper.read_schism_nc(var_nc, chunks=chunks))

    ds = xr.merge(list_ds)
    if sx.get_topology_variable(ds) is None:
        ds = sx.add_topology_variable(ds)
    ds = sx.coerce_mesh_name(ds)

    sx_ds = sx.Dataset(ds, sxgrid=sx.Grid(ds))

    path_depth_averaged_var = f"depth_averaged_{varname}_{fnumber}.nc"
    logger.info(f"Calculating depth-averaged {varname}...")

    # TODO Move these into suxarray
    da_depth_averaged_var = sx_ds.depth_average(varname)
    da_depth_averaged_var.name = f"depth_averaged_{varname}"
    if "units" in sx_ds[f"{varname}"].attrs:
        da_depth_averaged_var.attrs["units"] = sx_ds[f"{varname}"].attrs["units"]
    da_depth_averaged_var.attrs["long_name"] = f"depth-averaged {varname}"

    encoding = {f"{da_depth_averaged_var.name}": {"dtype": "float32"}}
    da_depth_averaged_var.to_dataset().to_netcdf(
        path_depth_averaged_var, encoding=encoding
    )

    chunks = {"time": 48 * 8}
    da_depth_averaged_var = xr.open_dataset(path_depth_averaged_var, chunks=chunks)[
        f"depth_averaged_{varname}"
    ]
    logger.info("Calculating depth averaged values at face.")
    da_depth_averaged_var_at_face = sx_ds.face_average(da_depth_averaged_var)
    da_depth_averaged_var_at_face.name = f"depth_averaged_{varname}_at_face"
    encoding = {f"{da_depth_averaged_var_at_face.name}": {"dtype": "float32"}}
    path_depth_averaged_var_at_face = f"depth_averaged_{varname}_at_face_{fnumber}.nc"
    da_depth_averaged_var_at_face.to_dataset().to_netcdf(
        path_depth_averaged_var_at_face, encoding=encoding
    )

    logger.info("Finished calculating depth averaged values.")


if __name__ == "__main__":
    calculate_depth_average()
