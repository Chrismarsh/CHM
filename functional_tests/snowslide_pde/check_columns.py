"""Run a closed two-face avalanche event with each production snow column.

Usage: python check_columns.py /path/to/CHM
"""
import argparse
from pathlib import Path
import sys
import tempfile

import netCDF4
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "crocus"))
from check_restart import inputs, run, write_json


def event(directory, chm, column, settings):
    config = {
        "modules": ["point_mode", "solar", "threshold_p_phase", "snowslide_pde", column],
        "remove_depency": {"snowslide_pde": column},
        "meshes": {"mesh": "test.mesh", "parameters": {"file": "test.param"}},
        "option": {"enddate": "20200102T090000", "per_triangle_timeseries": False, "ui": False},
        "forcing": {"UTC_offset": 0, "interpolant": "nearest", "num_stations_to_use": 1,
                    "station": {"file": "forcing.txt", "longitude": -117., "latitude": 50., "elevation": 1000}},
        "config": {"point_mode": {"provide": {"U_R": False, "vw_dir": False, "iswr_diffuse": True,
                                              "iswr_direct": True}},
                   "snowslide_pde": {"release_profile": "chm_vionnet_2021", "avalache_mult": 1.5, **settings}},
        "output": {"output_dir": "out", "ugrid": {"base_name": "columns", "frequency": 1, "bitgroom": False,
                   "variables": ["avalanche_deposit_density", "avalanche_release_swe", "avalanche_deposit_swe",
                                 "snowdepthavg", "swe", "Sliq[0]"]}},
    }
    if column in ("snobal", "Lehning_snowpack"):
        config["modules"].append("Richard_albedo")
        config["remove_depency"]["Richard_albedo"] = column
    directory.mkdir()
    inputs(directory)
    write_json(directory / "config.json", config)
    run([chm, "-f", "config.json"], directory)
    with netCDF4.Dataset(directory / "out" / "columns.nc") as f:
        values = {k: np.ma.filled(f[k][:], np.nan) for k in config["output"]["ugrid"]["variables"]}
    assert values["swe"].shape == (10, 2) and np.isfinite(values["swe"]).all(), column
    release, deposit = values["avalanche_release_swe"], values["avalanche_deposit_swe"]
    np.testing.assert_allclose((deposit - release) @ [5000., 10000.], 0., atol=1e-6)
    assert deposit[:, 0].max() > 1., f"{column} must deposit at least 1 mm on the receiver"
    return values


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("chm", type=Path)
    chm = parser.parse_args().chm.resolve()
    with tempfile.TemporaryDirectory() as tmp:
        for column in ("FSM", "Crocus", "snobal", "Lehning_snowpack"):
            default = event(Path(tmp) / column, chm, column, {})
            dense = event(Path(tmp) / (column + "_dense"), chm, column, {"deposit_density": 600.})
            np.testing.assert_array_equal(default["avalanche_deposit_density"], 400.)
            np.testing.assert_array_equal(dense["avalanche_deposit_density"], 600.)
            assert np.max(default["snowdepthavg"][:, 0] - dense["snowdepthavg"][:, 0]) > .001, column
            wet_dry = event(Path(tmp) / (column + "_wet_dry"), chm, column, {"deposit_density_mode": "wet_dry"})
            depth, liquid = wet_dry["snowdepthavg"][:-1], wet_dry["Sliq[0]"][:-1]
            expected = np.where((depth > 0) & (liquid >= 0), np.where(liquid > 0, 500., 350.), 400.)
            np.testing.assert_array_equal(wet_dry["avalanche_deposit_density"][0], 400.)
            np.testing.assert_array_equal(wet_dry["avalanche_deposit_density"][1:], expected)
            print(f"{column} passed the SnowSlide deposit density and water budget checks")


if __name__ == "__main__":
    main()
