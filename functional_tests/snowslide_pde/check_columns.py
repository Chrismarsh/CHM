"""Run a closed two-face avalanche event with each production snow column.

Usage: python check_columns.py /path/to/CHM
"""
import argparse
import json
from pathlib import Path
import sys
import tempfile

import netCDF4
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "crocus"))
from check_restart import inputs, run, write_json


def run_column(directory, chm, config):
    write_json(directory / "config.json", config)
    run([chm, "-f", "config.json"], directory)
    out = directory / config["output"]["output_dir"]
    assert (out / "clean_exit").is_file(), f"Column run did not complete in {out}"
    logs = out / "logs_"
    for log in logs.glob("*.log"):
        assert "Exception at timestep" not in log.read_text(), f"Column run failed in {log}"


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
    run_column(directory, chm, config)
    with netCDF4.Dataset(directory / "out" / "columns.nc") as f:
        values = {k: np.ma.filled(f[k][:], np.nan) for k in config["output"]["ugrid"]["variables"]}
    assert values["swe"].shape == (10, 2) and np.isfinite(values["swe"]).all(), column
    release, deposit = values["avalanche_release_swe"], values["avalanche_deposit_swe"]
    np.testing.assert_allclose((deposit - release) @ [5000., 10000.], 0., atol=1e-6)
    assert deposit[:, 0].max() > 1., f"{column} must deposit at least 1 mm on the receiver"
    return values


def check_snowpack_restart(directory, chm):
    # The 15:00 rain leaves one wet receiver and one bare face. SnowSlide runs
    # before SNOWPACK on resume, so its first density selection must use the checkpoint.
    config = json.loads((directory / "config.json").read_text())
    config["option"]["enddate"] = "20200102T150000"
    config["output"]["output_dir"] = "before_restart"
    config["checkpoint"] = {"save_checkpoint": True, "on_last": True}
    run_column(directory, chm, config)
    out = directory / "before_restart"
    with netCDF4.Dataset(out / "columns.nc") as f:
        first_resumed = len(f["swe"])
        assert f["Sliq[0]"][-1, 0] > 0. and f["snowdepthavg"][-1, 1] == 0.
    meta, = (out / "checkpoint").glob("checkpoint_*.json")
    config["checkpoint"]["load_checkpoint_path"] = str(meta.relative_to(directory))
    config["option"]["enddate"] = "20200102T170000"
    config["output"]["output_dir"] = "resumed"
    run_column(directory, chm, config)
    # CHM appends to the UGRID file named in the checkpoint.
    with netCDF4.Dataset(out / "columns.nc") as f:
        np.testing.assert_array_equal(f["avalanche_deposit_density"][first_resumed], [500., 400.])
    print("Lehning_snowpack restored the wet and bare receivers on restart")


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
            if column == "Lehning_snowpack":
                check_snowpack_restart(Path(tmp) / (column + "_wet_dry"), chm)


if __name__ == "__main__":
    main()
