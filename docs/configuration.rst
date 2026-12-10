Configuration
===============


.. note::

   Support for full geographic meshes exists, however there is currently an issue with computing surface normals. Thus projected coordinate systems should only be used.


.. note::
   Regardless of input coordinate system **all** input points are specified in latitude and longitude in WSG84.


Schema
------------

The config file is a JSON file. However, it does support C-style comments: ``//`` and ``/** **/`` are both valid. 

There are a few required sections: ``modules``, ``meshes``, ``forcing``.

The general layout of a CHM config JSON file is


.. code:: json 

   {
      "option":
      {
         "option_a": true,
         "option_b": 1234,
         ...
      },
      "modules":
      [
         "module1",
         "module2",
         ...
      ],
      "config":
      {
         "module1":
         {
            ...
         },

         ...
      }
      "meshes":
      {
         ...
      },
      "forcing":
      {
        ...
      },
      "output":
      {
         ...
      }
   }

For every section, if a top-level key:value pair is found and the value contains ".json", that file is loaded and inserted into this option. The key-value is not used, and may be anything. Key names are enclosed in quotes (" "). Although it tends to make more sense to arrange the keys in the shown order, the order does not matter (anywhere) and will be read correctly.


.. warning::
   The ``modules`` key is an array and requires the use of [ ]


.. warning::

   Do not prefix a number with zero (0). This is the
   octal prefix and it will cause the JSON parser to choke on lines that
   otherwise look fine.

.. note::
   A user can specify a number as ``"5"`` or ``5``. Internally to CHM it will be converted to a numeric type. Thus, both are fine, however a non-string should be preferred. This is similar for ``"true"`` and ``true``. 

.. note::
   Boolean types are case sensitive.

Sections
---------

option
********

This section contains options for CHM and the simulation in general. This is a required section.

.. code:: json

   {
      "option":
      {
           "debug_level": "debug",
           "prj_name": "SnowCast",
           "startdate": "20180501T050000"
           "enddate": "20180501T060000"

      }
   }


.. confval::  point_mode
   
   :type: ``{ }``
   :required: No

   Point mode selects that the model should be run in point mode, versus
   distributed mode. 

   There is one optional key that need to be specified:

   - ``forcing`` (string)

   ``forcing`` needs to correspond to a specific input point as defined in the forcing section

   Usage of this key also requires adding ``point_mode`` to the module list. Lastly, no
   modules which are defined ``parallel:domain`` may be used when point_mode is enabled.

.. code:: json 

       "point_mode":
       {
         "forcing":"UpperClearing"
       },

.. code:: json

       "point_mode":
       {
         // empty to just enable it
       },

.. confval:: notification_script

   :type: string
   :default: None

   Path to a script to call upon model execution. This is useful
   for sending a notification to a computer or phone upon the completion of
   a long model run.

.. code:: json 

       "notification_script":"./finished.sh"

And example of what ``finished.sh`` might do is below, which triggers a
notification.


.. confval:: debug_level

   :type: string
   :default: "Debug"

   This controls the verbosity of the output. Options are: 

   - verbose [ all messages ] 
   - debug [ most messages useful for debugging ] 
   - warning [only warnings] 
   - error [ only errors which terminate model execution ]

   Currently most useful internal messages are debug level.

.. code:: json 

       "debug_level":"debug"


.. confval:: startdate
   
   :type: string
   :default: None


Allows for a different start time than that specified by the input timeseries.
In the same ISO format as the forcing data: ``YYYYMDTHMS``.

.. code:: json 

   "startdate":"20010501T000000"

.. confval:: enddate
   
   :type: string
   :default: None

Allows for a different end time than that specified by the input timeseries.
In the same ISO format as the forcing data: ``YYYYMDTHMS``. If enddate == stardate, then
one timestep is run.

.. code:: json 

   "enddate":"20010502T000000"

modules
********

Modules to run. These are a comma separated list of keys. This is a required section.

A few notes:

- order as defined in this list has no bearing on the order modules execute
- may be commented out to remove them from execution
- names are case sensitive
- ``point_mode`` module is required to enable point mode, in addition to being enabled in ``option.point_mode``.

.. note::
   Modules are in a list (``[ ]``) 

.. code:: json 

     "modules":
     [
        "Liston_wind",
        "Burridge_iswr",
        "slope_iswr",
        "Liston_monthly_llra_ta",
        "kunkel_rh",
        "Thornton_p",
        "Walcek_cloud",
        "Sicart_ilwr",
        "Harder_precip_phase",
        "snobal",
        "Gray_inf",
        "Richard_albedo"

     ]

remove_depency
***************

   Under some cases, a cyclic dependency is created when a module B
   depends on module A’s output, and module A depends on module B’s output. There is no way to
   automatically resolve this. It requires the modeller to manually break
   the cycle and force one module to run ahead of another (essentially
   time-lagged).

   An example of this occurring is that the albedo model requires knowledge
   of SWE, provided by the snowmodel. However, the snowmodel requires
   albedo to run. Therefore, the modeller may define that the albedo
   routine is run first, then the snowpack model.

   Specifically: if module A depends on B (A->B), then to remove the decency
   of B from A, specify it as ``"A":"B"``

   This can be thought of as ``A`` needs to come before ``B``. If the specified modules are not added to the modules list, they are ignored.

   .. code:: json 

        "remove_depency":
        {
          "Richard_albedo":"snobal"
        }

   

config
*******

Each module, upon creation is provided a configuration instance. These configuration data are set by creating a
key that exactly matches the module name. If a section is added, but that module isn't specified, the section is ignored.

.. confval:: module_name

   :type: ``{ }``



For example:

.. code:: json 

   "config":
   {

      "slope_iswr":
          {
            "no_slope":true
          }
   },


If the configuration is sufficiently large or cumbersome, it may be best
to have it in a separate file. This can be specified as

.. code:: json 

   //consider this in CHM.json
   "config":
   {
       "simple_canopy":"canopy.json"   
   }

   ​
And ``canopy.json`` is 

.. code:: json

   "canopy": 
   {
     "LAI":3 
   }
   


Note that the sub-keys for a module's configuration are entirely dependent upon the module. Please see the module's help for specific options.

meshes
*******

This section defines the mesh and optional the parameter files to use. It is a require section.
This section has two keys:

.. confval:: mesh

   :type: string


   File path  to the ``.mesh`` file produced by mesher.

.. confval:: parameters

   :type: ``{ }``

   Optionally, A set of key:value pairs to other ``.param`` files that contain extra parameters to be used.
   These are in the format ``{ "file":"<path>"" }``


.. code:: json

   "meshes":
   {
    "mesh":"meshes/granger30.mesh",
    "parameters":
    {
      "file":"meshes/granger30.param",
      "file":"meshes/granger30_surface.param"
    }
   }

If CHM is run with MPI ranks > 1, then pre-partitioned HDF5-based meshes need to be used. See :ref:`partition` and
 :ref:`meshgen` for how to convert the mesh.

When using the partitioned mesh, then the following is sufficient:

.. code:: json

    "meshes": {
        "mesh":"FABDEM-clip_mesh.np160.partition"
    }

There is currently a limitation in CHM such that the ``.partition`` and ``.mesh`` folder need to be in the CHM
project root.

parameter_mapping
******************

The parameters may be classified values for use in a look-up table. For example, the landcover may be a numeric class value and values such as LAI need to be obtained from a lookup table. These parameters may be either specified directly in the file or located in another file:

.. code:: json 

     "parameter_mapping":
     {
       "soil":"parameters/wolf_soil_param.json"
     }

or as a key:value pair. In all cases, the parameter name is how it will
be referenced in the module that is looking for it. Please see the module's documentation for what the expected format is.

.. code:: json

      {
         "landcover":
         {
            "20":
            {
              "desc":"lake",
              "is_waterbody":true
            },
            "31":
            {
              "desc":"snow ice"
            }
         }
      }

output
*********

Output may be either to an ascii-timeseries for a specific triangle on the mesh
or it may be the entirety of the mesh. The two output types are set by:

   - a key named ``"vtu":{ ... }`` or ``"ugrid":{ ... }`` will enable the entire mesh output
   - all other keys (``"some_name":{...}```) are assumed to be the names of output timeseries

Both mesh and timeseries can be used together.


.. confval:: output_dir

   :type: string
   :default: "output"

   The output directory name.


timeseries output
~~~~~~~~~~~~~~~~~~

The name of the ``timeseries`` key is used to uniquely identify this output: ``"output_name":{ ... }``.

If using ``point_mode``, this name corresponds to the ``output`` key. If a lot of stations are to be
output, consider keeping them in a separate file and inserting using the top-level ".json" behaviour.

There is currently no check that one MPI rank finds the output triangle. Any rank that doesn't have this output
triangle will raise a warning, but exactly 1 rank should report that it finds the output triangle. If the file is empty, confirm
that a rank does find the triangle and confirm the output lat long is correct.

.. confval:: longitude

   :type: float

   WGS84 longitude of output point. The triangle that contains this point is then selected for output. An error is raised if no triangle contains the point.

.. confval:: latitude

   :type: float

   WGS84 latitude of output point. The triangle that contains this point is then selected for output. An error is raised if no triangle contains the point.

.. confval:: file

   The output file name. The output is in csv format and each column is a variable.


.. code:: json 

     "output":
     {
        "more_stations":"mystations.json",
        "UpperClearing": 
        {
            "longitude": "-115.175362",
            "latitude": "50.956547",
            "file": "uc.txt"
        }
    }

where ``mystations.json`` would look like

.. code:: json

   {
        "some_station": 
        {
            "longitude": "-115.175362",
            "latitude": "50.956547",
            "file": "somestation.txt"
        }
   }

Entire mesh
~~~~~~~~~~~~~~~

The entire mesh may be written to a netCDF UGRID compliant file or Paraview’s vtu format. Both can be
use for visualization in Paraview and for analysis.

For general usage, the ugrid file is recommended as the output format. For more details on the output files,
please see the :ref:`output` section.

.. note::
   The default behaviour of both ``ugrid`` and ``vtu``` outputs is not to output any files. The user must specify the output frequency
   or timing.

.. confval:: base_name
   
   :type: string
   
   The base file name to be used. Default is the same name as the output folder.


.. warning::

    NCZarr does not currently support creating of zarr files in MPI mode. Do not use format:"zarr" at the moment

.. confval:: format

   :type: string
   :default: "netcdf"

   Storage backend for ``ugrid`` outputs. Options are ``netcdf`` (writes a ``.nc`` file) or ``zarr`` (writes a ``.zarr``
   store via NCZarr). Only applies to ``ugrid`` outputs.

.. confval:: variables

   :type: ``[ "variable_name", ... ]``

   The default behaviour to is to write every variable. This may produce an undesirable amount of output.
   This takes a list of variables to output.

.. code:: json

   "variables": [
                "t",
                "U_2m_above_srf",
                "swe",
                "iswr"
            ],


.. confval:: frequency

   :type: int
   :default: 1

   Frequency can be set to write ever *N* timesteps. If the automatic checkpoint system is used, this might not
   produce a consistent output frequency and time. For example, suppose daily midnight output was chosen
   (``frequency:24``) as the model simulation starts at 00:00. However, the auto-checkpoint suspends at the 8am
   timestep, the next output will be at 8am instead of midnight.


.. confval:: rotate_frequency

  :type: int
  :default: 0

  Only applies to ugrid outputs. The timestep frequency to create a new ugrid file at.
  Rotated files are named ``<base_name>_YYYYMMDDTHHMMSS.nc`` and the cadence is preserved across checkpoint resume.

.. confval:: chunk_time_len

  :type: int
  :default: unset

  Only applies to ugrid outputs. Sets an explicit time chunk length (in timesteps). Must not be set alongside
  ``chunk_target_mb``.

.. confval:: chunk_target_mb

  :type: float
  :default: unset

  Only applies to ugrid outputs. Sets the target chunk size per variable (in MB). Must not be set alongside
  ``chunk_time_len``.

.. confval:: write_all_parameters

   :type: boolean
   :default: true

   Disables/enables writing parameters to the output.

.. confval:: output_parameters

   :type: ``[ "parameter_name", ... ]``

   Controls which parameters are written when ``write_all_parameters`` is enabled. If omitted, the defaults are
   ``Elevation``, ``Slope``, and ``Aspect``.

.. confval:: write_ghost_neighbors

   :type: boolean
   :default: false

   Write each MPI rank's ghost face data to vtu output. Only possible with vtu output.


.. confval:: specific_datetime

    :type: string
    :default: ""

    Output at a specific date-time, given in the iso format, e.g., ``"specific_datetime": "20191227T160000"``


.. confval:: specific_time

    :type: string
    :default: ""

    Output at a specific time every day, given in a "HH:MM" 24hr-format, e.g., ``"specific_time": "14:00"``

.. confval:: compress

    :type: bool
    :default: true

    Enable shuffle + deflate level 5. `Docs <https://www.unidata.ucar.edu/blogs/developer/entry/netcdf_compression>`_/
    Improvements `compression <https://www.unidata.ucar.edu/software/netcdf/workshops/2012/nc4chunking/CompressionResults.html>`_.
    Only on ugrid output.

.. confval:: bitgroom

    :type: bool
    :default: true

    Enable `bitgrooming <https://docs.unidata.ucar.edu/netcdf-c/4.9.2/md__media_psf_Home_Desktop_netcdf_releases_v4_9_2_release_netcdf_c_docs_quantize.html>`_.
    Only on ugrid output.

Example:

All of the frequency options can mixed together, allowing more complex output frequency selections

.. code:: json

   "output":
   {
    "vtu": {
            "base_name": "SC",
            "variables": [
                "t",
                "U_2m_above_srf",
                "swe",
                "iswr"
            ],
            "output_parameters": [
                "Elevation",
                "Slope",
                "Aspect"
            ],
            "frequency": "24",
            "specific_datetime": "20191227T160000",
            "write_all_parameters": false,
            "write_ghost_neighbors": true
        },
        "ugrid": {
                "format": "zarr",
                "variables": [
                    "t",
                    "U_2m_above_srf",
                ],
                "output_parameters": [
                    "Elevation",
                    "Slope",
                    "Aspect"
                ],
                "frequency": "1",
                "specific_datetime": "20191227T160000",
                "write_all_parameters": false
            }
   }




forcing
*********

Input forcing can be either a ASCII timeseries or a NetCDF. Please see :ref:`forcing`
for more details on the file specifications.

.. warning::

    Including json sub-config files in this section is not supported


Forcing can come from reanalysis grid points or meteorological stations outside
the basin. For NetCDF forcing, each rank limits its primary station search to
its mesh bounding box. If the box contains fewer than the requested number of
stations, CHM retries with an expanded box, extending each side by 25% of the
current width or height. A rank also loads any grid points outside the box that
it needs for the enclosing-cell spline retry.


An example of this is shown below, where each black point is a virtual station, representing the center for a NetCDF grid cell from a NWP product.

.. image:: images/netcdf.png


.. confval:: UTC_offset

   :type: int
   :default: 0

 If the input timeseries it not UTC, then this is the correction to account for UTC offset (all solar radiation calculations are in UTC).
 This is Positive west!

.. confval:: use_netcdf

   :type: boolean
   :default: false

   Specify if a NetCDF (.nc) file will be used. Cannot be used along with ASCII inputs!

.. confval:: station_search_radius

   :type: double
   :default: None


   Maximum horizontal distance from the face centre to a forcing station, in
   mesh coordinate units (metres on a metre-based projection). This radius also
   applies to each corner of an enclosing-cell retry. Specify either a radius or
   :confval:`num_stations_to_use`.

.. confval:: station_N_nearest

    This is removed in favour of ``num_stations_to_use``.


.. confval:: num_stations_to_use

   :type: int
   :default: 5

   The number of nearest forcing inputs, such as NetCDF grid points or stations,
   to consider at each face. A module can use fewer observations if some
   candidates have missing values for the current timestep.

   Without an explicit count or radius, the spline and IDW methods use five
   candidates. The ``nearest`` method sets the nearest-station count to one.


.. confval:: interpolant

   :type: string
   :default: "spline"

   Chooses either thin plate spline with tension (spline) or inverse
   distance weighting (idw). Nearest selects the closest
   station and only uses that with no interpolation.

   The spline first uses the configured stations. If the spline matrix is singular,
   the weights are non-finite, or their absolute sum exceeds 4, CHM retries with
   the four grid points enclosing the face centre on rectilinear NetCDF forcing.
   All four corners must satisfy any configured search radius and give stable
   spline weights. Each corner must also have a value for every field the module
   needs at that timestep. For example, wind interpolation needs both speed and
   direction at the same station. These fields must be defined on the station.
   CHM treats NaN and values within 1e-5 of -9999 as missing observations.
   If neither spline is usable and primary observations are available, CHM
   applies inverse-distance-squared weighting to those observations and logs
   the first such fallback on each rank.

   .. code:: json

      "interpolant" : "idw"
      "interpolant" : "spline"
      "interpolant" : "nearest"

.. note::

   ASCII and NetCDF inputs cannot be mixed. It is one or the other.


ASCII timeseries
~~~~~~~~~~~~~~~~~

This is given as ``"station_name":{ ... }``. If using ``point_mode``, then the value ``station_name`` must exactly match the ``input`` used for ``option.point_mode``.

.. confval:: file

   A relative or absolute path to an input forcing file


.. confval:: latitude

   :type: double

   Latitude of the input station, WGS84. Positive North. Not "N" or "S" suffix

.. confval:: longitude

   :type: double

   Longitude of the input station, WGS84. Positive East. Not "N" or "S" suffix

.. confval:: elevation

   :type: double

   Elevation is given in meters. It does *not* need to be equal to the elevation of the triangle upon which it lies if the station is located in the simulation domain.
   This value is used in the lapse rate equations to interpolate the data.

If required, forcing station definitions can be located in an external
file. For the external file, the name of the key doesn’t matter. The
external file should contain the stations in the format as per above. It
does *not* require an addition ``"forcing":`` section definition.

.. code:: json 

   "forcing":
     {

       "num_stations_to_use": 1,
       "interpolant": "nearest",
       "some_station":
        {
          //definition
        },
       "reanalysis_extract_1": "external_file_1.json",
      "reanalysis_extract_2": "external_file_2.json",
   }

where ``external_file_*.json`` looks like

.. code:: json 

   {
    "station1":
      {
       //details here
      },
    "station2":
      {
       //details here
      }
   }


Filters
########

Filters perform an operation on the data prior to being passed to a module. They allow for things such as wind-undercatch corrections to be done on the fly. 

If a filter is defined, it must be defined on the forcing file and operate upon a variable that exists in the forcing data. They are given as:

``"filter_name": { ... }```. The configuration values are filter-specific; please see the filter documentation for what is required. Multiple filters may be specified.

.. code-block:: json

  "buckbrush": 
  {
    "file": "bb_m_2000-2008",
    "latitude": 60.52163,
    "longitude": -135.197151,
    "elevation": 1305,
    "filter": 
    {
      "scale_wind_speed": {
        "Z_F": 4.6,
        "variable": "u"
      },
      "goodison_undercatch": {
        "variable": "p"
      }
    }
  }

.. warning::
   Filters run in the order defined in the configuration file.


Example
#######
.. code:: json

   "forcing": 
       {

         "UTC_offset": 8,

         "buckbrush": 
           {
             "file": "bb_m_2000-2008",
             "latitude": 60.52163,
             "longitude": -135.197151,
             "elevation": 1305,
             "filter":  
               {
               "scale_wind_speed": 
                   {
                   "Z_F": 4.6,
                   "variable": "u"
               },
               "goodison_undercatch":
               {
                   "variable":"p"
               }
            }
         },
         "alpine": 
           {
             "file": "alp_m_2000-2008",
             "latitude": 60.567267,
             "longitude": -135.184652,
             "elevation": 1559,
             "filter": {
            "scale_wind_speed": {
                "Z_F": 2.5,
                "variable": "u"
            },
            "goodison_undercatch":
            {
                "variable":"p"
            }

             }
         }
      }


NetCDF
~~~~~~~

The use a netCDF file, set ``forcing:use_netcdf=true`, and choose the netcdf file.

.. code::

    "forcing":
        {

            "use_netcdf": true,
            "file":"forcing_file.nc",
        }

If a multipart file is to be used, simply replace the netcdf with the json list.

.. code::

    "forcing":
        {

            "use_netcdf": true,
            "file":"metadata.json",
            "num_stations_to_use": 1,
            "interpolant": "nearest",
        }

Please see the NetCDF :ref:`forcing` section for more details.

.. warning::
   
   NetCDF and ``point_mode`` are not supported.


Filters
########

Filters are the same as for ASCII with one important distinction: every specified filter is run for every virtual station (i.e., grid cell centre).

.. code:: json

    "filter": {
               "scale_wind_speed": {
                   "Z_F": "40",
                   "variable": "u"
               }
           }


Example
########

.. code:: json

   "forcing": {
           "UTC_offset": "0",
           "use_netcdf": true,
           "file": "GEM-CHM_2p5_west_2017100106_2018080105.nc",
           "filter": {
               "scale_wind_speed": {
                   "Z_F": "40",
                   "variable": "u"
               }
           }
       }


.. _target to checkpoint:

checkpoint
*************

CHM can save its state after a timestep, allowing CHM to resume from this timestep.
Further details on the output format can be found in the :ref:`checkpointing <target to checkpoint page>` section.

To enable checkpoints, ``save_checkpoint`` must be enabled and one of the ``on_*`` options must be supplied. Multiple
``on_*`` can be combined. For example, ``on_frequency`` and ``on_last`` can be combined to produce
checkpoints every ``on_frequency`` timesteps as well as on the last timestep.


.. warning::

    The configuration file can be modified in between checkpoint runs. However, the changes MUST be coherent with
    what is saved in the checkpoint file. For example the following is not allowed:
    a new module is added that does not have checkpointed data.


.. confval:: save_checkpoint

   :type: boolean
   :default: false

   Enable checkpointing. Must be set true to enable the checkpointing. One of the options for when to checkpoint
   must also be sent.


.. confval:: on_frequency

   :type: int64
   :default: empty

   The frequency of checkpointing. Checkpoints every ``on_frequency`` timesteps.

.. confval:: specific_datetime

    :type: string
    :default: ""

    Checkpoints at a specific date-time, given in the iso format, e.g., ``"specific_datetime": "20191227T160000"``


.. confval:: specific_time

    :type: string
    :default: ""

    Checkpoints at a specific time every day, given in a "HH:MM" 24hr-format, e.g., ``"specific_time": "14:00"``


.. confval:: on_last

   :type: bool
   :default: false

   Check point only on the last timestep. Can be used with ``frequency``, but does not require ``frequency`` to be set.

.. confval:: on_wallclock_limit

   :type: bool
   :default: false

   If the environment variable ``CHM_WALLCLOCK_LIMIT`` is detected at simulation start, then CHM will track how long
   it has left. When it only has ``minutes_of_wallclock`` minutes left (default = 2 min). ``CHM_WALLCLOCK_LIMIT`` needs
   to be created from the scheduler environment. How to do so for PBS Pro and a SLURM is given below:

.. code:: shell

    # All PBS / SLURM options here
    # [...]
    # Set the env var
    CHM_WALLCLOCK_LIMIT=$(squeue -j $SLURM_JOB_ID -h --Format TimeLimit)
    CHM_WALLCLOCK_LIMIT=$(qstat -f $PBS_JOBID | sed -rn 's/.*Resource_List.walltime = (.*)/\1/p')

    # Then run CHM
    mpirun [...] CHM -f [...]


.. confval:: minutes_of_wallclock

    :type: int64
    :default: 2

    Number of minutes before the wallclock expires to begin checkpointing. Only has an effect if
    ``on_wallclock_limit=true``.


.. confval:: load_checkpoint_path

   :type: string
   :default: empty

   Path to checkpoint file to load from (specifically, the json file). Can be used with the other checkpointing options.

.. confval:: auto_resume

    :type: bool
    :default: false

    Set to ``true`` to auto-resume from the most recent checkpoint that exists in ``output_folder/checkpoint``.
    Doing so allows for easily and repeatedly resuming from a checkpoint file.


.. note::

    Upon a successful completion of a simulation of CHM, a sentinel file is written to the output folder
    "<output_folder>/clean_exit". This will not be written if CHM suspends due to a wall lock limit. Therefor, the
    intent of this file is to be used to allow repeated automatic requeuing of a job on HPC that have short
    wallclock limits, i.e., keep requeuing until that file is found.


Basic checkpoint example

.. code:: json

     "checkpoint":
     {
        "save_checkpoint": true,
        "frequency": 4,
        "on_last": true,
        "load_checkpoint_path":"output/checkpoint/checkpoint_20001001T140000.np1.json"
     }


An example of auto save and resume. This will checkpoint with 5 minutes of wall clock left. Then,
as long as the same output directory is used, a subsequent run will detect the most recent checkpoint and resume from
it.

.. code:: json

     "checkpoint":
     {
        "save_checkpoint": true,
        "on_wallclock_limit": true,
        "minutes_of_wallclock": 5,
        "auto_resumed": true
     }
