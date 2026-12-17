Modules
=========

Overview
------------
Modules contain the physical process representation. A principal
design goal of a module is that it may depend either upon some set of
variables produced by either other modules or on input forcing data.
Modules define a set of variables which it provides globally to other
modules.


1. All modules have pre-/post-conditions;

   Pre condition

   -  input forcing data or post-conditions from other modules;

   Post condition

   -  see pre condition;

   Variables

   -  provide global variables to other modules, but these
      variables do not change in other modules.

2. There are two types of modules:

   Forcing data interpolant

   -  depends upon point-scale input forcing data variables and
      interpolate these data onto every domain element;

   Standard process module

   -  depends only upon the output of interpolation modules or
      other modules’ output.

3. A module may not ever write any other variable global variable
   which it does declare. It should also not overwrite the variables of
   another module.

Modules are specified to run in the :ref:`configuration:modules` section of the configuration file and configured as detailed in
the :ref:`configuration:config` section. For more details on how modules work, please see :ref:`development:modules`.

.. note::
   Unlike filters, modules are executed in an order to resolve the inter-module variable dependencies.

.. toctree::
   :maxdepth: 1

   snowslide_pde

Available modules
---------------------
.. groups::
   :group: modules


By provides variable
------------------------

.. note::
   These provides are automatically produced from the module code. They do not include provides that are dynamically generated
    i.e.,  :code:`provides("t_"+some_var);`

.. provides::

Crocus snowpack
---------------

Select ``Crocus`` as the snow module in the CHM module list. Its lower boundary is a prescribed temperature in kelvin, constant across faces and time. The interface heat flux still responds to the temperature and properties of the basal snow layer. For example:

.. code-block:: json

   {
     "config": {
       "Crocus": {
         "ground_temperature_k": 263.0,
         "ground_conductivity": 1.5,
         "ground_layer_thickness_m": 0.1,
         "ground_albedo": 0.2,
         "max_layers": 20
       }
     }
   }

These are the defaults. Conductivity is in W m⁻¹ K⁻¹. Crocus allocates 28 bytes per configured layer and owned face for layer state. With 20 layers this is 560 bytes per face plus diagnostics. Forcing uses 2 m wind, air temperature and humidity, incoming shortwave and longwave, and separate rain and snow increments. Where a canopy module provides a subcanopy value it is used for that forcing independently.

Crocus supplies ``swe`` (mm), ``snowdepthavg`` (m perpendicular to the slope), ``snowdepthavg_vert`` (m vertical), ``Nsnow``, ``snow_albedo``, and the usual FSM energy and mass flux fields. ``H``, ``E``, and ``LWout`` / ``ilwr_out`` are W m⁻² positive upward. ``crocus_ground_heat_flux`` is positive toward the ground. ``melt_rate``, ``roff``, and ``subl`` are kg m⁻² s⁻¹, as in the FSM implementation. ``sum_snowpack_subl`` is kg m⁻². Outflow includes rain draining through the pack or onto bare ground. Trace snowfall counts toward SWE immediately and forms a layer once it exceeds the native threshold. The first three ``Tsnow`` and ``Sliq`` fields describe the surface layers. All four compatibility ``Tsoil`` fields report the prescribed temperature.

Start the first Crocus run with a bare column. Subsequent runs can resume a Crocus checkpoint with the same layer capacity and prescribed temperature. Checkpoints retain every layer's water equivalent, density, enthalpy, optical diameter, sphericity, grain history and age, plus unlayered snowfall, albedo, fluxes and cumulative sublimation.

Native Crocus diagnostics appear in the CHM rank log under ``[Crocus]``.
Column messages include the global face ID, step and model time. A fatal
temperature error includes the failing layer and its profile in the same
critical entry. CHM flushes the entry before the rank exits.

Lateral snow transport
^^^^^^^^^^^^^^^^^^^^^^

Crocus removes wind erosion and avalanche release from the existing surface layers with their enthalpy and liquid fraction. PBSM3D supplies signed ``drift_mass`` in kg m⁻² per step. :doc:`snowslide_pde` supplies gross release and deposition in the same units and the receiving face's avalanche deposit density (400 kg m⁻³ by default). Crocus adds incoming wind and avalanche masses and their individual snow volumes. Wind deposits use 300 kg m⁻³. The native transported-snow routine receives the resulting layer density, a 0.3 mm optical grain diameter and sphericity of 0.9. Crocus sets the thermal state locally. Subthreshold lateral deposits accumulate mass and volume across steps and restarts.

The legacy ``snow_slide`` module supplies signed water and snow volumes per face. Crocus converts these to mass per area and uses their ratio for deposition when it lies between 50 and 917 kg m⁻³. The fallback is 400 kg m⁻³.

In a SnowCast configuration using both PBSM3D and SnowSlide, replace ``FSM`` in the module list with ``Crocus`` and set the following entries. Preserve the other modules and their settings:

.. code-block:: json

   {
     "remove_depency": {
       "Simple_Canopy": "Crocus",
       "scale_wind_vert": "Crocus",
       "snow_slide": "Crocus",
       "PBSM3D": "Crocus",
       "WindNinja": "Crocus"
     },
     "config": {
       "Crocus": {"ground_temperature_k": 263.0},
       "snow_slide": {"reserve_drift_erosion": true}
     }
   }

These dependency overrides let the transport and canopy modules read the previous snow state. The reservation schedules PBSM3D before SnowSlide and debits wind erosion from SnowSlide's donor stock before avalanche routing. Crocus then applies both signed transfers once. Enable the reservation only when a module provides ``drift_mass``.

For :doc:`snowslide_pde`, use ``snowslide_pde`` in the module list, dependency
override and reservation setting. Crocus publishes its unlayered snowfall and lateral deposits together as
``crocus_pending_snow`` (mm SWE) so the PDE can recognize trace-only faces.
