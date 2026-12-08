SnowSlide on the triangular mesh
================================

The ``snowslide_pde`` module releases snow above a slope-dependent holding capacity and
routes the mobile mass over CHM's triangular faces. A face can receive snow, retain
part of it, and pass the rest farther downslope during the same CHM timestep.

Configuration
-------------

Replace ``snow_slide`` with ``snowslide_pde`` in the modules list. Use the same
coupling order as the previous run when comparing modules. For example, these
entries in a Snobal configuration schedule redistribution before Snobal. The event
reads the previous snow-column state, and Snobal consumes its increment once.

.. code-block:: json

   {
       "remove_depency": {"snowslide_pde": "snobal"},
       "config": {
           "snowslide_pde": {
               "release_profile": "bernhardt_schulz_2010",
               "mobility_length_m": 150
           }
       }
   }

Use the registered name of a coupled column module, ``snobal``, ``FSM`` or
``Crocus``. The Lehning SNOWPACK 3.7 adapter accepts blowing-snow drift only.
SnowSlide saves pending gross transfers,
their density, and the cumulative volume changes in checkpoints. Older
SnowSlide checkpoints deliver their pending transfer through the signed volumes.

With Crocus and PBSM3D, put ``"snowslide_pde": "Crocus"`` in the existing
``remove_depency`` section and set ``config.snowslide_pde.reserve_drift_erosion``
to ``true``. PBSM3D runs first. The PDE deducts wind erosion from each donor's
previous SWE and reduces its normal and vertical depths in proportion before
evaluating the release threshold. Crocus then applies the wind and avalanche
increments once. Wind-deposited snow becomes eligible for release on the next
CHM timestep. The reservation defaults to ``false`` and requires a provider
of ``drift_mass`` when enabled.

Crocus includes unlayered snowfall and lateral deposits in ``swe`` and publishes their sum as
``crocus_pending_snow`` (mm SWE). A face with zero snow depth and only pending
snow can receive avalanche deposits. Its trace snow stays in the column.

Holding depth
-------------

* ``bernhardt_schulz_2010`` (default) releases only above a terrain slope of
  25 degrees. The topographic holding depth is linearly interpolated between
  measurements of the plotted curve in Bernhardt and Schulz (2010), Fig. 2b.
  The curve is interpreted as vertical depth. At 25, 30, 35, 40, 45, 50, 55,
  60, 65, 70 and 75 degrees the digitized depths are 5.0, 3.4, 2.4, 1.8, 1.4,
  1.1, 0.9, 0.8, 0.6, 0.6 and 0.5 m. One pixel on the depth axis spans about
  0.17 m. At and above 75 degrees the topographic capacity is 50 mm SWE.
  A minimum of 50 mm SWE applies throughout. Use the larger of the vegetation
  and topographic capacities. The host pack's SWE and vertical depth determine
  the release conversion.
* The paper profile takes vegetation holding depth in metres vertically. Supply
  a face parameter ``snow_holding_depth`` or a ``snow_holding_depth`` value in
  each CHM land-cover class (including open terrain) to specify the site's
  calibration. The fallback is CHM canopy height where supplied, otherwise zero.
* ``chm_vionnet_2021`` uses the same slope-normal holding depth calculation
  as CHM's ``snow_slide``, including the 10-degree regression floor, 20 m cap,
  canopy protection and legacy options ``avalache_mult`` (3178.4) and
  ``avalache_pow`` (-1.998). Use this setting to compare redistribution schemes
  while preserving the historical CHM release threshold.

Transport and deposition
------------------------

Let :math:`m` be mobile SWE in kg per square metre of plan area and :math:`s`
be dimensionless event time. The mobile layer satisfies

.. math::

   \partial_s m + \nabla\cdot(-\ell m\nabla\eta)=-d,\qquad
   \eta = z + H_{\rm stationary,vertical} + m/\rho_{\rm mobile}.

CHM supplies the original stationary depths. In each event substep a backward
Euler finite-volume solve transports the mobile inventory with an upwind flux.
The unknown is the end-of-substep mobile mass on every face. Each trial updates
the snow surface and the limited, nonorthogonal edge slopes using geometry and
gradient weights computed at initialization. The stationary surface stays fixed
during this solve. The solver first tries diagonal updates and checks the full
nonlinear residual across all MPI ranks. If these updates converge slowly, the
solver switches to damped Newton using PBSM's one-layer nearest-neighbour graph,
Belos GMRES and Ifpack2 ILUT. Both paths use a residual tolerance of
:math:`10^{-9}` mm SWE and recover the accepted mass from the edge fluxes.
Each residual evaluation exchanges mobile SWE and surface elevation together,
then exchanges both reconstructed gradient components together.

After transport a fraction :math:`q=1-\exp(-\Delta s)` of the mobile layer
can settle. The reconstructed edge slopes give the largest outward head drop
:math:`D\geq 0` (m) to a land neighbour or open outlet. Up to
:math:`\rho_{\rm mobile}D` of the mobile SWE lies above that spill elevation.
The sheltered part :math:`m_b=\max(0,m-\rho_{\rm mobile}D)` can settle
even on a track that has reached its holding capacity. With remaining
calibrated storage :math:`C\geq0`, the deposited SWE for the interval is

.. math::

   \max\!\left(qm_b,\,\min(qm,C)\right).

A drop exceeding the mobile thickness exposes the whole layer, so the track
retains up to its remaining storage. At zero drop the whole settling fraction
can deposit. Settling varies continuously between these limits as adjacent
snow surfaces approach the same elevation. Low-angle faces under the paper
profile have unrestricted storage. Deposits update the stationary surface at
the receiving density for the next substep.

The new routing parameter ``mobility_length_m`` has an experimental default
of 150 m. On a uniform grade :math:`g` with negligible snow-thickness gradients
and unrestricted settling, :math:`\ell g` is the e-folding travel distance.
The SnowSlide papers constrain release. Field runout or deposit footprints are
needed to estimate this routing parameter. ``mobile_density`` (300 kg/m³)
converts SWE to vertical mobile thickness. The default avalanche deposit density
is **400 kg/m³**. SnowSlide uses the receiving face's deposit density for its
remaining holding capacity, the settled snow surface, and the column update.

* ``deposit_density_mode = "constant"`` uses ``deposit_density`` (400 kg/m³).
* ``deposit_density_mode = "wet_dry"`` selects ``dry_deposit_density`` (350 kg/m³)
  for a snow-covered face with zero retained surface liquid water or
  ``wet_deposit_density`` (500 kg/m³) for positive water. Bare faces and missing
  liquid-water data use ``deposit_density``. SnowSlide reads ``Sliq[0]`` once at
  the start of the event. FSM and Crocus supply the retained water in their
  top layer. Snobal apportions retained liquid by the surface layer's share of
  total snow thickness, as in its refreezing calculation. Receiving-pack
  wetness is an experimental proxy for avalanche-debris wetness.

Each column removes gross avalanche release and wind erosion from the old pack.
Incoming avalanche and wind SWE add independently. For a single incoming layer
with masses :math:`m_a, m_w` and deposit densities :math:`\rho_a, \rho_w`, the
added thickness is :math:`m_a/\rho_a + m_w/\rho_w` and its density is total
incoming mass divided by that thickness. Wind deposition uses 300 kg/m³
(Snobal uses its configured ``drift_density``). Atmospheric snowfall and rain
retain their own inputs.

Event timing and boundaries
---------------------------

One CHM call runs a released event to completion. The solver advances a
dimensionless event clock within that CHM timestep. The first trial interval is
``event_step`` (default 0.25). It also caps the interval until 90% of the
released mass has settled or left the domain. With ``adaptive`` enabled (default),
subsequent intervals can grow by up to a factor of two per accepted step,
up to ``event_tail_max_step`` (default: the larger of 1024 and ``event_step``).
Set both options to the same value to keep one cap throughout the event.

At every adaptive interval, compare one full step against two half steps from
the same initial state. For mobile SWE, the step's deposition and the step's
export per unit area, take the maximum across faces and fields of

.. math::

   E = \frac{|u_{\rm fine}-u_{\rm coarse}|}
            {a+r\max(|u_{\rm fine}|,|u_{\rm coarse}|)}.

Defaults are ``event_abs_tol`` = 0.1 mm SWE and ``event_rel_tol`` = 0.01.
Accept the two-half-step result when :math:`E\leq 1`. Halve and retry on error
or failed nonlinear convergence. A successful retry caps the next trial at its
accepted interval. Failure at ``min_event_step`` (default
:math:`10^{-5}`) aborts the event before committing any coupling increments.
With ``adaptive`` set to false, the solver uses ``event_step`` throughout unless
a convergence failure requires subdivision. The larger tail cap applies only
to adaptive integration.

Each positive release takes at least one accepted interval. The event then
settles the remaining mobile mass in place and checks the water budget when
either of these conditions holds:

* Remaining mass is at most :math:`10^{-8}` of released mass.
* Remaining mass in kg divided by the smallest land-face plan area in m² is
  at most ``event_tail_abs_tol`` in mm SWE. This defaults to ``event_abs_tol``
  (0.1 mm). Set it to zero to use only the relative mass criterion.

The second condition bounds the effect of stopping on any one face in this
event, even if all remaining snow would have reached that face. The maximum
change in total boundary export is the remaining mass. This lets a nearly
level track finish once even its most concentrated possible deposit is below
the selected SWE tolerance.

Set ``config.snowslide_pde.log_timing`` to ``true`` to write one timing line
on rank zero per completed CHM timestep. It reports accepted and rejected event steps,
residual evaluations, diagonal sweeps and linear solves. The total module time, time in the two
halo exchanges across all residual evaluations, and time computing the ILUT
factors are each reported in seconds on the slowest rank for that measurement.
The log includes elapsed dimensionless event time, the next trial interval,
the current ceiling (``step_limit``), the largest accepted interval
(``largest_step``), the fraction of accepted steps taken at their active
ceiling (``cap_fraction``), and the first accepted step
at which 99.99% of the release had settled or left the mesh (``step_99_99``
is zero if that milestone was never reached). Progress lines at 1,000 and
10,000 trials report the same event state, including released, remaining and
stopping masses in kg. ``rejected_accuracy`` counts failed full-step versus
half-step comparisons. ``rejected_implicit`` counts trials in which one of
the implicit advances failed. Timing is disabled by default. The 100,000-trial
guard reports that state and peak mobile SWE even with timing disabled.

Domain edges and interfaces with water faces are closed. A positive face
parameter ``snowslide_outlet`` opens its exterior edges to outward transport.
The boundary flux uses the reconstructed interior slope. Geographic meshes
need plan area in square metres in the ``area`` parameter.

Outputs
-------

* ``avalanche_release_swe`` and ``avalanche_deposit_swe`` are gross event
  release and deposition in mm SWE per face.
* ``avalanche_deposit_density`` is the bulk density in kg/m³ assigned by
  SnowSlide on that face for this CHM timestep.
* ``avalanche_export_volume`` is water-equivalent volume exported at exterior
  edges, in m³ per face per CHM step.
* ``delta_avalanche_mass`` is net deposited minus released water-equivalent
  volume in m³ per face. ``delta_avalanche_snowdepth`` is the corresponding
  change in slope-normal snow depth multiplied by plan area, in m³ per face.
  Their ``_sum`` fields accumulate over CHM steps.
* ``maxDepth`` is the local holding threshold expressed as slope-normal depth
  in metres. Release eligibility is evaluated separately.

Face variables prefixed with ``snowslide_pde_`` are working storage for MPI
halo exchange during the solve.

References
----------

Bernhardt and Schulz (2010), *SnowSlide: A simple routine for calculating
gravitational snow transport*, https://doi.org/10.1029/2010GL043086.

Vionnet et al. (2021), *Multi-scale snowdrift-permitting modelling of mountain
snowpack*, https://doi.org/10.5194/tc-15-743-2021.
