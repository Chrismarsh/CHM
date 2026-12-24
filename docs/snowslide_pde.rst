SnowSlide on the triangular mesh
================================

The ``snowslide_pde`` module releases the portion of snow above a slope-dependent
holding capacity that has access to downhill relief. It routes this mobile mass over
CHM's triangular faces. A face can receive snow, retain part of it, and pass the
rest farther downslope during the same CHM timestep.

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

Use the registered column name ``snobal``, ``FSM``, ``Crocus`` or
``Lehning_snowpack``. SnowSlide saves pending gross transfers,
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

Choosing the event integrator
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

The default ``event_integrator`` is ``"legacy"``. It advances transport
with backward Euler, then exchanges mobile snow and fresh deposits locally.
The experimental ``"cvode"`` option advances transport and exchange together
using SUNDIALS' adaptive backward differentiation formulas (BDF).

For the optional build, export ``CHM_USE_SUNDIALS=ON`` before concretizing
the Spack environment and configure CMake with ``-DCHM_USE_SUNDIALS=ON``
(see :doc:`build`). Add these overrides to a run that already uses
``snowslide_pde`` to test CVODE from the same checkpoint.

.. code-block:: bash

   -c config.snowslide_pde.event_integrator:cvode -c config.snowslide_pde.log_timing:true

A build without SUNDIALS rejects this selection. CVODE requires
``adaptive=true``. To run the reference case with the same binary, change
``cvode`` to ``legacy``. Compare final deposits and outlet export alongside
wall time. The two methods can take different paths through the event even
with identical release and stopping masses.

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

Release on the intact snow surface
-----------------------------------

The selected profile determines the eligible excess :math:`E` (mm SWE).
After any wind erosion, SnowSlide fits the gradient of bed elevation plus
vertical snow depth **before** removing any avalanche snow. This keeps a
neighbour's proposed release from creating an artificial downhill exit.
The same limited edge drops, water mask and open outlets used for settling
give the initial accessible grade :math:`G_0` (m/m), defined below. With no
mobile layer yet, the transverse gradient relative to the stationary surface
is zero, so lateral mobility has no effect on this initial calculation.

The release uses the same exposure rule as settling on a full track,

.. math::

   R = \min(E,\,\rho_{\rm mobile} L_s G_0).

For example, 100 mm of excess SWE on a 0.1% accessible grade with
:math:`L_s=150` m and :math:`\rho_{\rm mobile}=300` kg/m³ releases 45 mm.
The other 55 mm stays in the original snow column at its existing density.
A face with no exit retains all its excess. Only :math:`R` enters the PDE,
the event mass budget and the erosion passed to the snow model. There is no
separate store to checkpoint.

SnowSlide evaluates release once per CHM timestep. If an exit opens during
routing, sheltered snow becomes eligible for reassessment on the next call.
Conversely, changing the density of released snow or filling a downstream
face can close an exit during the event. Some released snow can therefore
settle back on its source face.

Transport and deposition
------------------------

Let :math:`m` be mobile SWE and :math:`D` the fresh deposit still on the face,
both in kg per square metre of plan area. Each event starts with :math:`m=R`
and :math:`D=0`. During dimensionless event time :math:`s`, a positive rate
:math:`d` deposits snow and a negative rate remobilizes it. The stationary
surface :math:`B` includes terrain, retained vertical snow depth and the
vertical thickness of :math:`D`. The flux uses the evolving head :math:`\eta`.

.. math::

   \partial_s m + \nabla\cdot\mathbf q=-d,\qquad \partial_s D=d,\qquad
   \eta=B+m/\rho_{\rm mobile},\qquad
   \mathbf q=-m\,\mathbf K\nabla\eta.

The downhill mobility :math:`\ell_\parallel` is ``mobility_length_m``.
The cross-slope mobility :math:`\ell_\perp` is ``lateral_mobility_length_m``.
Both are finite positive lengths in metres. On a slope the unit vector
:math:`\mathbf t=-\nabla B/|\nabla B|` gives the downhill direction.

.. math::

   \mathbf K = \ell_\parallel\mathbf t\mathbf t^T
             + \ell_\perp (\mathbf I-\mathbf t\mathbf t^T).

Only mobile thickness gradients contribute to cross-slope spreading because
the transverse projection of :math:`\nabla B` vanishes. The effective transverse
diffusivity is :math:`\ell_\perp m/\rho_{\rm mobile}` in m² per unit event time.
For example, increasing lateral mobility from 150 to 300 m at 150 mm mobile
SWE and 300 kg/m³ doubles it from 75 to 150 m² per unit event time.
On a uniform grade :math:`g` with negligible mobile-thickness gradients and
unrestricted settling, :math:`\ell_\parallel g` is the horizontal e-folding
travel distance. On real terrain a wider flow may reach different tracks
and change the final runout.

Omitting ``lateral_mobility_length_m`` inherits the configured downhill
length. Equal lengths use the original scalar flux :math:`-\ell_\parallel m
\nabla\eta` with no additional storage or communication. To test stronger
lateral spreading at the default downhill and shelter lengths, use these
entries inside ``config.snowslide_pde``.

.. code-block:: json

   {
       "mobility_length_m": 150,
       "lateral_mobility_length_m": 300,
       "shelter_length_m": 150
   }

For unequal lengths, the legacy solver fits the stationary surface once per substep
and exchanges its gradient components together. The full and first half step
share this calculation. Each trial projects both normal and tangential
components of the new total head gradient onto the fixed tensor. Near a
level stationary surface the transverse correction is multiplied by
:math:`|\nabla B|^2/(|\nabla B|^2+\epsilon^2)` with
:math:`\epsilon=10^{-8}` m/m. This restores isotropic mobility on flats.

Each interior edge carries one conservative flux. The normal head drop
divided by the normal distance between centroids gives its grade. Multiplying
by edge length integrates the flux across the edge. On a skew pair of triangles
the correction uses the terrain slope along the shared edge and interpolates
the fitted snow-thickness gradients by perpendicular distance.

The corrected geometric drop :math:`h` is limited to the interval between
zero and twice the centre-to-centre head difference. For unequal mobilities,
let :math:`r=\ell_\perp/\ell_\parallel`. The solver adds the projected
transverse correction to :math:`h` and bounds the resulting driving drop
:math:`h_q` between zero and :math:`(1+|r-1|)h`. Each transfer descends in
total head. Equal heads give zero flow, and a blocked exit stays closed.
On skewed triangles these bounds can reduce the projected flux.

Settling uses the accessible outward drop
:math:`\max(0,\min(h,h_q/\min(1,r)))`. This retains the geometric relief
when the flow supports at least the lower principal mobility. As the
projected flow cancels, the exit closes continuously. Higher mobility
alone cannot amplify the inferred relief.

The legacy solver starts each backward-Euler substep with a limited linear
reconstruction that estimates the donor's mobile SWE at the edge midpoint
using neighbouring land faces (Barth and Jespersen, 1989). Its values stay within the local range of
cell means. The limiter also keeps a positive donor connected to a dry
neighbour. One paired halo exchange shares the limited gradients. During
the implicit solve the edge-to-mean ratio stays fixed and multiplies the
current donor mean. A face starting dry uses its current mean as it fills.
Every trial updates the mobile SWE, total head, flux direction and corrected
edge slopes. The stationary surface stays fixed within the substep.
The solver tries a diagonal update followed, when needed, by forward and
backward Gauss–Seidel sweeps over each rank's local Jacobian rows. It checks
each update against the full nonlinear residual across all ranks. If these
corrections converge slowly, it switches to damped Newton using PBSM's
one-layer nearest-neighbour graph, Belos GMRES and Ifpack2 ILUT. Both paths
recover accepted mass from the edge fluxes. Both enforce a positivity
tolerance of at most :math:`10^{-9}` mm SWE.
Each residual evaluation exchanges mobile SWE and surface elevation together,
then exchanges both reconstructed gradient components together. A dry cell
can reuse its previous zero residual and Jacobian row while all adjacent cells
stay dry and the gradients on both sides of every edge remain identical.
Each new substep rebuilds the coefficients.

Reversible deposition
~~~~~~~~~~~~~~~~~~~~~

The accessible downhill head grade :math:`G` has units of m/m.
On an open plane with an inactive limiter it is the magnitude of the fitted
head gradient. Where an exit is restricted, the ratio of the strongest
accessible outward grade to the strongest outward projection of the fitted
slope reduces that gradient magnitude. A direct downhill edge supplies a
lower bound at a local summit. A face with no downhill land neighbour or
open outlet has :math:`G=0`.

Let :math:`C` be the room for new snow in mm SWE immediately after release,
evaluated at the receiving density. It stays fixed during the event. The
available excess is :math:`[m+D-C]_+`, where :math:`[x]_+=\max(x,0)`.
Only snow already released into this event can enter that sum. A face that
retained sheltered excess starts with :math:`C=0`, and a shallow slope
under the paper profile has unlimited room.

The shelter length :math:`L_s` converts an accessible grade to metres of
relief. The corresponding exposed mass is :math:`X=\rho_{\rm mobile} L_s G`.
Reactivating a deposit also requires an exit from the deposit surface
itself. Otherwise a moving layer on a level track can supply the head
difference that repeatedly lifts settled snow back into motion.

On each interior edge, take the smaller of the limited outward head drop
used for exposure and the drop from the stationary surface :math:`B_i` to
the neighbour's total head :math:`\eta_j`. Call the positive part of that
minimum :math:`h_{ij}`. Divide by the normal distance to obtain the exit
grade :math:`G_{D,ij}`. The maximum over accessible edges gives :math:`G_D`.
A marked outlet uses its outward grade directly. Closed and water edges
contribute zero. Define :math:`X_D=\rho_{\rm mobile} L_s G_D`. This limits
only the amount that can return to flow.

.. math::

   m_{\rm eq} = \min\left([m+D-C]_+,\ X,\ m+X_D\right),\qquad
   d=\frac{m-m_{\rm eq}}{\tau},\qquad \tau=1.

The relaxation time is fixed at one dimensionless event unit. After each
implicit transport solve, the legacy integrator freezes the target for the
local exchange. With :math:`f=1-\exp(-\Delta s)`, the proposed deposit
change is :math:`f(m-m_{\rm eq})`.

On steep faces a deposit can be taller than the same SWE in motion.
Lifting the entire deposit can then close the exit that triggered the
lift. The next half-step deposits it again without moving snow downhill.
To prevent this, let :math:`p=\rho_{\rm deposit}\cos\theta` be the SWE
per vertical metre of fresh deposit. When :math:`p<\rho_{\rm mobile}`,
limit the lift through each interior exit to the accessible thickness
:math:`h_{ij}`. On skew triangles much of the centre-to-centre elevation
difference can be along the shared edge. Counting that difference as
available depth can reopen a blocked path every other half-step. The
maximum return to flow through this exit in one interval is

.. math::

   U_{ij}=\min\left(f\rho_{\rm mobile} L_s G_{D,ij},\
                     p h_{ij}\right).

On other slopes and at open outlets use just the first term. Take the
maximum across exits after applying the bound to each one. This leaves
short intervals governed by the original rate as the interval tends
to zero. The update is

.. math::

   \Delta D=\max\left(f(m-m_{\rm eq}),-\max_j U_{ij}\right),\qquad
   (m,D)\leftarrow(m-\Delta D, D+\Delta D).

This conserves :math:`m+D` on each face. The next transport solve uses
both updated masses in its head. For example, a face with 20 mm of room,
100 mm of fresh deposit and no mobile snow can return up to 80 mm to flow
if a downstream exit opens fully. After one half-life (:math:`\ln 2` event
units), 40 mm is mobile and 60 mm remains deposited. The original snow
column supplies no additional release.

``mobility_length_m`` has an experimental default of 150 m.
``shelter_length_m`` defaults to the configured ``mobility_length_m``.
Set all three lengths explicitly to vary each independently.
For example, with a 1% accessible grade and a 50 m shelter length, the
estimated relief is 0.5 m on both a 10 m and a 40 m mesh. The SnowSlide
papers constrain release. Field runout and deposit footprints are needed
to estimate the three lengths. Terrain and fans narrower than a face
remain unresolved on that mesh. ``mobile_density`` (300 kg/m³)
converts SWE to vertical mobile thickness. The default avalanche deposit density
is **400 kg/m³**. SnowSlide uses the receiving face's deposit density for its
remaining holding capacity, the settled snow surface, and the column update.

* ``deposit_density_mode = "constant"`` uses ``deposit_density`` (400 kg/m³).
* ``deposit_density_mode = "wet_dry"`` selects ``dry_deposit_density`` (350 kg/m³)
  for a snow-covered face with zero retained surface liquid water or
  ``wet_deposit_density`` (500 kg/m³) for positive water. Bare faces and missing
  liquid-water data use ``deposit_density``. SnowSlide reads ``Sliq[0]`` once at
  the start of the event. FSM, Crocus and Lehning SNOWPACK supply the
  retained water in their top layer. SNOWPACK includes preferential-flow water.
  Snobal apportions retained liquid by the surface layer's share of total
  snow thickness, as in its refreezing calculation. Receiving-pack
  wetness is an experimental proxy for avalanche-debris wetness.

Each column removes gross avalanche release and wind erosion from the old pack.
Incoming avalanche and wind SWE add independently. For a single incoming layer
with masses :math:`m_a, m_w` and deposit densities :math:`\rho_a, \rho_w`, the
added thickness is :math:`m_a/\rho_a + m_w/\rho_w` and its density is total
incoming mass divided by that thickness. Wind deposition uses 300 kg/m³
(Snobal uses its configured ``drift_density``). Atmospheric snowfall and rain
retain their own inputs.

With SnowSlide enabled, Lehning SNOWPACK 3.7 removes the prescribed mass from
the old surface downward, even when release and deposition occur on the same
face. It creates the incoming snow layers at the combined deposit density,
then processes precipitation with its original rain fraction. With PBSM3D
alone, SNOWPACK uses its existing wind-drift and precipitation treatment.

Coupled CVODE integration
~~~~~~~~~~~~~~~~~~~~~~~~~~

For each face, CVODE evolves mobile SWE :math:`m_i`, fresh deposits
:math:`D_i` and cumulative outlet export :math:`W_i`, all in mm SWE.
Let :math:`F_{ij}` be the signed outward land-edge flux in kg per event
time, :math:`A_i` the plan area in m² and :math:`w_i` the outlet rate
per unit area. The equations are

.. math::

   \frac{dm_i}{ds}=-\frac{1}{A_i}\sum_j F_{ij}-w_i-d_i,\qquad
   \frac{dD_i}{ds}=d_i,\qquad \frac{dW_i}{ds}=w_i.

Internally the second state is :math:`S_i=m_i+D_i`. Its derivative contains
only net transport and export. Evaluating :math:`m_i` in the range
:math:`[0,S_i]` and reconstructing :math:`D_i=S_i-m_i` keeps the partition
between mobile and deposited snow separate from the face's total.
Before accepting each interval, a projection corrects the mobile fraction
at fixed total. If the correction exceeds :math:`a+r|m_i|`, or if total
snow or export would be negative by more than :math:`10^{-9}` mm, CVODE
retries the interval on every rank. The final domain budget check still
applies, including any roundoff corrections at drying fronts.

At every rate evaluation, SnowSlide recomputes the donor reconstruction,
stationary surface, head gradients and accessible exits. It uses the
continuous exchange rate :math:`d_i` above. As the interval shrinks to
zero, :math:`U_{ij}/\Delta s` tends to :math:`\rho_{\rm mobile} L_s G_{D,ij}`.
CVODE uses that rate and rechecks the exit on the evolving surface.
Initially sheltered snow stays in its original column.

In each Newton solve, SnowSlide eliminates deposit and export locally.
The remaining linear system uses one mobile unknown per face. The approximate
Jacobian holds edge reconstructions fixed and includes the sensitivity of
local exchange to the deposit height. The rates still use the live state.

Short intervals often give a diagonally dominant system. SnowSlide tries up
to five batches of two forward and backward Gauss–Seidel sweep pairs.
After each batch it exchanges the corrections at partition boundaries and
checks the full linear residual on all ranks. The defect, scaled by the
smaller of the plan area and the shifted diagonal, must be at most 1% of
:math:`a+r|m_i|` on every face. Otherwise CHM solves the same system on its Trilinos
graph with Belos GMRES and Ifpack2 ILUT. CVODE still checks Newton
convergence and the BDF error after a successful sweep.

Event timing and boundaries
---------------------------

One CHM call runs a released event to completion. The solver advances a
dimensionless event clock within that CHM timestep. Both integrators cap the
interval at ``event_step`` (default 8) until 90% of the released mass has
settled or left the domain. CVODE chooses its own first interval. The legacy
solver starts at ``event_step`` and, with ``adaptive`` enabled (default),
allows growth by up to a factor of two per accepted step.
While at most 10% of the release is mobile, ``event_tail_max_step`` sets the
ceiling. If fresh deposits return to flow and the fraction rises above 10%,
the next trial again uses ``event_step`` as its ceiling.

``event_tail_max_step`` defaults to the larger of 4096 and ``event_step``.
Setting both values equal keeps one cap throughout the event. To restore automatic growth use
``"event_tail_max_step": "auto"``. Its ceiling starts at the larger of 1024
and ``event_step`` and doubles when an accepted interval reaches that ceiling
and the error estimate permits growth. CVODE reports its proposal after
applying the ceiling, so it allows the ceiling to double when both the
accepted interval and the next proposal reach it.

CVODE accuracy controls
~~~~~~~~~~~~~~~~~~~~~~~

The absolute tolerance :math:`a` is ``cvode_abs_tol`` (default ``1e-4`` mm
SWE, positive). The relative tolerance :math:`r` is ``cvode_rel_tol``
(default ``1e-4``, nonnegative). CVODE divides each estimated local error
by :math:`a+r|u|` and tests the weighted root mean square over
all state components on all ranks. A large error on a single face can be
diluted by many inactive faces. These tolerances have no direct conversion
to the legacy maximum-error test. Check sensitivity on the affected tracks.
``cvode_max_order`` defaults to 2. Set it to 1 to restrict CVODE to backward
Euler with the same coupled equations.

Legacy accuracy controls
~~~~~~~~~~~~~~~~~~~~~~~~

The following step-doubling and transport controls, local sweeps and
``min_event_step`` apply to the legacy solver. Both integrators use the
same event stopping tolerances and step ceilings.

The E8 numerical defaults are equivalent to these entries inside
``config.snowslide_pde``. They apply to either release profile.

.. code-block:: json

   {
       "event_step": 8,
       "event_abs_tol": 2.0,
       "event_rel_tol": 0.001,
       "event_transport_abs_tol": 1e-5,
       "event_tail_transport_abs_tol": 1e-5,
       "event_tail_abs_tol": 5.0,
       "event_tail_rel_tol": 0.0,
       "event_tail_max_step": 4096
   }

For bursts that spend most of their time solving for mobile SWE,
``event_transport_abs_tol`` controls how accurately the implicit solver balances
each face within a trial interval (mm SWE). The default is ``1e-5``.
The corrected SWE obtained from the edge fluxes must still be
nonnegative to within ``1e-9`` mm, or the requested tolerance if tighter.
The inner tolerance is capped at the larger of ``1e-9`` mm and ``1e-4`` times
``event_abs_tol``. Fixed-step runs and releases already within the stopping
budget use ``1e-9`` mm or the active setting if tighter.

While at most 0.01% of the release is mobile,
``event_tail_transport_abs_tol`` sets a per-face ceiling for the current
trial. It defaults to ``1e-5`` mm or the active setting if tighter.
For example, ``1e-5`` mm allows a wet face to use up
to that much balance defect. Faces dry at the start of the full trial retain the strict
tolerance. Each face uses its own starting mobile SWE :math:`m_i` (kg/m²) to
set the allowance. For a tail ceiling :math:`b` above the strict floor
:math:`s=10^{-9}` mm, a trial starting with domain mobile mass :math:`M`
and stopping mass :math:`M_*` uses

.. math::

   b_i = \max\!\left(s,\min\!\left(b,\;m_i\,\min(1,r)\,M_* / M\right)\right),

where :math:`r` is ``event_rel_tol``. Multiplication by plan area and summation
bounds the additional balance allowance above the strict floor by
:math:`\min(1,r)M_*` kg per implicit advance. For a 57.55 kg
stopping target and ``event_rel_tol=0.01`` this is about 0.58 kg. The full step and both half
steps use the same allocation from the start of the trial. The ceiling
has the same upper limit relative to ``event_abs_tol`` as the active setting.
A ceiling at or below the strict floor is used uniformly.

The solver uses the largest scaled face defect to check convergence and
decide when a local correction needs GMRES. A change in the relative weights
of wet and dry faces can move that maximum to a different face. In a tail
solve, a correction can reduce the SWE imbalance on many faces and still
make little progress in this norm.

``event_tail_batched_sweeps`` (default ``true``) applies three local
forward/backward Gauss–Seidel pairs to the same Jacobian and right-hand
side before evaluating a corrected state. These extra local passes use the
latest owned increments and require no communication. Each candidate then
takes the full MPI residual and positivity check. If the candidate reduces
the defect, the solver tests for convergence immediately and requires at
least a factor-of-two decrease over three such updates to keep iterating
locally. A stalled local update hands off to GMRES immediately. The limit
of twelve candidates includes the initial diagonal correction.

Setting this option to ``false`` uses one local pair per candidate and
tests for a factor-of-two decrease after each local update. This provides a
same-build timing comparison. Hold both inner tolerances, the time-error
settings and the two event stopping tolerances fixed. Both methods use the
same conservative flux, nonlinear balance, positivity and time-error tests.
The adaptive controller can select different accepted intervals, so compare
final face deposits and outlet export in the replay.

The solver recovers transported SWE from the conservative edge fluxes and
enforces the strict positivity bound throughout. The per-face time-error test
and the released-mass stopping test still apply. The allowance bounds the
implicit equation defect for one solve. Compare final deposits and outlet
export when assessing its effect over an event.

At every adaptive interval, compare one full step against two half steps from
the same initial state. The full step and first half step share the initial
limited mobile-SWE reconstruction. For mobile SWE, signed change in fresh
deposit and export per unit area, take the maximum across faces and fields of

.. math::

   E = \frac{|u_{\rm fine}-u_{\rm coarse}|}
            {a+r\max(|u_{\rm fine}|,|u_{\rm coarse}|)}.

Defaults are ``event_abs_tol`` = 2 mm SWE and ``event_rel_tol`` = 0.001.
These control a single interval's estimated error. Errors can accumulate
throughout the event.
Accept the two-half-step result when :math:`E\leq 1`. Halve and retry on error
or failed nonlinear convergence. A successful retry caps the next trial at its
accepted interval. Failure at ``min_event_step`` (default
:math:`10^{-5}`) aborts the event before committing any coupling increments.
With ``adaptive`` set to false, the solver uses ``event_step`` throughout unless
a convergence failure requires subdivision. The larger tail cap applies only
to adaptive integration.

A long adaptive interval can pass the error check even when both half-steps
together restore the starting mobile and deposited masses. If the change in
domain mobile mass is at most :math:`\min(1,r)` times the stopping mass,
SnowSlide checks for this reversal. It counts the extra mobile SWE relative
to the full step on faces where the full step transfers that amount to the
deposit and the two half-steps restore both inventories, within the balance
tolerance. If the sum in kg can account for the entire excess over the
stopping mass, SnowSlide shortens the next proposed interval to one exchange
time (subject to ``min_event_step``). The ``exchange_refinements`` counter
records these reductions. The accepted state and stopping mass stay intact.

Event completion and diagnostics
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

Each positive release takes at least one accepted interval. The event then
settles the remaining mobile mass in place and checks the water budget when
either of these conditions holds:

* Remaining mass as a fraction of released mass is at most
  ``event_tail_rel_tol`` (default zero, disabling this test for positive mass).
* Remaining mass in kg divided by the smallest land-face plan area in m² is
  at most ``event_tail_abs_tol`` in mm SWE. This defaults to 5 mm independently
  of ``event_abs_tol``. Either stopping tolerance can be zero when the other is positive.

The absolute condition bounds the final in-place addition on any one
face. The relative condition can allow a larger local addition. For example,
``event_tail_rel_tol = 0.0001`` permits stopping when 99.99% of the release
has settled or exited. Both tests measure currently mobile snow. More
deposits could become exposed if the event were continued, so the cutoff
alone cannot bound the difference from a longer integration.
Both integrators check the total deposit plus outlet export against the
released mass before publishing transfers. The allowed imbalance is
:math:`10^{-7}\max(1~\mathrm{kg}, M_{\rm released})`.

Set ``config.snowslide_pde.log_timing`` to ``true`` to write one timing line
on rank zero per completed CHM timestep. It reports accepted and rejected event steps,
residual evaluations, diagonal updates, pairs of local Gauss–Seidel sweeps
(``local_sweeps``) and global linear solves. The total module time, time in
event halo exchanges, and time computing the ILUT
factors are each reported in seconds on the slowest rank for that measurement.
Both integrators log the configured ``event_step``, elapsed dimensionless
event time, the next trial interval,
the current ceiling (``step_limit``), the largest accepted interval
(``largest_step``), the fraction of accepted steps taken at their active
ceiling (``cap_fraction``), and the first accepted step
at which 99.99% of the release had settled or left the mesh (``step_99_99``
is zero if that milestone was never reached). ``seconds_99_99`` reports wall
time to that milestone. ``residuals_99_99`` and ``linear_solves_99_99`` count
the evaluations and global solves through that same accepted interval, including
work on rejected trials. Subtract each from its event total to measure the tail.
All three read zero if the milestone was never reached. ``peak_mobile_mm``
reports the largest mobile SWE on any face just before the final in-place
deposit. Progress lines at 1,000 and 10,000 trials (accepted steps for
CVODE) include released, remaining and stopping masses in kg. Progress
lines also report the global face ID
at peak mobile SWE (the smallest ID on a tie) as ``peak_mobile_gid``
and the mobile mass on that face as ``peak_mobile_kg``. Compare that mass
with ``remaining_kg`` to see whether one face dominates the event.
Timing is disabled by default. The event guard allows 100,000 trials for
legacy or 100,000 accepted steps for CVODE.

CVODE reports ``cvode_order`` for the last accepted step, cumulative
``newton_iterations`` and ``residuals`` (rate evaluations). Its ``rejected``
counter sums ``error_test_failures``, ``nonlinear_failures`` and
``projection_failures`` (inventory retries). For CVODE, ``local_sweeps``
counts sweep pairs for the shifted Newton system, ``linear_solves`` counts
calls to Belos, and the legacy tail GMRES counters stay zero. For legacy, ``rejected_accuracy``
counts failed full-step versus half-step comparisons and ``rejected_implicit``
counts trials in which an implicit advance failed.

``eligible_kg`` is the mass above the calibrated threshold on eligible
faces after wind reservation. ``sheltered_kg`` is the portion left in the
original columns by the initial relief calculation. Their difference is
``released_kg``. These masses describe the current call. When no face
has excess, SnowSlide skips the two release halo exchanges. When all excess
is sheltered, the event needs no transport solves.

The legacy timing line includes the effective step-error and stopping tolerances,
both mobility lengths and the inner balance ceilings (``active_transport_tol_mm``
and ``tail_transport_tol_mm``). It also records ``tail_batched_sweeps`` and the
reason each tail implicit advance first entered GMRES. ``tail_gmres_stalled``
counts local updates that failed to reduce the defect, ``tail_gmres_slow`` counts
insufficient progress over the assessment window, and ``tail_gmres_limit``
counts advances that exhausted their candidate allowance. Their sum counts
the tail advances that used GMRES. Each advance can require several Newton
corrections and hence several global solves. ``local_sweeps`` counts
forward/backward pairs, including the pairs that share a residual evaluation.

For runtime attribution, the following rank-zero wall times sum to
``r0_total_s`` to the precision of the log. They refer to the same rank.
The previously described per-field maxima can come from different ranks.

* ``r0_residual_s`` measures the nonlinear residual or CVODE rate evaluations,
  after deducting face-field halo exchanges. For legacy it includes the
  maximum-defect MPI reduction.
* ``r0_halo_s`` measures those exchanges, including packing and unpacking.
* ``r0_matrix_s`` measures the rest of linear-system setup and bookkeeping,
  including Jacobian and RHS assembly, the CVODE linear sweeps and Tpetra
  matrix finalization.
* ``r0_ilut_s`` measures numeric preconditioner construction.
* ``r0_gmres_s`` measures the Belos reset and solve, including Krylov reductions.
* ``r0_other_s`` includes the legacy local sweeps, error controller, other collectives,
  event initialization and final deposition and coupling.

For legacy, ``r0_defect_reduce_s`` is the portion of ``r0_residual_s`` spent finding
the maximum transport defect across MPI ranks. It includes any time rank
zero waits for other ranks to finish their local residual calculations.
Subtract it from ``r0_residual_s`` to obtain rank zero's local residual work.
The solver measures the existing reduction when ``log_timing`` is enabled.

``gmres_iterations`` counts Krylov iterations across all global linear solves.
``gmres_max_iterations`` is the largest count in a single solve.
``gmres_iterations_99_99`` and ``r0_gmres_99_99_s`` record the count and
rank-zero GMRES time up to the 99.99% milestone. Milestone times cover part
of the event and overlap the operation timings above.

A reproducible, opt-in burst benchmark releases about 173 million kg SWE
on a synthetic connected valley. It runs strict transport, relaxed active
transport, and relaxed active and tail transport (ceilings of ``1e-5`` mm)
from the same snow state. It logs solver costs, checks the domain budget
and compares deposits face by face between successive settings. From a test build, run::

   mpiexec -n 3 build/tests/runUnitTests --gtest_also_run_disabled_tests --gtest_filter=SnowSlideEvent.DISABLED_ConnectedValleyBurst

A second replay compares both local sweep methods on a larger valley release
with the inner tolerances held at ``1e-5`` mm. It runs each method to the
same 57.55 kg target, repeats at 46,084.33 kg, checks the mass budget, and
compares the final deposits on every face::

   mpiexec -n 3 build/tests/runUnitTests --gtest_also_run_disabled_tests --gtest_filter=SnowSlideEvent.DISABLED_ConnectedValleyTail

With SUNDIALS enabled, compare the legacy and coupled solvers with 2:1
lateral mobility and the same E8 stopping mass on the connected valley.
The test starts with CVODE defaults, then repeats at absolute tolerances
of 0.001 and 0.01 mm SWE. Each comparison uses the preceding run. It reports
the largest deposit difference in mm SWE, the mass imbalance in kg and
``relocated_fraction``, the sum of absolute destination mass changes
divided by twice the common released mass.

.. code-block:: bash

   mpiexec -n 3 build/tests/runUnitTests --gtest_also_run_disabled_tests --gtest_filter=SnowSlideEvent.DISABLED_CvodeConnectedValley

Domain edges and interfaces with water faces are closed. A positive face
parameter ``snowslide_outlet`` opens its exterior edges to outward transport.
The boundary flux uses the reconstructed interior slope. Geographic meshes
need plan area in square metres in the ``area`` parameter.

Outputs
-------

* ``avalanche_release_swe`` is the original column removal and
  ``avalanche_deposit_swe`` is the deposit left at event end, including
  the mobile remainder. Both are in mm SWE per face. Internal exchanges
  contribute no additional column erosion or deposition.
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

Barth and Jespersen (1989), *The design and application of upwind schemes
on unstructured meshes*, https://doi.org/10.2514/6.1989-366.

Bernhardt and Schulz (2010), *SnowSlide: A simple routine for calculating
gravitational snow transport*, https://doi.org/10.1029/2010GL043086.

Vionnet et al. (2021), *Multi-scale snowdrift-permitting modelling of mountain
snowpack*, https://doi.org/10.5194/tc-15-743-2021.
