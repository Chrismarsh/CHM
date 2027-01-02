SnowSlide on the triangular mesh
================================

The ``snowslide_pde`` module releases the portion of snow above a slope-dependent
holding capacity that has access to downhill relief. It routes this mobile mass over
CHM's triangular faces. A face can receive snow, retain part of it, and pass the
rest farther downslope during the same CHM timestep.

CHM requires SUNDIALS with CVODE and MPI parallel vectors (see :doc:`build`).
CVODE advances transport and deposition together using variable-step
backward differentiation formulas (BDF).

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
  canopy protection and coefficients ``avalache_mult`` (3178.4) and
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

For unequal lengths, SnowSlide fits the stationary surface at each rate
evaluation and exchanges both gradient components together. It projects
the normal and tangential components of the total head gradient onto the
current mobility tensor. Near a level stationary surface the transverse
correction is multiplied by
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

A limited linear reconstruction estimates the donor's mobile SWE at the
edge midpoint using neighbouring land faces (Barth and Jespersen, 1989).
The limiter keeps the estimate within the range of local cell means
while preserving a positive donor's connection to a dry neighbour.
Across MPI partitions, neighbouring ranks exchange mobile SWE and head,
then share the reconstructed gradients for the edge calculation. The
limited mobile, total head and (for anisotropy) stationary gradients all
depend on the same neighbouring means. Their owners send the fitted
gradients and the one-hop activity flag together in the second exchange.

Domain edges and interfaces with water faces are closed. A positive face
parameter ``snowslide_outlet`` opens its exterior edges to outward transport.
The boundary flux uses the reconstructed interior slope. Geographic meshes
need plan area in square metres in the ``area`` parameter.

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

The relaxation time is fixed at one dimensionless event unit. The exchange
conserves :math:`m+D` locally. For example, consider a face with 20 mm of
room, 100 mm of fresh deposit and no mobile snow. If an exit opens fully,
up to 80 mm can return to flow. With the equilibrium held at 80 mm and
ignoring transport, after :math:`\ln 2` event units 40 mm is mobile and
60 mm remains deposited. During routing, SnowSlide recomputes the equilibrium
as the mobile layer and deposit surface evolve. Initially sheltered snow
stays in the original column.

Calibration and snow-column coupling
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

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

Independent release regions
~~~~~~~~~~~~~~~~~~~~~~~~~~~

After screening the release across the mesh, SnowSlide adds a buffer of
land faces around every face that releases snow. Each ring reaches one
face farther across shared edges. Set ``region_buffer_rings`` to an
integer of at least 3 (default 4). Each connected set of buffered
faces forms one region with its own CVODE clock. Faces stay on their
original MPI ranks. A region on one rank uses ``MPI_COMM_SELF``. A shared
region uses a communicator containing only its owning ranks.

The buffer can grow as snow runs onto initially dry terrain. The outer
two rings next to excluded land protect the two-ring flux calculation.
If mobile or total event SWE reaches either ring, even during a trial
evaluation, SnowSlide expands the region and repeats the solve from the
original release. Regions that touch after expansion merge and restart
together, even if one had already settled. Unaffected regions keep their
results. Only the final result reaches the snow columns. The buffer
introduces no outlets and places no fixed limit on runout distance.

A larger buffer can avoid repeated solves on long tracks but includes
more quiet faces and can join otherwise independent releases. Grouping
changes which faces share an adaptive interval and a settlement target,
so deposits can differ from a whole-domain solve even with identical
physics and tolerances. For a small connected land mesh, a buffer that
covers the mesh provides a single-region reference.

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

The absolute tolerance :math:`a` is ``cvode_abs_tol`` (default ``1e-4`` mm
SWE, positive). The relative tolerance :math:`r` is ``cvode_rel_tol``
(default ``1e-4``, nonnegative). CVODE divides each estimated local error
by :math:`a+r|u|`. SnowSlide uses the largest absolute weighted component
over all faces and ranks in the region for both Newton convergence and the
BDF error test. Appending quiet faces cannot dilute an isolated error.
The most demanding component limits the step in that region. Tolerances can
require more steps than the previous domain RMS test, especially near a
drying front. The tolerances control estimates per step and do not bound
the accumulated error in a deposit.
``cvode_max_order`` defaults to 2. Set it to 1 to restrict CVODE to backward
Euler with the same coupled equations.

For regions that pass the mass test long before every face meets
the local limit, ``cvode_tail_mobile_abs_tol`` optionally changes the
absolute tolerance on :math:`m` alone. It defaults to ``cvode_abs_tol``.
For example, to test 0.05 mm mobile SWE accuracy in the tail while
retaining 0.001 mm for total event SWE and export, use these settings
inside ``config.snowslide_pde``.

.. code-block:: json

   {
       "cvode_abs_tol": 0.001,
       "cvode_rel_tol": 0.0001,
       "cvode_tail_mobile_abs_tol": 0.05,
       "log_timing": true
   }

The new scale applies to the next interval's Newton and BDF error
weights after an accepted step meets the region's target while at least
one face exceeds the local limit. Only ranks in that region switch. A rebound
above the mass target restores the original scale for the next interval.
The switch keeps the BDF history. Fluxes, remobilization, the linear
defect test and the projection limits below retain their original
definitions. Both settlement tests and the mass audit still apply.
A larger tolerance can change routing, so compare deposits as well as
timings on the same initial state. With the local test disabled there
is no interval eligible for this option.

Before accepting each interval, a projection corrects the mobile fraction
at fixed total. If the correction exceeds :math:`a+r|m_i|`, CVODE retries
the interval across the region. A negative total or export forces a retry
unless setting it to zero would add at most :math:`10^{-9}` mm SWE and at
most one interval's share of the mass budget. This second limit divides
the allowed imbalance in kg by the initial 100,000 intervals. It matters
for small releases on large triangles, where even a tiny depth correction
can add appreciable mass. Both limits apply to each component on each face.
If a solve continues beyond 100,000 intervals, SnowSlide first checks
the mass in the region plus cumulative export against its release.
It subtracts the absolute imbalance from the original allowance and
divides what remains over the 100,000 possible extra intervals. This
can only tighten the projection limit. The final domain audit still
checks the sum over all faces and intervals.

At every rate evaluation, SnowSlide recomputes the donor reconstruction,
stationary surface, head gradients and accessible exits using the current
mobile and deposited masses. In each Newton solve, SnowSlide eliminates
the total and export corrections locally.
The remaining linear system uses one mobile unknown per face. The approximate
Jacobian holds edge reconstructions fixed and includes the sensitivity of
local exchange to the deposit height. The rates still use the live state.

The first rate evaluation of each attempt builds all regional rows. Subsequent
evaluations refresh the rows within two edges of any change in mobile
SWE or freshly deposited SWE. The comparison is exact and uses the
immediately preceding evaluation, including rejected trials. The first
ring accounts for changes in reconstructed profiles. The second ring
includes all fluxes using those profiles, even across MPI boundaries.
A dry face can start receiving snow and an unchanged deposit can remobilize
when a neighbour changes. There is no minimum SWE for activation.

Outside both rings the module reuses the rates and derivatives for the
identical inputs. These rates can be nonzero. Each evaluation restores
the original local derivative before reusing a row that previously had
a Newton secant. CVODE still receives all three rates on every face and
the linear solve can propagate corrections beyond the refreshed region.

At a break in slope, two Newton iterates can alternate between an open
and a closed exit while the total SWE on the face barely changes. The
derivative on either side can underestimate the change in the exchange
rate :math:`R`. For successive evaluations at the same trial time,
SnowSlide estimates the slope at fixed :math:`S=m+D` from

.. math::

   k_{\mathrm{sec}}=\frac{\Delta R-R_D\,\Delta S}{\Delta m},
   \qquad R_D=\frac{\partial R}{\partial D}.

This estimate is used only when :math:`|\Delta m|>0.01(a+r|m|)`,
:math:`|\Delta S|<0.1|\Delta m|` and the finite slope exceeds the
current damping :math:`R_m-R_D`. Only the mobile derivative in the
Newton matrix changes. Each new trial time starts with the original
derivatives. SnowSlide allows up to six Newton iterations per solve so
the corrected slope can take effect. CVODE still retries on divergence
and applies the same error and projection tests.

A predictor can put a drying donor below zero. Let :math:`P(y)` be the state
used for the rates, with nonnegative total and mobile SWE bounded by that
total. With :math:`d=P(y)-y`, the Newton solve uses

.. math::

   (I-\gamma J)x=b-d,\qquad \Delta y=d+x.

Here :math:`b` is the original Newton right-hand side. This evaluates both
rates and increments about the same physical state. For backward Euler
and a donor draining at rate :math:`km`, the update gives
:math:`m_{\rm old}/(1+hk)` even for a negative predictor. The shift only
affects Newton iterations. The acceptance and conservation tests above
are unchanged.

CVODE can skip an iterative linear solve when the weighted right-hand
side is small. With a custom solver and projection, CHM sets this shortcut
threshold near machine precision so the local defect check runs.

Short intervals often give a diagonally dominant system. SnowSlide tries up
to five batches of two forward and backward Gauss–Seidel sweep pairs.
Each solve starts from zero and visits rows reachable from the shifted
right-hand side through nonzero matrix coefficients, in local face order.
A new correction across a partition can expand this list before the next
batch. Ranks in the region participate even when their local work list is empty.
After each batch it exchanges the corrections at partition boundaries and
checks the full linear residual across the region. The defect, scaled by the
smaller of the plan area and the shifted diagonal, must be at most 1% of
:math:`a+r|m_i|` on every face.

The sweep recovers total SWE from the fluxes so the two sides of an
interior edge cancel. Immediately after a halo exchange this total can
differ from the sum of the local mobile and deposit estimates by the row
residual divided by face area. At a drying front that difference can
exceed the snow left on the face. If the total would violate the projection
limit and the discrepancy exceeds that limit, the solver continues
the same linear solve. This lets the next sweep use the updated neighbour
values before CVODE decides whether to shorten the interval.

If either check still fails after five batches, CHM solves the same system
on its Trilinos graph with Belos GMRES and Ifpack2 ILUT. After GMRES
converges, one halo exchange shares the mobile increments. The solver then
recovers total SWE from the paired fluxes just as it does for the sweeps.
This prevents the residual of an approximate GMRES solution from appearing
as added or lost mass. CVODE still checks Newton convergence, the inventory
constraints and the BDF error.

Even a well-resolved linear system can give a negative total if the
update changes which edges carry snow. For backward Euler, a donor with
zero inventory cannot send snow out, so a negative total cannot solve
the implicit balance. If any face falls below its roundoff limit at
order one, the region's ranks recompute the rates at the candidate state
:math:`y+x` and form a new Newton right-hand side

.. math::

   b(y+x) = b(y) - x + \gamma \left[f(y+x)-f(y)\right].

Here :math:`x` is the cumulative update at the same trial time. CHM allows
at most two extra solves per Newton iteration and returns the combined
update to CVODE for its usual convergence, projection and error tests.
At order two, the history term itself can cause an undershoot. Those
trials follow CVODE's normal retry path.

Event timing and completion
---------------------------

One CHM call runs every release region to completion. In each region,
CVODE chooses its first interval and advances a dimensionless event clock
within that CHM timestep. All fractions below use that region's release.
The first interval uses the ``event_step`` ceiling (default 8). After each
accepted interval SnowSlide sets the next ceiling from the regional state.

* Ordinarily ``event_step`` applies while more than 10% of the release is
  mobile. At 10% or less the default ceiling is the larger of 4096 and
  ``event_step``. Remobilization can switch the region back to ``event_step``.
* If **every** face holds at most 0.01 mm of **total event SWE** (mobile
  snow plus fresh deposits), the default ceiling grows automatically,
  even above 10% mobile. On a level surface the driving head and the
  transported layer can both shrink with mobile SWE, making drainage
  extremely slow for a trace release. If snow concentrates above 0.01 mm
  on any face, the ordinary rule applies again on the next interval.

A numeric ``event_tail_max_step`` sets a fixed ceiling for both the tail
and trace films. Setting it equal to ``event_step`` keeps one cap throughout
the event. Setting it to ``"auto"`` enables automatic growth for both.
Automatic growth starts at the larger of 1024 and ``event_step`` and
doubles the ceiling when both the accepted interval and CVODE's next
proposal reach it. Growth stops before clock precision could prevent a
return to ``event_step``. CVODE still chooses and error-tests each interval.
The film rule changes no error weights or settlement criteria.

Each region takes at least one accepted interval. SnowSlide then checks
both limits together in that region after every accepted interval.

* Every face must have at most ``event_tail_abs_tol`` mobile SWE (default
  1 mm). This bounds the final in-place deposit on each face, independent
  of the smallest triangle in the domain.
* At most ``event_tail_rel_tol`` of the released mass may remain mobile
  across the region (default 0.01). At least 99% of each region's release
  must therefore have settled or left the mesh. A large avalanche cannot
  supply extra mass allowance to an independent small one.

For example, under the defaults a release of one million kg must have
at most 10,000 kg still mobile and at most 1 mm SWE on every face.

An explicit ``event_tail_rel_tol`` of zero retains the historical 99.99%
settlement requirement (remaining fraction :math:`10^{-4}`). To disable
only the local test, set ``event_tail_abs_tol`` to zero and supply an
explicit ``event_tail_rel_tol`` greater than zero and less than one.

The initial work budget is 100,000 accepted intervals per regional solve.
SnowSlide samples the region's peak mobile SWE and total mobile mass every
50,000 accepted intervals. At 100,000 and 150,000 intervals an unfinished solve
can earn another 50,000 if exactly one limit is still exceeded and the
excess above that limit has fallen by at least 10% since the last sample.

* If the mass test passes, track the peak SWE above the local limit.
  With a 1 mm limit, a peak of 2 mm must fall to 1.9 mm or less.
  The peak may move between faces or ranks.
* If every face passes the local test, or that test is disabled, track
  the remaining mass above the regional target. With a 10,000 kg target,
  15,000 kg must fall to 14,500 kg or less. A thin layer spread over
  many faces can still exceed this target.

The extension preserves the CVODE history and the same error controls.
SnowSlide still checks both settlement limits after every interval. If
the event cannot continue or remains unsettled at 200,000 intervals,
it raises an error without publishing a partial transfer.

Once the tests pass, SnowSlide deposits the remainder in place. Fresh
deposits could become exposed if the event continued, so these limits
do not bound the difference from a longer integration.
SnowSlide checks the total deposit plus outlet export against the
released mass in each region and again across the full mesh before
publishing transfers. The allowed imbalance in each check is
:math:`10^{-7}\max(1~\mathrm{kg}, M_{\rm released})`.

Diagnostics
-----------

Set ``config.snowslide_pde.log_timing`` to ``true`` to write one timing line
on rank zero per completed CHM timestep. Timing is disabled by default.

``eligible_kg`` is the mass above the calibrated threshold on eligible
faces after wind reservation. ``sheltered_kg`` is the portion left in the
original columns by the initial relief calculation. Their difference is
``released_kg``. These masses describe the current call. When no face
has excess, SnowSlide skips the two release halo exchanges. When all excess
is sheltered, the event needs no transport solves.

The following fields describe how the release split across the mesh.

* ``release_components`` counts connected sets of releasing faces before
  buffering. ``regions`` counts final regions, split into ``local_regions``
  on one rank and ``shared_regions`` spanning several ranks.
* ``region_faces`` is the total number of faces in final regions, including
  their buffers. ``largest_region_faces`` is the size of the largest one.
* ``region_attempts`` counts regional solves. ``region_replays`` counts
  solves repeated after expansion, counting a merged solve once.
  ``region_merges`` counts joins during expansion. ``region_rounds``
  counts the initial pass and each expansion round.
* ``max_region_steps`` is the largest accepted interval count in any
  single attempt. Compare this with the per-solve step budget.
* ``region_work_s`` sums integration times on the lead rank of each
  attempt. Independent regions can run concurrently, so this total
  can exceed the wall time.

Work counters on the completed timestep line sum regional attempts,
including discarded work. A solve spanning several ranks counts once.
For example, two independent regions taking 60,000 intervals each report
``accepted=120000`` and ``max_region_steps=60000``. Neither needs a budget
extension. Progress lines come from each region's lead rank, identify
the region by ``region_id`` and describe only that attempt.

``accepted`` counts completed CVODE intervals. ``rejected`` sums
``error_test_failures``, ``step_solve_failures`` and ``projection_failures``.
``step_solve_failures`` counts attempts where the nonlinear system could
not be solved. CVODE also reports failures inside the nonlinear and
linear solvers as ``nonlinear_failures`` and ``linear_failures``. A single
retry can appear in all three counters. ``exchange_secants`` counts
individual face derivative updates across all ranks, including retries.
It cannot identify which face updated or how much snow it exchanged.

``cvode_order`` gives the order of the last accepted step in a progress
report and the maximum of these final orders in the timestep summary.
``projection_bdf1`` and ``projection_bdf2`` split projection failures by
the order of the rejected trial. ``defect_corrections`` counts extra
first-order corrections, including work on trials that CVODE later retries.
``newton_iterations`` counts Newton iterations and ``residuals`` counts
rate evaluations. ``local_sweeps`` counts forward/backward Gauss–Seidel
pairs for the shifted Newton system and ``linear_solves`` counts calls to
Belos. ``drying_refinements`` counts sweep batches that passed the usual
residual check in the region but needed more work because a drying face
had an unresolved negative total. These refinements stay within the
current Newton solve and do not count as rejected CVODE intervals.

When projections fail, ``negative_total_hits``, ``negative_export_hits``,
``negative_mobile_hits``, ``excess_mobile_hits`` and ``nonfinite_hits`` count
violating faces summed over all rejected trials. A face is counted once
per trial and several faces can reject the same interval. The face
with the most violations in a single attempt is ``projection_gid`` with ``projection_hits`` violations.
``projection_reason``, ``trial_mobile_mm``, ``trial_total_mm`` and
``trial_export_mm`` describe its latest rejected trial. This face may
differ from the peak mobile SWE face in the accepted solution.

The timing line includes the configured ``event_step``. Each region has its
own elapsed dimensionless time (``event_time``), next proposed interval
(``next_step``), current ceiling (``step_limit``), largest accepted interval
(``largest_step``) and step budget (``step_budget``). The timestep summary
reports their separate maxima, which can come from different regions.
``cap_fraction`` is the fraction of all accepted steps taken at their active
ceiling. ``film_steps`` counts accepted intervals taken after every face
in the region passed the 0.01 mm test, including intervals with a numeric
tail cap. It can be nonzero before the mass target is met.
``peak_mobile_mm`` is the maximum mobile SWE before the final in-place deposit.

Within a regional solve, ``step_99_99`` is the first accepted step at which
99.99% of the release had settled or left the mesh. ``seconds_99_99`` reports
wall time to that milestone. ``residuals_99_99`` and ``linear_solves_99_99``
count evaluations and Belos solves through that step, including work on
rejected trials. An attempt finishing before the milestone contributes
zero to all four fields. The timestep summary sums milestone counts and
elapsed times from the lead ranks. These times can overlap, so subtracting
them from timestep wall time does not measure time spent in the tail.

Progress lines at 1,000 and 10,000 accepted steps and each 50,000-step
review include the region's released, remaining and stopping masses in kg.
``target_kg`` is the mass safeguard. ``above_limit_faces`` counts faces still
exceeding ``tail_limit_mm``, even when the region's mass is below target.
The lines also report the global face ID at peak mobile SWE
(the smallest ID on a tie) as ``peak_mobile_gid``
and the mobile mass on that face as ``peak_mobile_kg``. Compare that mass
with ``remaining_kg`` to see whether one face dominates the event.
``previous_kg`` and ``penultimate_kg`` give the region's mobile masses one
and two accepted steps earlier, so a short cycle is easier to spot.
``step_budget`` gives the current maximum number of accepted steps. It
differs from ``step_limit``, which caps the length of one interval.
At a budget review, ``previous_peak_mm`` and ``previous_review_kg`` give
the peak mobile SWE and total mobile mass sampled 50,000 accepted steps
earlier (both zero before the first sample). A failed review logs the
accepted-state rates at the peak even with timing disabled.

``step_mass_target`` and ``seconds_mass_target`` record the first accepted
step meeting the regional mass target and the lead rank's elapsed time
to that step, summed as for the 99.99% milestone. Zero indicates no
crossing. ``mobile_tail_steps`` counts accepted intervals using a distinct
``cvode_tail_mobile_abs_tol``. It can be smaller than the number of
intervals since the first crossing because mobile mass can rebound.

At a progress report, ``error_gid`` and ``error_field`` locate the largest
absolute weighted local error estimate for that accepted interval.
``weighted_error`` is dimensionless, ``error_mm`` is the signed estimate
and ``error_mobile_mm`` is the accepted mobile SWE there. These fields
are omitted for an all-zero estimate. This sample may be on a different
face from ``peak_mobile_gid`` and does not identify earlier failed trials.

Each progress line uses one extra rate evaluation at the accepted state,
included in ``residuals``. On the peak face, ``peak_total_mm`` is mobile
plus freshly deposited SWE and ``peak_exposure_mm`` is the exposed limit.
``peak_lift_rate`` is the upper bound on remobilization.
``peak_exchange_rate`` is positive for deposition and negative for
remobilization. ``peak_transport_rate`` is net transport into the face
including outlet losses. The rates are in mm SWE per unit of event time.

``halo_rounds`` counts calls to exchange face data during this event.
Each rate evaluation takes two rounds, even for anisotropic mobility.
Each sweep batch takes one more. The count also includes release screening
and the final diagnostic exchange, as well as any exchange of a
converged Belos solution. One round can involve
several neighbours or none on a serial run.

The ``max_seconds`` fields ``total``, ``halo`` and ``ilut`` report maxima
over ranks for module runtime, halo exchanges and ILUT factorization,
respectively. Each maximum can come from a different rank. The following
wall times sum to ``r0_total_s`` to the precision of the log. They cover
only rank zero, which may own faces in only a subset of the regions.

* ``r0_residual_s`` measures rate evaluations after deducting face-field halo
  exchanges.
* ``r0_halo_s`` measures those exchanges, including packing and unpacking.
* ``r0_matrix_s`` measures the rest of linear-system setup and bookkeeping,
  including Jacobian and RHS assembly, the CVODE linear sweeps and Tpetra
  matrix finalization.
* ``r0_ilut_s`` measures numeric preconditioner construction.
* ``r0_gmres_s`` measures the Belos reset and solve, including Krylov reductions.
* ``r0_other_s`` includes time integration, other collectives, event
  initialization, final deposition and coupling.

``gmres_iterations`` counts Krylov iterations across all Belos solves.
``gmres_max_iterations`` is the largest count in a single solve.
``gmres_iterations_99_99`` and ``r0_gmres_99_99_s`` record the count and
rank-zero GMRES time up to the 99.99% milestone. Milestone times cover part
of the event and overlap the operation timings above.

Measuring work within a region
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

With ``log_timing`` enabled, ``faces`` counts owned faces across the domain,
excluding ghost copies. The following fractions use the faces in the
regional solve at each sample, including repeated work during replays.

* ``inventory_fraction`` and ``residual_fraction`` give the mean fractions
  with positive event SWE and with recomputed rows per rate evaluation,
  including the full first pass. ``sweep_fraction`` gives the mean fraction
  visited per sweep batch. The final residual check still covers all rows.
* ``solve_attempts`` counts Newton linear systems including defect corrections.
  ``linear_solves`` counts those sent to Belos. ``gmres_samples`` counts
  successful Belos solves used for the graph estimate.
* ``gmres_active_fraction`` counts the mean fraction of faces with a nonzero
  solved mobile correction, including arbitrarily small values.
  ``gmres_max_rank_fraction`` is the largest per-rank mean fraction of local
  faces. ``gmres_rank_fraction`` is the mean fraction of ranks with any
  nonzero correction. A large gap between the busiest rank and the global
  fraction suggests load imbalance.
* ``gmres_graph_builds`` estimates the number of collective graph builds
  across attempts, including the first build in each. Start each attempt
  with an empty set. If a solved correction falls outside the set on any
  participating rank, add all faces with
  nonzero corrections and their immediate neighbours, keeping prior rows.
  ``gmres_buffered_fraction`` is the mean fraction retained after each
  sample. No graph is actually rebuilt. This estimate uses the solution
  after each solve. It cannot guarantee the same support during a future
  reduced solve.
* ``r0_sweep_s`` measures the local sweeps and residual checks, excluding halo
  exchange. ``r0_graph_probe_s`` measures the optional graph estimate, including
  one extra collective per successful GMRES solve. Both are already included
  in ``r0_matrix_s``. Fractions with no samples are logged as zero.

Compare ``r0_gmres_s`` plus ``r0_ilut_s`` with ``r0_total_s``. A small
buffered fraction and few builds per successful solve favour a smaller
graph if those two phases account for substantial wall time. Events
with no Belos calls have no savings in those phases. The production
solver keeps the graph, CVODE vectors and adaptive interval common to
the faces in a regional solve.

Testing independent regions
~~~~~~~~~~~~~~~~~~~~~~~~~~~

The 4,096-face sparse benchmark compares a single connected solve with
the default four-ring buffer. It runs a single chute, two equal releases,
a chute across a partition cut on four ranks, and two unequal releases.
All use the same tolerances. Check deposit differences and imbalance
alongside ``total``, ``max_region_steps`` and ``region_replays``.
The full-width reference includes the cost of expanding the buffer across
the strip. Use the previous executable for a direct runtime comparison.

.. code-block:: bash

   mpiexec -n 4 build/tests/runUnitTests --gtest_also_run_disabled_tests --gtest_filter=SnowSlideEvent.DISABLED_CvodeSparseRegions

Testing tolerance sensitivity
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

The connected-valley benchmark replays a release on 672 faces with 2:1
lateral mobility and the same stopping mass in each run.
The test starts with CVODE defaults, then repeats at absolute tolerances
of 0.001 and 0.01 mm SWE. Each comparison uses the preceding run. It reports
the largest deposit difference in mm SWE, the mass imbalance in kg and
``relocated_fraction``, the sum of absolute destination mass changes
divided by twice the common released mass.

.. code-block:: bash

   mpiexec -n 3 build/tests/runUnitTests --gtest_also_run_disabled_tests --gtest_filter=SnowSlideEvent.DISABLED_CvodeConnectedValley

The 102-face spring benchmark has a saturated runout zone on a
0.1% grade. It compares a uniform 0.001 mm absolute tolerance to
0.05 mm for mobile SWE alone after the regional mass test passes. Both
runs use the default 1 mm and 99% settlement tests. It reports the same
deposit and mass diagnostics as the connected valley.

.. code-block:: bash

   mpiexec -n 1 build/tests/runUnitTests --gtest_also_run_disabled_tests --gtest_filter=SnowSlideEvent.DISABLED_CvodeSpringTail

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

Face variables prefixed with ``snowslide_pde_`` expose scratch values
from the solver. Use ``avalanche_deposit_swe`` for the final deposit.

References
----------

Barth and Jespersen (1989), *The design and application of upwind schemes
on unstructured meshes*, https://doi.org/10.2514/6.1989-366.

Bernhardt and Schulz (2010), *SnowSlide: A simple routine for calculating
gravitational snow transport*, https://doi.org/10.1029/2010GL043086.

Vionnet et al. (2021), *Multi-scale snowdrift-permitting modelling of mountain
snowpack*, https://doi.org/10.5194/tc-15-743-2021.
