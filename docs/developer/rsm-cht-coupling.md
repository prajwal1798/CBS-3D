# CBS3D: conservative transient RSM–CHT development contract

## Scope and status

Source baseline: uploaded share_code.zip (20 Dec 2026); the reported io/rsm-h5
head 713f3d1 is not accessible on the connected GitHub repository. Apply the patch
only after checking it against the actual Sunbird2 branch. This milestone adds
a wall-resolved, opt-in anisotropic turbulent thermal conductivity. It does not
yet implement thermodynamic feedback, synchronized implicit energy, or a
validated production blanket solution. No frozen-temperature or frozen-flow
approximation is accepted for the final model.

## Governing equations and closure

First verify constant-property incompressible RSM–CHT; then introduce low-Mach
variable-density single-phase water. Let rho be the mean density, u the
Favre-mean velocity (ordinary Reynolds mean at constant density), p the
mechanical pressure, and R_ij the positive Favre covariance of velocity
fluctuations. Use conservative continuity and momentum:

    d_t rho + div(rho u) = 0
    d_t(rho u_i) + d_j(rho u_i u_j)
      = -d_i p + d_j(2 mu S_ij* - rho R_ij) + rho g_i.

The six R_ij equations and omega follow SSG/LRR-w2012-SD by Eisfeld et al.,
with density-weighted storage and transport in the variable-density phase;
retain the published production, pressure-strain and dissipation. Assess
buoyancy/variable-density terms separately; do not claim the constant-density
closure is exact for thermally stratified flows. The relaxed stress split that
vanishes only at steady state is not a physically consistent transient
stabilization; use the unsplit stress term or a consistent implicit/explicit
split that cancels at converged physical time levels.

Thermal equations (low Mach, constant thermodynamic pressure in the first
variable-density model, negligible viscous dissipation/power of pressure;
verify these neglected terms against the physical regime):

    d_t(rho h) + div(rho u h) = div(lambda grad T - rho <u'' h''>) + Q_f
    d_t H_s = div(lambda_s grad T_s) + Q_s
    H_s(T_s) = integral rho_s cp_s(T') dT'.

Here h is fluid specific enthalpy, H_s solid volumetric enthalpy. The same
discrete mass flux is used in continuity, momentum, RSM and enthalpy transport.
At constant properties h = cp(T-Tref) and <u''h''> = cp <u'T'>.
When variable properties are enabled, apply the closure consistently to
enthalpy fluctuations/gradient and validate the thermodynamic approximation;
do not simply replace rho cp in the old temperature equation.

### Phase 1: anisotropic constant-property turbulent heat flux

Daly–Harlow generalized gradient diffusion hypothesis (GGDH):

    <u_i'T'> = - C_theta (k/eps) R_ij d_j T
    k = R_ii/2, eps = C_mu k omega, C_mu = 0.09
    K_ij = lambda delta_ij + rho cp C_theta R_ij/(C_mu omega).

The example literature value C_theta=0.30 is a starting comparison, not a
universal constant or an accuracy guarantee. SGDH remains the default and
mandatory control case. A fair isotropic-limit comparison uses
C_theta=3 C_mu/(2 Pr_t) = 0.15 for Pr_t=0.9, but that is a derived matching
choice, not a new calibrated closure.

For linear tetrahedra, the element-centroid coefficient is evaluated from
averaged nodal R and omega; the constant shape gradients give

    J_ab^diff = - V_e (grad N_a)^T K_e grad N_b
    r_a^diff = sum_b J_ab^diff T_b.

The diffusion matrix is symmetric negative semidefinite and both row and
column sums vanish (apart from floating-point rounding). PSD stresses imply
positive molecular-plus-turbulent conductivity. The code rejects nonfinite
and non-realizable element stresses instead of masking them. The explicit
thermal time-step estimate uses a symmetric-tensor eigenvalue upper bound
(the induced infinity norm); this is not a proof of the fully discrete CFL
condition. Centroid quadrature must be checked by mesh refinement.

Implementation: include/cbs/turbulence/RSMHeatFlux.hpp is shared by
EnergyAssembly::assembleStep4Rhs and EnergyAssembly::elementOperator (used by
both implicit energy solvers). TimeStep.cpp uses the tensor conductivity
bound. RunConfig.hpp/MeshIO.cpp expose the model; NativeArchive metadata records
the model and C_theta. Existing scalar k_eff_e is not the actual GGDH tensor.
AFC and the Kader/Spalding split wall treatment are intentionally rejected
when GGDH is selected; they currently use scalar thermal conductivity. They
must be generalized and independently verified before use on W2.

To enable on a dedicated wall-resolved RSM energy case, append to its .par:

    GGDH_heat_flux: model C_theta
    1 0.30

Require turbulence_on=1, turbulence_model=2,
turbulent_thermal_diffusivity_on=1, temp_calc=1, RSM wall_treatment=0,
rsm_realizability=1. Unset CBS3D_CHT_WALL_TREATMENT and CBS3D_TEMPERATURE_AFC.
Do not switch W2 directly: its existing mesh is not wall resolved.
Model=0 (default) retains SGDH. Do not use this phase to generate FNO data.

## Development order to full coupling

1. Verify existing CBS continuity at global physical dt: remove LTS from
   physical time. Measure post-projection mass residual including per-channel
   flow, not merely the pre-projection RHS. Derive the discrete pressure
   operator from the actual mass/velocity correction (or equivalent
   compatible flux correction); do not assume strong boundary constraints
   preserve the projection. Fix before proceeding.
2. Refactor TransientEnergySolver: persistent sparsity/DOF layout, rebuild
   numeric operator and source terms using current corrected u, R, omega and
   material values every accepted step or nonlinear iterate. Preserve both
   T_s and T_f, including checkpoint and restart; old loadFromState initializes
   T_f from solid T and is not safe to repeat every step. Ensure the wall
   sample column and equal/opposite residual belong to the same fluid DOF,
   including corners. For the current explicit/implicit split this is a
   known unsafe assumption (sample may be another interface node). Prefer
   wall-resolved shared temperature DOFs for verification; no artificial
   log-layer link in that baseline.
3. In distributed production loop only: after CBS momentum predictor,
   pressure correction and RSM update, solve a single implicit fluid/solid
   energy system (Backward Euler initially), with an untouched time-n state.
   At converged nonlinear iterate m, for constant thermal capacitance:
       (C/dt - J^{n+1,m}) T^{n+1,m+1}
           = C T^n/dt + f^{n+1}.
   This is monolithic in thermal unknowns, NOT monolithic in all flow fields.
   Use an independently specified stable spatial stabilization consistent
   with the chosen temporal discretization; do not blindly use pseudo-dt
   characteristic diffusion for implicit steps. Restore/update halo state
   and fail the step on nonconvergence. Separate numerical inner iterations
   from physical time and outputs.
4. Add temperature-dependent transport and IAPWS-IF97 water density/enthalpy
   at thermodynamic pressure (~15.5 MPa) and IAPWS transport correlations,
   plus verified EUROFER properties. Enforce single-phase validity.
   Use the low-Mach EOS and conservative continuity; do not impose div u=0
   when rho varies. Derive the density-dependent pressure correction with
   the same time-level mass flux; use conservative enthalpy storage.
5. Nonlinear block iteration at each physical time step: update properties;
   solve momentum and compatible pressure correction; solve RSM at current
   iterate with fixed time-n state; solve monolithic fluid+solid energy;
   update properties again; repeat until all equation residuals, interface
   flux, and conservation close. Reject/reduce dt on failure. Only then
   advance time. This gives two-way thermal feedback, not a frozen-flow run.
   Use implicit/IMEX flow and RSM terms as needed; implicit energy alone
   does not eliminate their stability limits. Backward Euler is first order;
   verify temporal order before considering BDF2.

## Interface and verification

Wall-resolved perfect-contact CHT: T_f=T_s and
    n_f . q_f + n_s . q_s = 0,
where q=-K grad T and the outward normals oppose. Assemble a conforming
shared thermal DOF with fluid/solid capacities summed, diffusion contributions
on both sides, no imposed interface heat-transfer coefficient.
For wall functions, derive one conservative wall transfer and its Jacobian
with respect to the physical wall/fluid sample temperatures; validate
against wall-resolved cases including corners, U-bends and separation. No
unvalidated double counting of conductivity and wall flux.

Validation gates (proposed tolerances, not achieved):
* Analytical 2-material slab (steady and transient); flux continuity,
  manufactured solution and mesh/time order.
* Existing RSM unit tests and NASA TMR cases. Verify eigenvalue realizability,
  each R_ij and omega residual; not just velocity updates.
* Thermally developed square duct at Pr=1 against Modesti & Pirozzoli DNS;
  spatial profiles of all heat flux components and U,V,W,R_ij, Nu and f.
  Compare SGDH vs GGDH; consider algebraic/differential heat flux only if
  independent data justify complexity. Do not calibrate on blanket results.
* Johnson–Launder heated U-bend, Re=56,000, R/Dh=3.35. Compare the local Nu,
  thermal field and secondary velocities (companion Chang data). Match
  geometry, thermal BCs, inlet development, Re and Pr.
* Coupled manufactured variable-density flow and enthalpy test, then heated
  duct energy balances, three meshes, three time steps and MPI rank changes.
* Blanket: require per-channel mass residual incl storage <0.1% and global
  thermal balance <0.5% of representative heat input before FNO generation.
  These are proposed targets; include absolute residual scales near zero
  heat input and all boundary fluxes. Integrate mass and enthalpy over
  inlet/outlet faces using consistent discrete flux and include storage
  changes. At closed boundaries also audit interface heat balance.
* HDF5 accepted states only: u,p,R_ij,omega,T_s,T_f,rho,h and heat/flow
  diagnostics with time, units, mesh IDs and restart metadata.

## References

- Daly & Harlow (1970), Transport Equations in Turbulence, Phys. Fluids 13,
  2634–2649, DOI 10.1063/1.1692845.
- GGDH expression and example C_theta=0.3: https://www.cfd-sweden.se/lada/postscript_files/jonas_lic.pdf (section 8.2).
- NASA/DLR RSM verification: https://ntrs.nasa.gov/citations/20160006056.
- Modesti & Pirozzoli (2022), Direct numerical simulation of forced thermal
  convection in square ducts up to Re_tau approx 2000,
  https://www.cambridge.org/core/journals/journal-of-fluid-mechanics/article/direct-numerical-simulation-of-forced-thermal-convection-in-square-ducts-up-to-retau-approx-2000/F0E2CE816266A4CBEDC974F720126CCC.
- Johnson & Launder (1985), Local Nusselt number and temperature field in
  turbulent flow through a heated square-sectioned U-bend,
  DOI 10.1016/0142-727X(85)90006-2.
- IAPWS-IF97: https://iapws.org/technical-guidance/release/IF97-Rev.

## Local verification record (21 December 2026)

Repeat from the root of the patched source tree:

```bash
set -e
build=$(mktemp -d)
g++ -std=c++20 -O2 -Wall -Wextra -pedantic -Iinclude \
  tests/Step4SourceSolidValidation.cpp src/assembly/EnergyAssembly.cpp \
  -o "$build/energy_verify"
"$build/energy_verify"
g++ -std=c++20 -O2 -Iinclude tests/ReynoldsStressVerification.cpp \
  src/turbulence/SSGLRROmega.cpp src/assembly/ScalarTransportAssembly.cpp \
  src/assembly/MomentumAssemblyLiu.cpp -o "$build/rsm_verify"
"$build/rsm_verify"
g++ -std=c++20 -O2 -Wall -Wextra -pedantic -Iinclude -c \
  src/io/MeshIO.cpp -o "$build/MeshIO.o"
g++ -std=c++20 -O2 -Wall -Wextra -pedantic -Iinclude -c \
  src/timestep/TimeStep.cpp -o "$build/TimeStep.o"
```

All these commands passed on the uploaded source snapshot. The GGDH test
checks analytical transverse flux, explicit vs implicit element matrix,
internal diffusion conservation, isotropic limit, old scalar path, solid
isolation, and invalid omega/stress rejection. The four prior solid-source
tests and existing RSM verification passed. No MPI/PETSc/HDF5 integration
or physical benchmark run was performed in this environment. Rebuild on
Sunbird2 and verify those targets before accepting a production change.

## Phase 2A: independent post-projection continuity

The distributed production loop emits `CONTINUITY_POST` at console
cadence after Step 3, strong velocity constraints and ghost synchronization.
This is a diagnostic only, not a correction or a stopping criterion.
For constant-density flow, a relative volume-flux imbalance equals the
relative mass-flow imbalance. For variable-density flow a different,
conservative mass diagnostic is required.

- `Qin_m3s`, `Qout_m3s`: sum of negative (magnitude) and positive signed
  P1 face-integrated fluxes over listed exterior fluid faces; not a
  pointwise inflow/outflow split or a port-only metric.
- `Qnet_m3s`: Qout minus Qin.
- `divIntegral_m3s`: sum of fluid-element volumes times the P1 divergence.
- `divL1_m3s`: sum of fluid-element volumes times absolute divergence.
- `divRMS_1s`: volume-weighted RMS divergence.
- `divMinusExterior_m3s`: difference of signed divergence integral and
  exterior net flux; may include flux across unlisted fluid-solid interfaces,
  partition/topology inconsistency or numerical roundoff.
- `relImbalance`: abs(Qnet)/Qin, undefined (NA) if Qin is zero.

The legacy DivRMS output remains unchanged; it is a pre-projection RHS
diagnostic, not the physical volume-weighted post-projection divergence.
The new metric is not a per-channel audit; disconnected channels can mask
each other's signed errors. Verify each coolant channel separately before
accepting a blanket result. No pressure-correction, time integration, wall
or thermal operator is modified in this phase.

The independent analytical test is `physical_continuity` (CTest), or:
```bash
g++ -std=c++20 -O2 -Iinclude tests/ContinuityDiagnosticsVerification.cpp -o /tmp/verify_continuity
/tmp/verify_continuity
```
