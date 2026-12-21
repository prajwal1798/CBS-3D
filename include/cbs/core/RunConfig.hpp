#pragma once

// ================================
// CBS3D
//
// NUMERICAL, PHYSICAL AND OUTPUT CONTROLS FOR ONE CBS3D CALCULATION.
//
// THE STRUCTURE STORES VALUES READ FROM THE CASE PARAMETER FILE TOGETHER WITH
// FIXED TOPOLOGY CONSTANTS FOR A FOUR-NODE LINEAR TETRAHEDRAL ELEMENT.
//
// IMPORTANT CONVENTIONS:
//
//     NDIM   = 3     SPATIAL DIMENSIONS
//     NEP    = 4     NODES PER TETRAHEDRON
//     NSID   = 4     TRIANGULAR FACES PER TETRAHEDRON
//     NSIDP  = 3     NODES PER TRIANGULAR FACE
//     GSDIM  = 6     OFF-DIAGONAL ENTRIES OF A SYMMETRIC 4 x 4 MATRIX
//
// FREE-STREAM ORDERING:
//
//     cinf[0] = Ux
//     cinf[1] = Uy
//     cinf[2] = Uz
//     cinf[3] = PRESSURE
//     cinf[4] = TEMPERATURE
//
// INDEX ZERO IS RETAINED IN FCON AND FDIF SO THAT THEIR ACTIVE ENTRIES MATCH
// THE ONE-BASED NOTATION USED IN THE NUMERICAL DERIVATION.
// ================================

#include "cbs/core/Types.hpp"

#include <array>
#include <string>
#include <vector>

namespace cbs
{
    // ================================
    // ONE DEPTH-DEPENDENT VOLUMETRIC HEAT-SOURCE PROFILE (NUCLEAR HEATING):
    //
    //     EXPONENTIAL : Q(x) = AMPLITUDE * exp(-d(x) / decay_length)  [W/m^3]
    //     TABULATED   : Q(x) = LINEAR INTERPOLATION OF (table_depth,
    //                   table_value) AT d(x)  (USED WHEN table_depth IS
    //                   NOT EMPTY; AMPLITUDE AND decay_length ARE THEN UNUSED)
    //
    //     d(x) = max(0, (x - nuclear_origin) . n)            [m]
    //
    // WHERE n IS THE UNIT NORMAL POINTING FROM THE FIRST-WALL PLANE INTO
    // THE BLANKET.  ONE PROFILE PER MATERIAL ID.
    // ================================
    struct NuclearHeatingProfile
    {
        Int material_id = -1;
        Real amplitude = 0.0;
        Real decay_length = 0.0;
        std::vector<Real> table_depth;
        std::vector<Real> table_value;
    };

    struct RunConfig
    {
        // BASE NAME OF THE CURRENT PROBLEM.
        std::string case_name;

        // --------------------------------------------------------------------
        // LINEAR TETRAHEDRAL TOPOLOGY
        // --------------------------------------------------------------------
        Int ndim = 3;
        Int nep = 4;
        Int nsid = 4;
        Int nsidp = 3;

        // ANNXF STORES THREE NORMAL COMPONENTS AND ONE FACE AREA.
        Int ndim1 = 4;

        // PER-ELEMENT GRADIENT STORAGE:
        //
        //     ndim * nep + 1 = 3 * 4 + 1 = 13
        Int gdim = 13;

        // SIX OFF-DIAGONAL PAIRS OF A SYMMETRIC FOUR-NODE ELEMENT MATRIX.
        Int gsdim = 6;

        // BOUNDARY-FACE RECORD:
        //
        //     1..3  FACE NODES
        //     4     LOCAL FACE NUMBER
        //     5     PARENT ELEMENT
        //     6     BOUNDARY IDENTIFIER
        Int bsid = 6;
        Int nsidpl = 4;
        Int nsidpe = 5;

        // --------------------------------------------------------------------
        // MESH SIZES
        // --------------------------------------------------------------------
        Int npoin = 0;
        Int nelem = 0;
        Int nboun = 0;
        Int nbw = 0;
        Int nflag = 0;

        // --------------------------------------------------------------------
        // MAIN SOLVER CONTROLS
        // --------------------------------------------------------------------
        Int solver_opt = 1;
        Int restart_opt = 0;
        Int temp_calc = 0;
        Int ntime = 0;
        Int transient_on = 0;
        Int dtfixed = 0;
        Int iwrite = 1;
        Int convection_type = 0;
        Int pnode = 1;
        Int runtime_mod = 0;

        // LEGACY OUTPUT AND DIAGNOSTIC CONTROLS RETAINED BY THE INPUT FORMAT.
        Int write_output = 0;
        Int paraview_output = 0;
        Int tecplot_output = 0;
        Int nusselt_calc = 0;
        Int nusselt_flag = 0;

        // ENABLED STEADY-STATE CHECKS.
        Int vel_check = 0;
        Int temp_check = 0;

        // INCLUDE THE SPALART-ALLMARAS RESIDUAL IN THE STEADY-STATE STOP RULE.
        //
        // VELOCITY AND PRESSURE CAN SETTLE WHILE nu_tilde IS STILL EVOLVING,
        // BECAUSE THE SA EQUATION IS ADVANCED EXPLICITLY ALONGSIDE THE FLOW AND
        // RELAXES ON ITS OWN TIMESCALE.  STOPPING ON THE FLOW RESIDUALS ALONE
        // CAN THEREFORE TERMINATE A RANS CALCULATION WHOSE EDDY VISCOSITY, AND
        // HENCE WHOSE SKIN FRICTION, HAS NOT CONVERGED.  DISABLED BY DEFAULT SO
        // THAT EXISTING CASES KEEP THEIR PREVIOUS STOPPING BEHAVIOUR.
        Int sa_check = 0;

        // RESTART, WALL AND ITERATION BOOKKEEPING.
        Int istart = 1;

        // EXTREMA OF THE ELEMENT TIMESTEP FIELD UNDER LOCAL TIMESTEPPING,
        // PUBLISHED BY THE DISTRIBUTED LOOP FOR THE ITERATION MONITOR.  NOT READ
        // FROM THE PARAMETER FILE.
        // SAFETY MARGIN FOR THE FROZEN LOCAL-TIMESTEP FIELD.
        //
        // A REFRESH IS TRIGGERED WHEN THE FROZEN TIMESTEP OF ANY ELEMENT EXCEEDS
        // THIS FRACTION OF THAT element's CURRENTLY STABLE TIMESTEP.  BELOW ONE
        // THE FIELD IS REFRESHED BEFORE IT ACTUALLY BECOMES UNSTABLE, WHICH IS
        // WHAT MAKES THE SCHEME SAFE AS nu_tilde GROWS AND THE SA DIFFUSION
        // LIMIT TIGHTENS.
        Real lts_refresh_margin = 0.8;

        // NUMBER OF REFRESHES PERFORMED, REPORTED BY THE MONITOR.
        Int lts_refresh_count = 0;

        Real lts_dt_min = 0.0;
        Real lts_dt_max = 0.0;
        Int iitime_start = 1;
        Int npoin_wall = 0;
        Int itrail = 0;
        Int bc_fixed = 0;
        Int first_access = 1;
        Int iiter = 0;
        Int iiter_total = 0;

        // FREE-STREAM VALUES: UX, UY, UZ, PRESSURE AND TEMPERATURE.
        std::array<Real, 5> cinf =
        {
            0.0, 0.0, 0.0, 0.0, 0.0
        };

        // CBS TIME-WEIGHTING PARAMETERS.
        std::array<Real, 2> theta =
        {
            0.0, 1.0
        };

        Real dtfix = 0.0;
        Real dtreal = 0.0;
        Real csafm = 0.0;

        // --------------------------------------------------------------------
        // CBS FORMULATION AND TIME-STEP CONTROLS
        // --------------------------------------------------------------------
        // cbs_scheme:
        //
        //     1  SEMI-IMPLICIT PRESSURE-CORRECTION CBS
        //     0  EXPLICIT CBS PATH
        //
        // ilots:
        //
        //     <= -1  fixed global dtfix
        //        1   LOCAL NODAL AND ELEMENT PSEUDO-TIME STEP
        //        2   LOCAL PSEUDO-TIME WITH ADDITIONAL CAP LOGIC
        //     OTHER  CALCULATE LOCAL VALUES, THEN USE THE GLOBAL MINIMUM
        //
        // htype:
        //
        //     1  STANDARD GEOMETRIC ELEMENT LENGTH
        //     2  nodal/SUPG-style CHARACTERISTIC LENGTH
        //     3  GEOMETRIC LENGTH WITH CENTROIDAL VELOCITY
        Int cbs_scheme = 1;
        Int ilots = 0;
        Int htype = 1;
        Int step2_check = 0;
        Int rem_deltp = 0;
        Int beta_opt = 1;
        Int dtfix_end = 0;

        // --------------------------------------------------------------------
        // RESIDUAL, CONSOLE AND VTU OUTPUT
        // --------------------------------------------------------------------
        Int residual_log_enabled = 1;
        Int residual_log_every = 1;
        Int console_log_every = 10;
        Int live_residual_plot = 0;

        Int vtu_output_enabled = 1;
        Int vtu_output_every_iterations = 100;
        Real vtu_output_every_sim_time = 0.0;

        Int write_boundary_debug_arrays = 1;
        Int steady_min_iterations = 5;

        // ARTIFICIAL-DIFFUSION SWITCH RETAINED FOR THE NUMERICAL CONTROLS.
        Int art_diff = 0;

        // --------------------------------------------------------------------
        // PRESSURE CONJUGATE GRADIENT CONTROLS
        // --------------------------------------------------------------------
        // cg_preconditioner:
        //
        //     0  NO PRECONDITIONER
        //     1  JACOBI DIAGONAL PRECONDITIONER
        //
        // cg_conv_test:
        //
        //     1  MAXIMUM ABSOLUTE RESIDUAL
        //     2  RELATIVE L2 RESIDUAL
        //     3  EITHER ABSOLUTE OR RELATIVE CRITERION
        Int cg_preconditioner = 1;
        Int cg_conv_test = 3;
        Int cg_max_iter = 100000;

        Real csafm2 = 2.0;
        Real epsilon1 = 1.0e-6;
        Real deltr = 1.0e20;

        // --------------------------------------------------------------------
        // DIMENSIONLESS PHYSICAL PARAMETERS
        // --------------------------------------------------------------------
        Real re = 0.0;
        Real pr = 0.0;
        Real ra = 0.0;
        Real ri = 0.0;

        // --------------------------------------------------------------------
        // PHYSICAL AND PSEUDO-TIME STATE
        // --------------------------------------------------------------------
        Real rtime = 0.0;
        Real rtime_output = 0.0;
        Real frac = 0.0;
        Real end_rtime = 0.0;

        // NON-DIMENSIONAL MOMENTUM DIFFUSIVITY.
        Real ani = 0.0;

        // --------------------------------------------------------------------
        // THERMAL AND SOURCE CONTROLS
        // --------------------------------------------------------------------
        Real alpha_sf = 1.0;
        Real k_ratio = 1.0;

        // UNIFORM VOLUMETRIC HEAT GENERATION APPLIED TO ALL SOLID ELEMENTS.
        // DIMENSIONAL-MODE UNIT: W/m^3. ZERO DISABLES THE .par-level SOURCE
        // AND LEAVES PER-MATERIAL .matprop QVOL AVAILABLE.
        Real source_solid = 0.0;

        // POSITIVE heat_flux_bc MEANS HEAT ENTERING BC 532.
        Real heat_flux_bc = 0.0;

        // --------------------------------------------------------------------
        // DEPTH-DEPENDENT VOLUMETRIC HEATING (OPTIONAL .par BLOCK)
        // --------------------------------------------------------------------
        // nuclear_heating_on:
        //     0  OFF; Qvol_e KEEPS THE CONSTANT .matprop VALUE
        //     1  Qvol_e(ie) = A_m exp(-d/lambda_m) AT THE ELEMENT CENTROID
        //        FOR EVERY MATERIAL LISTED IN nuclear_profiles
        //
        // nuclear_origin: ANY POINT ON THE FIRST-WALL (PLASMA-FACING) PLANE
        // nuclear_normal: UNIT NORMAL FROM THAT PLANE INTO THE BLANKET
        Int nuclear_heating_on = 0;
        std::array<Real, 3> nuclear_origin = { 0.0, 0.0, 0.0 };
        std::array<Real, 3> nuclear_normal = { 0.0, 0.0, 0.0 };
        std::vector<NuclearHeatingProfile> nuclear_profiles;


        // --------------------------------------------------------------------
        // SPALART-ALLMARAS TURBULENCE CONTROLS
        // --------------------------------------------------------------------
        // turbulence_on:
        //     0  LAMINAR SOLVER PATH; ALL TURBULENCE ARRAYS REMAIN PASSIVE
        //     1  SOLVE AND APPLY THE SELECTED ONE-EQUATION TURBULENCE MODEL
        //
        // turbulence_model:
        //     0  STANDARD SPALART-ALLMARAS MODEL
        //     1  SA-NEG COMPATIBLE BRANCH, RESERVED FOR THE ROBUST VARIANT
        //     2  SSG/LRR-OMEGA DIFFERENTIAL REYNOLDS-STRESS MODEL
        //
        // turbulent_thermal_diffusivity_on:
        //     0  TURBULENT VISCOSITY AFFECTS MOMENTUM ONLY
        //     1  FLUID THERMAL CONDUCTIVITY RECEIVES rho*cp*nu_t/Pr_t
        Int turbulence_on = 0;
        Int turbulence_model = 0;
        Int turbulent_thermal_diffusivity_on = 0;

        // FULLY TURBULENT inlet/farfield WORKING-VARIABLE RATIO:
        //     nu_tilde_inlet = sa_inlet_ratio * nu_molecular
        Real sa_inlet_ratio = 3.0;

        // TURBULENT PRANDTL NUMBER USED ONLY FOR FLUID HEAT-TRANSFER COUPLING.
        Real sa_prandtl_t = 0.90;

        // NUMERICAL PROTECTIONS FOR THE FIRST NON-NEGATIVE SA IMPLEMENTATION.
        Real sa_min_wall_distance = 1.0e-14;
        Real sa_min_stilde = 1.0e-14;
        Real sa_nu_tilde_floor = 0.0;

        // UPPER BOUND ON nu_tilde/nu, ENFORCED AFTER EVERY SA UPDATE.
        //
        // A CONVERGED FLAT-PLATE BOUNDARY LAYER REACHES nu_tilde/nu OF ORDER
        // 1e3; A VALUE FAR ABOVE THAT IS NOT A PHYSICAL STATE BUT A DIVERGING
        // ONE.  BOUNDING IT TURNS AN UNBOUNDED EXPONENTIAL GROWTH INTO AN
        // IMMEDIATE, LOCATED, REPORTABLE FAILURE INSTEAD OF A NON-FINITE
        // EFFECTIVE VISCOSITY DISCOVERED SEVERAL STEPS LATER IN THE MOMENTUM
        // ASSEMBLY.  SET TO ZERO TO DISABLE THE CHECK.
        Real sa_nu_tilde_ceiling_ratio = 1.0e6;

        Int sa_use_stilde_limiter = 1;
        Int sa_implicit_destruction = 1;

        // --------------------------------------------------------------------
        // SSG/LRR-OMEGA REYNOLDS-STRESS MODEL CONTROLS (turbulence_model = 2)
        // --------------------------------------------------------------------
        // READ FROM THE OPTIONAL "reynolds_stress" BLOCK OF THE .par FILE,
        // WHICH IS REQUIRED WHEN turbulence_model = 2 AND REJECTED OTHERWISE.
        //
        // rsm_diffusion:
        //     0  SIMPLE GRADIENT DIFFUSION (TMR SSG/LRR-RSM-w2012-SD)
        //     1  GENERALISED GRADIENT DIFFUSION, DALY-HARLOW (TMR w2012)
        //
        // rsm_momentum_split (ISOTROPIC EDDY VISCOSITY nu_t = k/omega):
        //     0  nu_t ENTERS ONLY THE TIMESTEP BOUND; MOMENTUM SEES -div(R)
        //     1  RELAXED BOUSSINESQ SPLIT
        //            tau = 2 (nu + nu_t) S*(u^n) - R - 2 nu_t Sbar*,
        //            Sbar*^n = Sbar*^(n-1) + theta (S*(u^n) - Sbar*^(n-1)),
        //        WHICH VANISHES AT A STEADY STATE
        //
        // INLET: R_ij = (2/3) k delta_ij, k = 1.5 (Tu U_ref)^2,
        //        omega = k / (r_mu nu).  NO DEFAULTS: THE USER SETS THEM.
        //
        // rsm_wall_treatment:
        //     0  INTEGRATE TO THE WALL, R_ij = 0, omega = 60 nu/(beta1 d1^2)
        //     1  LOG-LAYER WALL FUNCTION ON CHT INTERFACE FACES (REQUIRES
        //        CBS3D_CHT_WALL_TREATMENT=1): R_ij AND omega AT THE WALL NODES
        //        FROM THE SPALDING u_tau (SEE SSGLRROmega.hpp)
        Int rsm_diffusion = 0;
        Int rsm_momentum_split = 0;
        Real rsm_split_theta = 0.5;
        Real rsm_inlet_intensity = -1.0;
        Real rsm_inlet_viscosity_ratio = -1.0;
        Real rsm_inlet_reference_velocity = -1.0;
        Real rsm_k_min = -1.0;
        Real rsm_omega_min = -1.0;
        Int rsm_wall_treatment = 0;

        // REALIZABILITY LIMITER AFTER EACH UPDATE:
        //     0  TMR COMPONENT CONDITIONS (R_aa >= 0, R_ab^2 <= R_aa R_bb)
        //     1  THE ABOVE FOLLOWED BY A POSITIVE SEMI-DEFINITE EIGENVALUE
        //        PROJECTION OF THE FULL TENSOR
        Int rsm_realizability = 1;

        // OPTIONAL DALY-HARLOW TURBULENT HEAT-FLUX CLOSURE (WALL-RESOLVED ONLY).
        // 0 = EXISTING SCALAR SGDH; 1 = GGDH, C_theta USER-SPECIFIED.
        Int rsm_heat_flux_model = 0;
        Real rsm_heat_flux_c_theta = 0.3;

        // SET BY THE .par READER WHEN THE reynolds_stress BLOCK IS PRESENT.
        Int rsm_block_present = 0;

        Real nusselt_Tinf = 25.0;
        Real nusselt_Tref = 100.0;
        Real nusselt_diameter = 1.0;

        // --------------------------------------------------------------------
        // PRESSURE REFERENCES AND DIMENSIONAL MATERIAL MODE
        // --------------------------------------------------------------------
        Real pboundary = 0.0;
        Real outlet_pressure_gauge = 0.0;

        Int dimensional_mode = 0;
        Int material_properties_enabled = 0;
        Int mass_flow_inlet_enabled = 0;

        Real p_ref = 15.5e6;
        Real model_depth = 1.0;

        // --------------------------------------------------------------------
        // INLET CONDITIONS
        // --------------------------------------------------------------------
        // MASS-FLOW VELOCITY MAGNITUDE:
        //
        //     U_in = mass_flow_rate / (rho_in A_in)
        Real inlet_mass_flow_rate = 0.0;
        Real inlet_density = 1.0;
        Real inlet_u = 0.0;
        Real inlet_v = 0.0;
        Real inlet_w = 0.0;
        Real inlet_u_from_massflow = 0.0;
        Real inlet_temperature = 568.15;

        // --------------------------------------------------------------------
        // SOLVER BOUNDARY-CONDITION IDENTIFIERS
        // --------------------------------------------------------------------
        Int bc_adiabatic_prescribed_velocity = 500;
        Int bc_temperature_one_noslip = 501;
        Int bc_temperature_zero_noslip = 502;
        Int bc_temperature_zero_prescribed_velocity = 503;
        Int bc_pressure = 504;
        Int bc_symmetry_no_flux = 506;
        Int bc_bfs_parabolic_inlet = 507;
        Int bc_parabolic_inlet = 508;

        Int bc_velocity_temperature_inlet = 510;
        Int bc_massflow_temperature_inlet = 511;
        Int bc_pressure_outlet = 520;
        Int bc_noslip_adiabatic_wall = 530;
        Int bc_noslip_heatflux_wall = 532;

        // CONFORMAL CHT INTERFACE.
        Int bc_cht_interface = 901;

        // LEGACY HEAT-FLUX MARKER. THIS IS NOT THE CHT INTERFACE IDENTIFIER.
        Int bc_heatflux_marker = 902;

        // --------------------------------------------------------------------
        // OUTPUT-TIME AND CONVERGENCE TOLERANCES
        // --------------------------------------------------------------------
        Real write_time_output = 0.0;
        Real time_output_interval = 0.0;

        Real relToler = 0.0;
        Real absToler = 0.0;

        Real l2norm_vel_tolerance = 0.0;
        Real l2norm_pres_tolerance = 0.0;

        // TOLERANCE ON THE RELATIVE L2 RESIDUAL OF nu_tilde, USED WHEN
        // sa_check IS ENABLED.
        Real l2norm_sa_tolerance = 1.0e-6;
        Real l2norm_temp_tolerance = 0.0;

        // --------------------------------------------------------------------
        // P1 TETRAHEDRAL INTEGRATION CONSTANTS
        // --------------------------------------------------------------------
        // FOR det(J) = 6V:
        //
        //     fcon[1] = 1/24  GIVES V/4
        //     fcon[2] = 1/12  TRIANGULAR CONSISTENT FACE FACTOR
        //     fcon[3] = 1/6   GIVES V
        //     fcon[4] = 1/3   TRIANGULAR FACE FACTOR
        std::array<Real, 5> fcon =
        {
            0.0,
            1.0 / 24.0,
            1.0 / 12.0,
            1.0 / 6.0,
            1.0 / 3.0
        };

        std::array<Real, 3> fdif =
        {
            0.0,
            1.0 / 6.0,
            1.0 / 3.0
        };

        // LUMPED NODAL MASS FOR ONE P1 TETRAHEDRON:
        //
        //     m_a^(e) = V_e/4 = det(J_e)/24
        Real mass_factor = 1.0 / 24.0;
    };
}
