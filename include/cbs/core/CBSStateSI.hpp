#pragma once

// ================================
// CBS3D
//
// COMPLETE NUMERICAL STATE OF THE THREE-DIMENSIONAL SEMI-IMPLICIT CBS SOLVER.
//
// THE STRUCTURE STORES:
//
//     MESH CONNECTIVITY AND COORDINATES
//     TETRAHEDRAL AND BOUNDARY-FACE TOPOLOGY
//     VELOCITY, PRESSURE AND TEMPERATURE FIELDS
//     ELEMENT GEOMETRY AND MASS COEFFICIENTS
//     MOMENTUM, PRESSURE AND ENERGY RESIDUALS
//     MATERIAL PROPERTIES FOR CONJUGATE HEAT TRANSFER
//     PRESSURE CG AND BANDED-SOLVER WORK ARRAYS
//     OpenMP ELEMENT-COLOURING DATA
//     CONVERGENCE AND OUTPUT BOOKKEEPING
//
// ALL Array1D, Array2D AND Array3D OBJECTS USE ONE-BASED SCIENTIFIC INDEXING.
//
// IMPORTANT TIME-LEVEL CONVENTION USED BY Solver::advanceOneStep():
//
//     UNKNO, PRES, TEMPERATURE
//         CURRENT SOLUTION BEING ADVANCED
//
//     unkn1, pres1, temperature1
//         COPY OF THE SOLUTION AT THE BEGINNING OF THE CURRENT CBS ITERATION
//
// THEREFORE:
//
//     delta_u = unkno - unkn1
//     delta_p = PRES - pres1
//     delta_T = TEMPERATURE - temperature1
//
// ELEMENT MATERIAL CONVENTION:
//
//     mat_elem(e) = 0      FLUID TETRAHEDRON
//     mat_elem(e) > 0      solid/material TETRAHEDRON
// ================================

#include "cbs/core/Array.hpp"
#include "cbs/core/RunConfig.hpp"
#include "cbs/core/Types.hpp"
#include "cbs/parallel/PartitionMetadata.hpp"

#include <array>
#include <vector>

namespace cbs
{
    struct CBSStateSI
    {
        // NODAL MATERIAL-CONNECTIVITY MASK BITS.
        //
        //     0  invalid/unclassified
        //     1  TOUCHES AT LEAST ONE FLUID ELEMENT
        //     2  TOUCHES AT LEAST ONE SOLID ELEMENT
        //     3  CONFORMAL FLUID-SOLID INTERFACE
        static constexpr Int node_touches_fluid = 1;
        static constexpr Int node_touches_solid = 2;

        // NODAL NO-SLIP CLASSIFICATION BITS.
        //
        //     0  NOT A NO-SLIP NODE
        //     1  BELONGS TO AT LEAST ONE PHYSICAL NO-SLIP BOUNDARY FACE
        //     2  BELONGS TO THE CONFORMAL FLUID-SOLID MATERIAL INTERFACE
        //     3  BELONGS TO BOTH CLASSIFICATIONS
        static constexpr Int node_on_physical_wall = 1;
        static constexpr Int node_on_material_interface = 2;

        // FINAL STRONG NODAL VELOCITY-BOUNDARY TYPE.
        static constexpr Int velocity_bc_free = 0;
        static constexpr Int velocity_bc_prescribed = 1;
        static constexpr Int velocity_bc_noslip = 2;
        static constexpr Int velocity_bc_moving_wall = 3;

        // PRIORITY USED TO RESOLVE OVERLAPPING VELOCITY CONDITIONS.
        static constexpr Int velocity_priority_free = 0;
        static constexpr Int velocity_priority_prescribed = 1;
        static constexpr Int velocity_priority_physical_wall = 2;
        static constexpr Int velocity_priority_moving_wall = 3;
        static constexpr Int velocity_priority_material_solid = 4;

        // --------------------------------------------------------------------
        // PROBLEM CONFIGURATION
        // --------------------------------------------------------------------
        RunConfig cfg;

        // --------------------------------------------------------------------
        // MESH AND LOCAL TOPOLOGY
        // --------------------------------------------------------------------
        Array2D<Int> intma;       // Element connectivity: (nep, nelem)
        Array2D<Int> iside;       // Boundary-face data: (bsid, nboun)
        Array2D<Int> ippn1;       // Local face-to-node map: (nsid, nsidp)
        Array2D<Int> GiD;         // Off-diagonal node pairs: (2, gsdim)
        Array2D<Int> flag_list;   // Boundary flag to BC-number map: (2, nflag)

        Array1D<Int> wall_node_list;
        Array1D<Int> bc_list;

        Array2D<Real> coord;      // Nodal coordinates: (ndim, npoin)
        Array1D<Int> mat_elem;    // Element material: 0 fluid, greater than 0 solid
        Array1D<Int> node_material_mask; // Nodal fluid/solid connectivity bits

        // RECONCILED NO-SLIP CLASSIFICATION FOR EVERY LOCAL NODE.
        Array1D<Int> node_wall_mask;

        // UNNORMALISED AREA-WEIGHTED PHYSICAL-WALL NORMAL sum INDEXED BY LOCAL
        // NODE. INTERFACE-ONLY NODES LEGITIMATELY RETAIN A ZERO VECTOR.
        Array2D<Real> node_wall_normal_sum;

        // RECONCILED PRESCRIBED-PRESSURE CLASSIFICATION:
        //
        //     0  PRESSURE IS NOT PRESCRIBED
        //     1  PRESSURE IS PRESCRIBED AT THIS NODE
        Array1D<Int> node_pressure_fixed;

        // FINAL DISTRIBUTED STRONG VELOCITY-BOUNDARY CLASSIFICATION.
        Array1D<Int> node_velocity_bc_type;

        // FINAL DISTRIBUTED VELOCITY-BOUNDARY PRIORITY.
        Array1D<Int> node_velocity_bc_priority;

        // FINAL PRESCRIBED NODAL VELOCITY:
        //
        //     node_velocity_bc_value(1:3, ip)
        Array2D<Real> node_velocity_bc_value;

        // UNNORMALISED AREA-WEIGHTED BC 511 NODAL NORMAL:
        //
        //     sum OVER INCIDENT INLET FACES OF A_f n_f
        Array2D<Real> node_inlet_normal_sum;

        // NORMALISED OUTWARD BC 511 NODAL NORMAL.
        Array2D<Real> node_inlet_normal;

        // BOUNDARY-TOPOLOGY FLAGS KEPT SEPARATE FROM STRONG VELOCITY STATE.
        Array1D<Int> node_massflow_inlet;

        // FINAL BC 511 P1-profile SUPPORT AFTER ALL VELOCITY PRIORITIES.
        // A VALUE OF ONE MEANS THAT THE MASS-FLOW PROFILE SURVIVES AT THE NODE;
        // WALL, material-solid/interface AND MOVING-WALL OVERRIDES REMAIN ZERO.
        Array1D<Int> node_massflow_profile_active;

        Array1D<Int> node_pressure_outlet;
        Array1D<Int> node_symmetry;

        // OUTWARD UNIT NODAL NORMAL OF THE PRESSURE-OUTLET BOUNDARY, FROM THE
        // AREA-WEIGHTED sum OF ALL INCIDENT OUTLET FACES (RECONCILED ACROSS
        // MPI RANKS). ZERO AT NODES THAT ARE NOT ON AN OUTLET. USED BY THE
        // DISTRIBUTED OUTLET BACKFLOW CONTROL.
        Array2D<Real> node_outlet_normal;




        // --------------------------------------------------------------------
        // PRIMARY SOLUTION VARIABLES
        // --------------------------------------------------------------------
        Array2D<Real> unkno;      // Current velocity: (ndim, npoin)
        Array2D<Real> unkn1;      // Velocity copied at iteration start

        Array1D<Real> pres;       // Current pressure
        Array1D<Real> pres1;      // Pressure copied at iteration start

        Array1D<Real> temperature;   // Current nodal temperature
        Array1D<Real> temperature1;  // Temperature copied at iteration start

        // --------------------------------------------------------------------
        // PREVIOUS PHYSICAL-TIME SOLUTIONS
        // --------------------------------------------------------------------
        Array2D<Real> unknn1;
        Array2D<Real> unknn2;

        Array1D<Real> tempert1;
        Array1D<Real> tempert2;

        // --------------------------------------------------------------------
        // TEMPORARY INTERPOLATED SOLUTIONS
        // --------------------------------------------------------------------
        Array2D<Real> unkno_temp;
        Array1D<Real> pres_temp;
        Array1D<Real> temperature_temp;

        // --------------------------------------------------------------------
        // ELEMENT GEOMETRY AND MASS DATA
        // --------------------------------------------------------------------
        // FLATTENED SHAPE-FUNCTION GRADIENTS:
        //
        //     dN_a/dx_j,  A = 1..4,  j = 1..3
        Array1D<Real> dNkdx;
        Array1D<Real> detJ;       // Element Jacobian determinant = 6 * volume
        Array1D<Real> delte;      // Element pseudo-time step
        // LUMPED ELEMENT NODAL MASS:
        //
        //     m_a^(e) = V_e/4 = det(J_e)/24
        Array1D<Real> elcoe_e;
        // INVERSE ASSEMBLED TIME DIAGONALS:
        //
        //     elcoe2  = [M_u/dt]^-1
        //     elcoe2p = [C_T/dt]^-1
        Array1D<Real> elcoe2;
        Array1D<Real> elcoe2p;
        Array1D<Real> alen_e;     // Element characteristic length

        // --------------------------------------------------------------------
        // NODAL TIME-STEP AND STABILISATION DATA
        // --------------------------------------------------------------------
        Array1D<Real> deltp;
        Array1D<Real> deltp1;
        Array1D<Real> deltp2;
        Array1D<Real> beta1;
        Array1D<Real> alen;
        Array1D<Real> vvis;
        Array1D<Real> velcp;
        Array1D<Int> icflag;
        Array2D<Real> unkno_unit_vec;

        // --------------------------------------------------------------------
        // BOUNDARY-FACE AND WALL GEOMETRY
        // --------------------------------------------------------------------
        Array2D<Real> face_norm;       // Boundary normal components and face area
        Array2D<Real> wall_node_norm;  // Averaged wall normal at each node

        // --------------------------------------------------------------------
        // NODAL DIAGNOSTICS AND COEFFICIENTS
        // --------------------------------------------------------------------
        Array1D<Real> velocity;
        Array1D<Real> velocity_old;
        Array1D<Real> Mdiag_real;
        Array1D<Real> beta;

        // --------------------------------------------------------------------
        // THREE-DIMENSIONAL ELEMENT-FACE DATA
        // --------------------------------------------------------------------
        // AREA-WEIGHTED OUTWARD ELEMENT-FACE NORMALS:
        //
        //     annxf(1:3, FACE, ELEMENT) = A_f n_f
        //     annxf(4,   FACE, ELEMENT) = A_f
        Array3D<Real> annxf;
        Array2D<Int> fedge;       // Face type: 0 interior, 1 velocity BC, 2 exterior
        Array1D<Real> Mconsist;   // Consistent-mass off-diagonal terms
        Array1D<Real> M_diag;     // Consistent-mass diagonal terms

        // --------------------------------------------------------------------
        // ELEMENT MATERIAL PROPERTIES FOR CONJUGATE HEAT TRANSFER
        // --------------------------------------------------------------------
        Array1D<Real> rho_e;
        Array1D<Real> cp_e;
        Array1D<Real> k_e;
        Array1D<Real> mu_e;
        // DERIVED THERMAL PROPERTIES:
        //
        //     rho_cp_e = rho_e cp_e
        //     alpha_e  = k_e / (rho_e cp_e)
        Array1D<Real> rho_cp_e;
        Array1D<Real> alpha_e;
        Array1D<Real> Qvol_e;

        // PLASMA-POWER FACTOR f(t) MULTIPLYING ALL PRESCRIBED HEATING (BC 532
        // FLUX AND VOLUMETRIC SOURCES); 1 UNLESS CBS3D_HEAT_PULSE_FILE IS SET
        // (HeatPulse.hpp).
        Real heat_source_scale = 1.0;


        // --------------------------------------------------------------------
        // SPALART-ALLMARAS TURBULENCE STATE
        // --------------------------------------------------------------------
        // nu_tilde IS THE TRANSPORTED SA WORKING VARIABLE.  nu_t AND mu_t ARE
        // DERIVED QUANTITIES AND MUST NEVER BE PRESCRIBED INDEPENDENTLY.
        Array1D<Real> nu_tilde;
        Array1D<Real> nu_tilde1;
        Array1D<Real> nu_t;
        Array1D<Real> mu_t;

        // TRUE MINIMUM DISTANCE FROM A FLUID NODE TO THE NEAREST PHYSICAL
        // NO-SLIP WALL TRIANGLE.  THIS IS GEOMETRIC DATA, NOT A MESH-LINE
        // INDEX OR NEAREST-WALL-NODE APPROXIMATION.
        Array1D<Real> wall_distance;

        // SA NODAL ASSEMBLY AND DIAGNOSTICS.
        Array1D<Real> sa_rhs;
        Array1D<Real> sa_source;
        Array1D<Real> sa_production;
        Array1D<Real> sa_destruction;
        Array1D<Real> sa_diffusion;
        Array1D<Real> sa_residual;

        // NODAL COEFFICIENT MULTIPLYING nu_tilde_new WHEN THE SA DESTRUCTION
        // TERM IS TREATED SEMI-IMPLICITLY.  IT IS ASSEMBLED ELEMENT BY ELEMENT
        // AND MUST BE SUMMED ACROSS PARTITION INTERFACES BEFORE THE NODAL
        // UPDATE, EXACTLY LIKE sa_rhs.  IT IS KEPT SEPARATE FROM sa_residual SO
        // THAT EACH ARRAY CARRIES ONE MEANING AND THE HALO EXCHANGE IS
        // UNAMBIGUOUS.
        Array1D<Real> sa_destruction_lhs;

        // NUMBER OF LOCAL FLUID ELEMENTS CONTRIBUTING TO EACH node's EDDY
        // VISCOSITY AVERAGE.  STORED AS A REAL SO THAT IT CAN BE REDUCED ACROSS
        // PARTITION INTERFACES WITH THE EXISTING HALO EXCHANGE: THE OWNER NEEDS
        // THE GLOBAL COUNT, NOT ITS LOCAL ONE, OR THE INTERFACE AVERAGE DEPENDS
        // ON HOW THE MESH WAS CUT.
        Array1D<Real> sa_nodal_weight;

        // FROZEN LOCAL PSEUDO-TIMESTEP FIELD.
        //
        // UNDER LOCAL TIMESTEPPING THE ELEMENT TIMESTEP ENTERS THE PRESSURE
        // OPERATOR, SO RECOMPUTING IT EVERY ITERATION WOULD MEAN REASSEMBLING
        // THE MATRIX AND REBUILDING THE MULTIGRID PRECONDITIONER EVERY
        // ITERATION.  THE FIELD IS THEREFORE FROZEN: COMPUTED ONCE, USED UNTIL
        // THE STABILITY MONITOR FINDS IT UNSAFE, THEN REFRESHED.
        Array1D<Real> lts_delte_frozen;
        Array1D<Real> lts_deltp_frozen;
        Array1D<Real> lts_deltp2_frozen;
        bool lts_frozen_valid = false;

        // SET WHEN THE FROZEN FIELD WAS REFRESHED THIS ITERATION, SO THE
        // PRODUCTION LOOP KNOWS THE PRESSURE OPERATOR MUST BE REASSEMBLED
        // BEFORE THE NEXT SOLVE.
        bool lts_operator_stale = false;

        // NODAL TURBULENCE CLASSIFICATION FLAGS.
        Array1D<Int> sa_active_node;
        Array1D<Int> sa_wall_node;
        Array1D<Int> sa_inlet_node;

        // ELEMENT-AVERAGED TURBULENCE QUANTITIES AND EFFECTIVE PROPERTIES USED
        // BY MOMENTUM AND ENERGY ASSEMBLIES.  MOLECULAR VALUES REMAIN STORED IN
        // mu_e AND k_e AND ARE NOT OVERWRITTEN.
        Array1D<Real> nu_tilde_e;
        Array1D<Real> nu_t_e;
        Array1D<Real> mu_t_e;
        Array1D<Real> mu_eff_e;
        Array1D<Real> k_eff_e;

        // --------------------------------------------------------------------
        // SSG/LRR-OMEGA REYNOLDS-STRESS STATE (turbulence_model = 2 ONLY)
        // --------------------------------------------------------------------
        // ALLOCATED BY ReynoldsStressModel::allocate; ZERO-SIZED OTHERWISE, SO
        // THE LAMINAR AND SA PATHS ARE UNCHANGED.  COMPONENT ORDER OF THE SIX
        // STRESSES: 1 R_11, 2 R_22, 3 R_33, 4 R_12, 5 R_13, 6 R_23; ROW 7 OF THE
        // ASSEMBLY ARRAYS IS omega.  R_ij = +<u_i' u_j'> (TMR SIGN).
        Array2D<Real> rsm;            // (6, npoin) R_ij AT THE NEW LEVEL
        Array2D<Real> rsm1;           // (6, npoin) R_ij AT THE OLD LEVEL
        Array1D<Real> rsm_omega;      // omega AT THE NEW LEVEL
        Array1D<Real> rsm_omega1;     // omega AT THE OLD LEVEL
        Array1D<Real> rsm_omega_wall; // WALL omega = 60 nu/(beta1 d1^2)
        Array2D<Real> rsm_wall_state; // (8, npoin) WALL-FUNCTION AREA SUMS: WEIGHT, AREA x R_ij, AREA x omega
        bool rsm_restored = false;    // rsm AND rsm_omega WERE LOADED BY RestartIO
        Array1D<Real> rsm_k;          // NODAL k = R_kk/2 (OUTPUT)
        Array2D<Real> rsm_rhs;        // (7, npoin) EXPLICIT RESIDUAL
        Array2D<Real> rsm_lhs;        // (7, npoin) POINT-IMPLICIT DIAGONAL
        Array2D<Real> rsm_residual;   // (7, npoin) NEW - OLD
        Array1D<Real> rsm_k_e;        // ELEMENT k
        Array1D<Real> rsm_omega_e;    // ELEMENT omega
        Array1D<Real> rsm_f1_e;       // ELEMENT BLENDING F1
        Array1D<Real> rsm_diffusivity_e; // LARGEST TRANSPORT DIFFUSIVITY
        Array2D<Real> rsm_strain_bar_e;  // (6, nelem) RELAXED S* (SPLIT 1)
        // GLOBAL REALIZABILITY CLIP COUNTS OF THE LAST UPDATE:
        //     0 R_aa < 0, 1 |R_ab| BOUND, 2 NEGATIVE EIGENVALUE, 3 omega FLOOR
        long long rsm_clips[4] = { 0, 0, 0, 0 };
        // INLET STATE R_ij = (2/3) k_in delta_ij, omega_in = k_in/(r_mu nu).
        Real rsm_inlet_k = 0.0;
        Real rsm_inlet_omega = 0.0;

        // --------------------------------------------------------------------
        // RIGHT-HAND SIDES AND CORRECTION ARRAYS
        // --------------------------------------------------------------------
        Array2D<Real> rhs;
        Array1D<Real> rhs1;
        Array1D<Real> bc_values;

        Array2D<Real> Dunknn1;
        Array1D<Real> Dtempert1;

        Array2D<Real> Dudtau;
        Array1D<Real> DTdtau;

        // --------------------------------------------------------------------
        // PRESSURE-SYSTEM COEFFICIENTS
        // --------------------------------------------------------------------
        // ELEMENT PRESSURE STIFFNESS COEFFICIENTS:
        //
        //     H_ab^(e) = V_e grad(N_a) . grad(N_b)
        Array1D<Real> pdiagE;
        Array1D<Real> gstifE;

        // TIME-STEP-SCALED PRESSURE OPERATOR USED BY THE LINEAR SOLVER.
        Array1D<Real> pdiag;
        Array1D<Real> gstif;

        // --------------------------------------------------------------------
        // CONJUGATE GRADIENT WORK ARRAYS
        // --------------------------------------------------------------------
        Array1D<Real> apold;
        Array1D<Real> press;
        Array1D<Real> residual;
        Array1D<Real> Mmatrix;
        Array1D<Real> Zip;
        Array1D<Real> pvect;

        // --------------------------------------------------------------------
        // HEAT-TRANSFER DIAGNOSTICS
        // --------------------------------------------------------------------
        Array1D<Real> nusselt_local;
        Array1D<Real> nusselt_point_list;

        // CONVERGENCE MEASURES:
        //
        //     hb[0:2]    u RESIDUAL, FIELD NORM, RHS-SCALE NORM
        //     hb[3:5]    v RESIDUAL, FIELD NORM, RHS-SCALE NORM
        //     hb[6:8]    w RESIDUAL, FIELD NORM, RHS-SCALE NORM
        //     hb[9:11]   PRESSURE RESIDUAL, FIELD NORM, ABSOLUTE UPDATE
        //     hb[12:14]  TEMPERATURE RESIDUAL, FIELD NORM, RHS-SCALE NORM
        std::array<Real, 15> hb{};

        // --------------------------------------------------------------------
        // SOLVER BOOKKEEPING
        // --------------------------------------------------------------------
        Int elemConSize = 0;
        Int iiter = 0;
        Int iiter_total = 0;

        // --------------------------------------------------------------------
        // MPI AND DOMAIN-DECOMPOSITION METADATA
        // --------------------------------------------------------------------
        // THESE FIELDS ARE INTENTIONALLY NON-INVASIVE WHILE THE VALIDATED
        // serial/OpenMP SOLVER STILL OWNS THE COMPLETE GLOBAL ARRAYS.
        //
        // mpi_rank
        //     RANK OF THE CURRENT PROCESS IN THE SOLVER COMMUNICATOR.
        //
        // mpi_size
        //     NUMBER OF PROCESSES IN THE SOLVER COMMUNICATOR.
        //
        // mpi_enabled
        //     TRUE WHEN THE CALCULATION USES MORE THAN ONE MPI RANK.
        //
        // THE OWNERSHIP AND global/local MAPS WILL BE POPULATED BY THE
        // DOMAIN-DECOMPOSITION STAGE. GLOBAL MESH NUMBERING REMAINS ONE-BASED.
        Int mpi_rank = 0;
        Int mpi_size = 1;
        bool mpi_enabled = false;

        // RANK-LOCAL MESH OWNERSHIP, GLOBAL NUMBERING AND NEIGHBOUR MAPS
        // READ FROM THE .mpi PARTITION FILE.
        PartitionMetadata partition_metadata;

        std::vector<Int> owned_elements;
        std::vector<Int> ghost_elements;

        std::vector<Int> owned_nodes;
        std::vector<Int> ghost_nodes;

        // ONE-BASED GLOBAL element/node id -> OWNING MPI RANK.
        std::vector<Int> element_owner_rank;
        std::vector<Int> node_owner_rank;

        // ONE-BASED GLOBAL NODE id -> COMPACT LOCAL id.
        //
        // A VALUE OF -1 MEANS THAT THE GLOBAL NODE IS ABSENT ON THIS RANK.
        std::vector<Int> global_to_local_node;

        // COMPACT LOCAL id -> ONE-BASED GLOBAL node/element id.
        std::vector<Int> local_to_global_node;
        std::vector<Int> local_to_global_element;

        // PRESSURE-ACTIVE OWNERSHIP AND HALO MAPS.
        std::vector<Int> owned_pressure_nodes;
        std::vector<Int> ghost_pressure_nodes;
        std::vector<Int> pressure_global_to_local;

        // ELEMENT COLOURING PREVENTS SIMULTANEOUS OpenMP ASSEMBLY TO THE SAME
        // NODE. ELEMENTS BELONGING TO ONE COLOUR DO NOT SHARE ANY NODE.
        Int ncolor = 0;
        std::vector<Int> color_ptr;
        std::vector<Int> color_elem;

        // PRESSURE COLOURING CONTAINS ONLY PRESSURE-ACTIVE FLUID ELEMENTS.
        Int pressure_ncolor = 0;
        Int pressure_nelem = 0;
        std::vector<Int> pressure_color_ptr;
        std::vector<Int> pressure_color_elem;

        Real ani = 0.0;
        Real deltr6 = 0.0;
        Real deltr116 = 0.0;
        Real bmax = 0.0;
        Real bmax0 = 0.0;
        Real bmax1 = 0.0;

        // LAST PRESSURE-SOLVER CONVERGENCE INFORMATION.
        Int last_cg_iterations = 0;
        Real last_cg_initial_l2 = 0.0;
        Real last_cg_final_l2 = 0.0;
        Real last_cg_relative_l2 = 0.0;
        Real last_cg_max_abs = 0.0;

        // REQUESTED SOLUTION-OUTPUT ITERATIONS AND PHYSICAL TIMES.
        std::vector<Int> output_iterations;
        std::vector<Real> output_times;
        Real next_vtu_output_time = 0.0;

        // ================================
        // DEFINES THE LOCAL TOPOLOGY OF THE FOUR-NODE TETRAHEDRAL ELEMENT.
        //
        // ippn1 STORES THE THREE LOCAL NODES ON EACH FACE. FACE f IS OPPOSITE
        // LOCAL NODE f:
        //
        //     FACE 1: LOCAL NODES 3, 2, 4
        //     FACE 2: LOCAL NODES 3, 4, 1
        //     FACE 3: LOCAL NODES 1, 4, 2
        //     FACE 4: LOCAL NODES 1, 2, 3
        //
        // GiD STORES THE SIX UPPER-TRIANGULAR OFF-DIAGONAL PAIRS OF A SYMMETRIC
        // 4 x 4 ELEMENT MATRIX:
        //
        //     (1,2), (1,3), (1,4), (2,3), (2,4), (3,4)
        // ================================
        void initialise_local_topology()
        {
            cfg.bsid = cfg.nsidp + 3;
            cfg.nsidpl = cfg.nsidp + 1;
            cfg.nsidpe = cfg.nsidp + 2;

            // THREE LOCAL NODES BELONGING TO EACH TETRAHEDRAL FACE.
            ippn1.resize(cfg.nsid, cfg.nsidp);

            ippn1(1, 1) = 3;
            ippn1(1, 2) = 2;
            ippn1(1, 3) = 4;

            ippn1(2, 1) = 3;
            ippn1(2, 2) = 4;
            ippn1(2, 3) = 1;

            ippn1(3, 1) = 1;
            ippn1(3, 2) = 4;
            ippn1(3, 3) = 2;

            ippn1(4, 1) = 1;
            ippn1(4, 2) = 2;
            ippn1(4, 3) = 3;

            // OFF-DIAGONAL NODE PAIRS OF A SYMMETRIC 4 x 4 ELEMENT MATRIX.
            GiD.resize(2, cfg.gsdim);

            GiD(1, 1) = 1;
            GiD(2, 1) = 2;

            GiD(1, 2) = 1;
            GiD(2, 2) = 3;

            GiD(1, 3) = 1;
            GiD(2, 3) = 4;

            GiD(1, 4) = 2;
            GiD(2, 4) = 3;

            GiD(1, 5) = 2;
            GiD(2, 5) = 4;

            GiD(1, 6) = 3;
            GiD(2, 6) = 4;
        }

        // ================================
        // STORES THE PROBLEM SIZES AND ALLOCATES EVERY MESH-DEPENDENT ARRAY.
        //
        // INPUTS:
        //
        //     nelem_in   NUMBER OF TETRAHEDRAL ELEMENTS
        //     npoin_in   NUMBER OF MESH NODES
        //     nboun_in   NUMBER OF TRIANGULAR BOUNDARY FACES
        //     nflag_in   NUMBER OF BOUNDARY-FLAG MAPPINGS
        //
        // ALLOCATION CONVENTION:
        //
        //     ELEMENT ARRAYS       SIZE NELEM
        //     NODAL ARRAYS         SIZE NPOIN
        //     BOUNDARY ARRAYS      SIZE NBOUN
        //     connectivity         (nep, nelem)
        //     coordinates          (ndim, npoin)
        //
        // DEFAULT MATERIAL VALUES DESCRIBE A SINGLE FLUID WITH:
        //
        //     rho = 1, cp = 1, k = 1, mu = 0
        //
        // UNTIL CASE-SPECIFIC FILES OVERWRITE THEM.
        // ================================
        void set_problem_sizes(
            Int nelem_in,
            Int npoin_in,
            Int nboun_in,
            Int nflag_in)
        {
            cfg.nelem = nelem_in;
            cfg.npoin = npoin_in;
            cfg.nboun = nboun_in;
            cfg.nflag = nflag_in;

            elemConSize = cfg.nep * cfg.nelem;

            // MESH AND BOUNDARY DATA.
            intma.resize(cfg.nep, cfg.nelem);
            iside.resize(cfg.bsid, cfg.nboun);
            flag_list.resize(2, cfg.nflag);
            coord.resize(cfg.ndim, cfg.npoin);

            // PRIMARY AND PREVIOUS SOLUTION FIELDS.
            unkno.resize(cfg.ndim, cfg.npoin);
            unkn1.resize(cfg.ndim, cfg.npoin);
            pres.resize(cfg.npoin);
            pres1.resize(cfg.npoin);
            temperature.resize(cfg.npoin);
            temperature1.resize(cfg.npoin);

            unknn1.resize(cfg.ndim, cfg.npoin);
            unknn2.resize(cfg.ndim, cfg.npoin);
            tempert1.resize(cfg.npoin);
            tempert2.resize(cfg.npoin);

            unkno_temp.resize(cfg.ndim, cfg.npoin);
            pres_temp.resize(cfg.npoin);
            temperature_temp.resize(cfg.npoin);

            // RIGHT-HAND SIDES AND ITERATIVE CORRECTIONS.
            rhs.resize(cfg.ndim, cfg.npoin);
            rhs1.resize(cfg.npoin);
            Dunknn1.resize(cfg.ndim, cfg.npoin);
            Dtempert1.resize(cfg.npoin);
            Dudtau.resize(cfg.ndim, cfg.npoin);
            DTdtau.resize(cfg.npoin);

            // NODAL COEFFICIENTS AND DIAGNOSTICS.
            velocity.resize(cfg.npoin);
            velocity_old.resize(cfg.npoin);
            Mdiag_real.resize(cfg.npoin);
            elcoe2.resize(cfg.npoin);
            elcoe2p.resize(cfg.npoin);
            wall_node_norm.resize(cfg.ndim, cfg.npoin);
            wall_node_list.resize(cfg.npoin);
            bc_values.resize(cfg.npoin);
            bc_list.resize(cfg.npoin);
            node_material_mask.resize(cfg.npoin);
            node_wall_mask.resize(cfg.npoin);
            node_wall_normal_sum.resize(cfg.ndim, cfg.npoin);
            node_pressure_fixed.resize(cfg.npoin);

            node_velocity_bc_type.resize(cfg.npoin);
            node_velocity_bc_priority.resize(cfg.npoin);
            node_velocity_bc_value.resize(cfg.ndim, cfg.npoin);

            node_inlet_normal_sum.resize(cfg.ndim, cfg.npoin);
            node_inlet_normal.resize(cfg.ndim, cfg.npoin);

            node_massflow_inlet.resize(cfg.npoin);
            node_massflow_profile_active.resize(cfg.npoin);
            node_pressure_outlet.resize(cfg.npoin);
            node_symmetry.resize(cfg.npoin);
            node_outlet_normal.resize(cfg.ndim, cfg.npoin);

            // ELEMENT GEOMETRY AND COEFFICIENTS.
            dNkdx.resize(cfg.ndim * cfg.nep * cfg.nelem);
            detJ.resize(cfg.nelem);
            delte.resize(cfg.nelem);
            elcoe_e.resize(cfg.nep * cfg.nelem);
            alen_e.resize(cfg.nelem);
            beta.resize(cfg.nelem);

            // NODAL TIME-STEP AND STABILISATION DATA.
            deltp.resize(cfg.npoin);
            deltp1.resize(cfg.npoin);
            deltp2.resize(cfg.npoin);
            beta1.resize(cfg.npoin);
            alen.resize(cfg.npoin);
            vvis.resize(cfg.npoin);
            velcp.resize(cfg.npoin);
            icflag.resize(cfg.npoin);
            unkno_unit_vec.resize(cfg.ndim, cfg.npoin);

            // FACE GEOMETRY AND ELEMENT-FACE CLASSIFICATION.
            face_norm.resize(cfg.ndim1, cfg.nboun);
            annxf.resize(cfg.ndim1, cfg.nsid, cfg.nelem);
            fedge.resize(cfg.nsid, cfg.nelem);
            Mconsist.resize(cfg.gsdim * cfg.nelem);
            M_diag.resize(cfg.npoin);

            // PRESSURE-SYSTEM COEFFICIENTS AND SOLVER WORK ARRAYS.
            pdiagE.resize(cfg.nep * cfg.nelem);
            gstifE.resize(cfg.gsdim * cfg.nelem);
            pdiag.resize(cfg.npoin);
            gstif.resize(cfg.gsdim * cfg.nelem);

            apold.resize(cfg.npoin);
            press.resize(cfg.npoin);
            residual.resize(cfg.npoin);
            Mmatrix.resize(cfg.npoin);
            Zip.resize(cfg.npoin);
            pvect.resize(cfg.npoin);

            // HEAT-TRANSFER DIAGNOSTICS AND MATERIAL DATA.
            nusselt_local.resize(cfg.npoin);
            nusselt_point_list.resize(cfg.npoin);

            mat_elem.resize(cfg.nelem);
            rho_e.resize(cfg.nelem);
            cp_e.resize(cfg.nelem);
            k_e.resize(cfg.nelem);
            mu_e.resize(cfg.nelem);
            rho_cp_e.resize(cfg.nelem);
            alpha_e.resize(cfg.nelem);
            Qvol_e.resize(cfg.nelem);


            // SPALART-ALLMARAS NODAL FIELDS.
            nu_tilde.resize(cfg.npoin);
            nu_tilde1.resize(cfg.npoin);
            nu_t.resize(cfg.npoin);
            mu_t.resize(cfg.npoin);
            wall_distance.resize(cfg.npoin);

            sa_rhs.resize(cfg.npoin);
            sa_source.resize(cfg.npoin);
            sa_production.resize(cfg.npoin);
            sa_destruction.resize(cfg.npoin);
            sa_diffusion.resize(cfg.npoin);
            sa_residual.resize(cfg.npoin);
            sa_destruction_lhs.resize(cfg.npoin);
            sa_nodal_weight.resize(cfg.npoin);
            lts_delte_frozen.resize(cfg.nelem);
            lts_deltp_frozen.resize(cfg.npoin);
            lts_deltp2_frozen.resize(cfg.npoin);

            sa_active_node.resize(cfg.npoin);
            sa_wall_node.resize(cfg.npoin);
            sa_inlet_node.resize(cfg.npoin);

            // SPALART-ALLMARAS ELEMENT FIELDS.
            nu_tilde_e.resize(cfg.nelem);
            nu_t_e.resize(cfg.nelem);
            mu_t_e.resize(cfg.nelem);
            mu_eff_e.resize(cfg.nelem);
            k_eff_e.resize(cfg.nelem);

            // DEFAULT VALUES BEFORE THE INPUT FILES ARE READ.
            fedge.fill(0);
            mat_elem.fill(0);
            node_material_mask.fill(0);
            node_wall_mask.fill(0);
            node_wall_normal_sum.fill(0.0);
            node_pressure_fixed.fill(0);

            node_velocity_bc_type.fill(velocity_bc_free);
            node_velocity_bc_priority.fill(velocity_priority_free);
            node_velocity_bc_value.fill(0.0);

            node_inlet_normal_sum.fill(0.0);
            node_inlet_normal.fill(0.0);

            node_massflow_inlet.fill(0);
            node_massflow_profile_active.fill(0);
            node_pressure_outlet.fill(0);
            node_symmetry.fill(0);
            node_outlet_normal.fill(0.0);

            rho_e.fill(1.0);
            cp_e.fill(1.0);
            k_e.fill(1.0);
            mu_e.fill(0.0);
            rho_cp_e.fill(1.0);
            alpha_e.fill(1.0);
            Qvol_e.fill(0.0);


            nu_tilde.fill(0.0);
            nu_tilde1.fill(0.0);
            nu_t.fill(0.0);
            mu_t.fill(0.0);
            wall_distance.fill(1.0e300);

            sa_rhs.fill(0.0);
            sa_source.fill(0.0);
            sa_production.fill(0.0);
            sa_destruction.fill(0.0);
            sa_diffusion.fill(0.0);
            sa_residual.fill(0.0);
            sa_destruction_lhs.fill(0.0);
            sa_nodal_weight.fill(0.0);
            lts_delte_frozen.fill(0.0);
            lts_deltp_frozen.fill(0.0);
            lts_deltp2_frozen.fill(0.0);

            sa_active_node.fill(0);
            sa_wall_node.fill(0);
            sa_inlet_node.fill(0);

            nu_tilde_e.fill(0.0);
            nu_t_e.fill(0.0);
            mu_t_e.fill(0.0);
            mu_eff_e.fill(0.0);
            k_eff_e.fill(1.0);

            deltp.fill(0.0);
            deltp1.fill(0.0);
            deltp2.fill(0.0);
            beta1.fill(0.0);
            alen.fill(0.0);
            vvis.fill(0.0);
            velcp.fill(0.0);
            icflag.fill(0);
            unkno_unit_vec.fill(0.0);

            // RESET ONLY MESH-DEPENDENT PARTITION DATA. THE MPI COMMUNICATOR
            // CONTEXT ITSELF MUST SURVIVE MESH ALLOCATION BECAUSE
            // Solver::setMpiContext() MAY BE CALLED BEFORE MeshIO::readAll().
            owned_elements.clear();
            ghost_elements.clear();
            owned_nodes.clear();
            ghost_nodes.clear();
            local_to_global_node.clear();
            local_to_global_element.clear();
            owned_pressure_nodes.clear();
            ghost_pressure_nodes.clear();

            element_owner_rank.assign(
                static_cast<Size>(cfg.nelem) + 1U,
                0);

            node_owner_rank.assign(
                static_cast<Size>(cfg.npoin) + 1U,
                0);

            global_to_local_node.assign(
                static_cast<Size>(cfg.npoin) + 1U,
                -1);

            pressure_global_to_local.assign(
                static_cast<Size>(cfg.npoin) + 1U,
                -1);
        }
    };

    // ================================
    // MATERIAL OF ELEMENT ie: 0 = FLUID, ANY OTHER VALUE = SOLID
    // ================================
    inline bool is_fluid_element(const CBSStateSI& s, const Int ie)
    {
        return s.mat_elem(ie) == 0;
    }
}
