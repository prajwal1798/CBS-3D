#pragma once

// ================================
// CBS3D
//
// FILE      : NativeArchive.hpp
// PURPOSE   : LOSSLESS NATIVE FEM HDF5 ARCHIVE (fields.h5, SCHEMA VERSION 2):
//             THE GLOBAL MESH ONCE AND THE ACTIVE PHYSICAL STATE AT EVERY
//             OUTPUT TIME, IN SOLVER FLOAT64, GLOBAL-ID ORDER.
//
//             MPI GATHERS OWNED NODES AND RANK-LOCAL ELEMENTS TO RANK 0, WHICH
//             WRITES WITH SERIAL HDF5 (SHUFFLE + DEFLATE 1 + FLETCHER32, 65536-ROW
//             CHUNKS; THE FILTERS DO NOT CHANGE DECODED VALUES).
//
//             MODES
//               COUPLED      EVERY ACTIVE TRANSPORTED FIELD IN EVERY STEP
//                            (DistributedPost::writeSolution REPLACES THE VTU
//                            STREAM WHEN CBS3D_H5_OUTPUT=1)
//               FROZEN_FLOW  THE FLOW STATE (VELOCITY, PRESSURE, REYNOLDS
//                            STRESSES, omega, ELEMENT EDDY VISCOSITY) ONCE IN
//                            /frozen; EVERY STEP HOLDS ONLY THE TEMPERATURES
//                            AND THE POWER FACTOR (CBS3D_TRANSIENT_ENERGY)
//
//             FIELD REGISTRY (WRITTEN ONLY WHEN ACTIVE)
//               temperature        [N]    K       temp_calc = 1 (SOLID SURFACE
//                                                 AT SPLIT INTERFACE NODES)
//               fluid_temperature  [M]    K       SPLIT CHT WALL TREATMENT: T_f
//                                                 AT THE M NODES OF
//                                                 /mesh/interface_node (ELSEWHERE
//                                                 THE FLUID TEMPERATURE IS
//                                                 temperature); EXACT, NOT A COPY
//               velocity           [N,3]  m/s
//               pressure           [N]    m2/s2   KINEMATIC p/rho, GAUGE
//               reynolds_stress    [N,6]  m2/s2   turbulence_model 2: SOLVER
//                                                 ORDER R11 R22 R33 R12 R13 R23,
//                                                 R_ij = +<u_i' u_j'>
//               rsm_omega          [N]    1/s     turbulence_model 2
//               nu_tilde           [N]    m2/s    turbulence_model 1 ONLY
//               nu_t_e             [E]    m2/s    /frozen ONLY: ELEMENT EDDY
//                                                 VISCOSITY USED BY THE ENERGY
//                                                 OPERATOR (k_eff = k + rho cp
//                                                 nu_t / Pr_t)
//             NOT STORED: rsm_k (= R_kk/2 EXACTLY), VELOCITY MAGNITUDE, SA
//             FIELDS WHEN SA IS OFF, DIAGNOSTICS, GHOST/PARTITION ARRAYS PER STEP.
//
// USAGE     : CBS3D_H5_OUTPUT=1 (BUILD WITH CBS3D_ENABLE_HDF5=ON);
//             CBS3D_H5_VERIFY=1 READS EVERY DATASET BACK AND COMPARES BYTES.
// ================================

#include "cbs/core/CBSStateSI.hpp"

#include <string>

namespace cbs::native_archive
{
    enum class Mode
    {
        Coupled,
        FrozenFlow
    };

    // CBS3D_H5_OUTPUT=1
    bool enabled();

    // FROZEN_FLOW: MESH, METADATA AND /frozen (ONCE, BEFORE THE FIRST STEP).
    // source_iteration IS THE ITERATION OF THE IMPORTED FLOW FIELD.
    void writeFrozen(const CBSStateSI& s, const std::string& directory, Int source_iteration);

    // ONE SNAPSHOT /steps/<iteration>, WITH time AND power_factor (THE
    // PLASMA-POWER FACTOR f(t), 1 WITHOUT A PULSE).
    void writeStep(const CBSStateSI& s, const std::string& directory, Int iteration,
                   Mode mode, Real power_factor);
}
