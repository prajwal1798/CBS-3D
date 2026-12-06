// ================================
// CBS3D
//
// BOUNDARY-CONDITION APPLICATION FOR THE THREE-DIMENSIONAL SEMI-IMPLICIT
// CHARACTERISTIC-BASED SPLIT FINITE-ELEMENT SOLVER.
//
// STRONG DIRICHLET CONDITIONS ARE APPLIED DIRECTLY TO NODAL VELOCITY,
// PRESSURE AND TEMPERATURE VALUES. SYMMETRY AND OUTLET CONDITIONS ARE APPLIED
// BY PROJECTING THE VELOCITY ONTO OR AWAY FROM THE BOUNDARY NORMAL.
//
// THE MODULE ALSO ENFORCES ZERO VELOCITY AT SOLID AND CONFORMAL FLUID-SOLID
// INTERFACE NODES IN CONJUGATE HEAT-TRANSFER CALCULATIONS.
// ================================

#include "cbs/boundary/Boundary.hpp"
#include "cbs/boundary/BfsInletProfile.hpp"

#include <cmath>
#include <stdexcept>
#include <string>
#include <vector>

namespace cbs
{
    namespace
    {
        //-------------------------------------------------------------------------
        // RETURNS TRUE WHEN THE BOUNDARY IDENTIFIER IS IMPLEMENTED BY THIS
        // MODULE. THE ACTUAL NUMERICAL ACTION ASSOCIATED WITH EACH IDENTIFIER
        // IS APPLIED IN THE PUBLIC BOUNDARY ROUTINES BELOW.
        //-------------------------------------------------------------------------
        bool supported_bc(const CBSStateSI& s, Int bc)
        {
            return
                bc == s.cfg.bc_adiabatic_prescribed_velocity ||
                bc == s.cfg.bc_temperature_one_noslip ||
                bc == s.cfg.bc_temperature_zero_noslip ||
                bc == s.cfg.bc_temperature_zero_prescribed_velocity ||
                bc == s.cfg.bc_pressure ||
                bc == s.cfg.bc_symmetry_no_flux ||
                bc == s.cfg.bc_bfs_parabolic_inlet ||
                bc == s.cfg.bc_parabolic_inlet ||
                bc == s.cfg.bc_velocity_temperature_inlet ||
                bc == s.cfg.bc_massflow_temperature_inlet ||
                bc == s.cfg.bc_pressure_outlet ||
                bc == s.cfg.bc_noslip_adiabatic_wall ||
                bc == s.cfg.bc_noslip_heatflux_wall ||
                bc == s.cfg.bc_cht_interface ||
                bc == s.cfg.bc_heatflux_marker;
        }

        //-------------------------------------------------------------------------
        // CHECKS EVERY MAPPED BOUNDARY FACE BEFORE APPLYING ANY CONDITION.
        // THIS PREVENTS AN UNKNOWN BOUNDARY IDENTIFIER FROM BEING SILENTLY
        // IGNORED DURING THE NUMERICAL CALCULATION.
        //-------------------------------------------------------------------------
        void validate_boundary_flags(const CBSStateSI& s)
        {
            for (Int ib = 1; ib <= s.cfg.nboun; ++ib)
            {
                const Int bc = s.iside(s.cfg.bsid, ib);

                if (!supported_bc(s, bc))
                {
                    throw std::runtime_error(
                        "Boundary - unsupported BC_ID "
                        + std::to_string(bc)
                        + " at boundary face "
                        + std::to_string(ib)
                        + ". This CBS3D boundary module supports the CBS2D++_SI BC family adapted to 3D.");
                }
            }
        }

        //-------------------------------------------------------------------------
        // VERIFIES THE ONE-BASED GLOBAL NODE INDEX USED BY THE SOLVER ARRAYS.
        //-------------------------------------------------------------------------
        void check_node_range(const CBSStateSI& s, Int ip, const char* context)
        {
            if (ip < 1 || ip > s.cfg.npoin)
            {
                throw std::runtime_error(
                    std::string(context) + " - node index out of range");
            }
        }

        //-------------------------------------------------------------------------
        // RECOVERS THE OUTWARD UNIT NORMAL FROM THE AREA-WEIGHTED FACE NORMAL:
        //
        //     n = (A_f n) / A_f
        //
        // WHERE face_norm(1:3,ib) STORES A_f n AND face_norm(4,ib)
        // STORES THE TRIANGULAR FACE AREA A_f.
        //-------------------------------------------------------------------------
        void unit_outward_normal(
            const CBSStateSI& s,
            Int ib,
            Real& nx,
            Real& ny,
            Real& nz)
        {
            const Real area = s.face_norm(4, ib);

            if (area <= 0.0 || !std::isfinite(area))
            {
                throw std::runtime_error(
                    "Boundary - invalid boundary-face area in face_norm(4,ib). "
                    "Preprocess::getNormals must be called before boundary application.");
            }

            nx = s.face_norm(1, ib) / area;
            ny = s.face_norm(2, ib) / area;
            nz = s.face_norm(3, ib) / area;
        }

        //-------------------------------------------------------------------------
        // ASSIGNS THE THREE CARTESIAN VELOCITY COMPONENTS AT ONE MESH NODE.
        //-------------------------------------------------------------------------
        void set_velocity(
            CBSStateSI& s,
            Int ip,
            Real u,
            Real v,
            Real w)
        {
            check_node_range(s, ip, "Boundary::set_velocity");

            s.unkno(1, ip) = u;
            s.unkno(2, ip) = v;
            s.unkno(3, ip) = w;
        }

        //-------------------------------------------------------------------------
        // APPLIES THE NO-SLIP CONDITION:
        //
        //     u = v = w = 0
        //-------------------------------------------------------------------------
        void set_zero_velocity(CBSStateSI& s, Int ip)
        {
            set_velocity(s, ip, 0.0, 0.0, 0.0);
        }


        //-------------------------------------------------------------------------
        // IDENTIFIES PRESSURE BOUNDARIES ON WHICH NO STRONG VELOCITY VALUE IS
        // IMPOSED BY applyVelocity().
        //-------------------------------------------------------------------------
        bool is_pressure_only_bc(const CBSStateSI& s, Int bc)
        {
            return
                bc == s.cfg.bc_pressure ||
                bc == s.cfg.bc_pressure_outlet;
        }

        //-------------------------------------------------------------------------
        // BACKWARD-FACING-STEP INLET PROFILE (BC 507): THE LEGACY CBS2D++_SI
        // POLYNOMIAL, OR THE TABLE OF CBS3D_INLET_PROFILE
        // (BfsInletProfile.hpp).
        //-------------------------------------------------------------------------
        Real bfs_profile_u(Real y)
        {
            return BfsInletProfile::u(y);
        }

        //-------------------------------------------------------------------------
        // PARABOLIC INLET PROFILE FOR THE RECTANGULAR BENCHMARK:
        //
        //     u(y) = 6 y (1 - y)
        //
        // THE PROFILE IS ZERO AT y = 0 AND y = 1 AND HAS UNIT MEAN VALUE OVER
        // THE INTERVAL 0 <= y <= 1.
        //-------------------------------------------------------------------------
        Real rectangular_profile_u(Real y)
        {
            return 6.0 * y * (1.0 - y);
        }

        //-------------------------------------------------------------------------
        // REMOVES EVERY NODE TOUCHED BY A SOLID ELEMENT FROM THE FREE VELOCITY
        // SPACE:
        //
        //     u(ip) = 0
        //
        // node_material_mask IS THE PERSISTENT MATERIAL CLASSIFICATION BUILT IN
        // PREPROCESSING. IN MPI MODE ITS OWNER AND GHOST COPIES HAVE ALREADY
        // BEEN RECONCILED.
        //-------------------------------------------------------------------------
        void enforce_zero_velocity_on_material_solid_touch_nodes(CBSStateSI& s)
        {
            for (Int ip = 1; ip <= s.cfg.npoin; ++ip)
            {
                const Int mask = s.node_material_mask(ip);
                const Int valid_mask =
                    CBSStateSI::node_touches_fluid |
                    CBSStateSI::node_touches_solid;

                if (mask < CBSStateSI::node_touches_fluid ||
                    mask > valid_mask)
                {
                    throw std::runtime_error(
                        "Boundary::applyVelocity - material node mask "
                        "has not been built or is invalid");
                }

                const bool touches_solid =
                    (mask & CBSStateSI::node_touches_solid) != 0;

                if (touches_solid)
                {
                    // BOTH SOLID-ONLY NODES AND CONFORMAL INTERFACE NODES ARE
                    // OUTSIDE THE FREE VELOCITY SPACE.
                    set_zero_velocity(s, ip);
                }
            }
        }
    }

    // ================================
    // APPLIES THE PERSISTENT STRONG VELOCITY STATE AT MPI-OWNED NODES.
    //
    // STRONG DIRICHLET CONSTRAINTS ARE STORED ONCE DURING PREPROCESSING IN:
    //
    //     node_velocity_bc_type
    //     node_velocity_bc_value
    //
    // ONLY OWNER COPIES ARE MODIFIED. THE SOLVER PERFORMS THE SUBSEQUENT
    // OWNER-TO-GHOST BROADCAST AFTER ALL LOCAL OWNER UPDATES ARE COMPLETE.
    //
    // FREE PRESSURE-OUTLET NODES ALSO RECEIVE THE OUTLET BACKFLOW CONTROL
    // (INWARD NORMAL VELOCITY REMOVED), MATCHING THE SERIAL BOUNDARY PACKAGE.
    // ================================
    void Boundary::applyOwnedVelocityConstraints(CBSStateSI& s)
    {
        if (!s.mpi_enabled)
        {
            throw std::runtime_error(
                "Boundary::applyOwnedVelocityConstraints requires "
                "a distributed MPI calculation");
        }

        for (const Int ip : s.owned_nodes)
        {
            check_node_range(
                s,
                ip,
                "Boundary::applyOwnedVelocityConstraints");

            const Int boundary_type =
                s.node_velocity_bc_type(ip);

            if (boundary_type == CBSStateSI::velocity_bc_free)
            {
                // OUTLET BACKFLOW CONTROL, AS IN THE SERIAL PATH
                // (applyOutletBackflowControl): REMOVE AN INWARD NORMAL
                // COMPONENT AT A FREE PRESSURE-OUTLET NODE. THE NODAL NORMAL
                // IS RECONCILED OVER ALL RANKS, SO THE RESULT DOES NOT DEPEND
                // ON THE PARTITION.
                if (s.node_pressure_outlet(ip) != 0)
                {
                    const Real nx = s.node_outlet_normal(1, ip);
                    const Real ny = s.node_outlet_normal(2, ip);
                    const Real nz = s.node_outlet_normal(3, ip);
                    const Real un =
                        s.unkno(1, ip) * nx +
                        s.unkno(2, ip) * ny +
                        s.unkno(3, ip) * nz;

                    if (un < 0.0)
                    {
                        s.unkno(1, ip) -= un * nx;
                        s.unkno(2, ip) -= un * ny;
                        s.unkno(3, ip) -= un * nz;
                    }
                }
                continue;
            }

            if (boundary_type == CBSStateSI::velocity_bc_noslip)
            {
                set_zero_velocity(s, ip);
                continue;
            }

            if (boundary_type ==
                    CBSStateSI::velocity_bc_prescribed ||
                boundary_type ==
                    CBSStateSI::velocity_bc_moving_wall)
            {
                const Real u =
                    s.node_velocity_bc_value(1, ip);

                const Real v =
                    s.node_velocity_bc_value(2, ip);

                const Real w =
                    s.node_velocity_bc_value(3, ip);

                if (!std::isfinite(u) ||
                    !std::isfinite(v) ||
                    !std::isfinite(w))
                {
                    throw std::runtime_error(
                        "Boundary::applyOwnedVelocityConstraints found "
                        "a non-finite prescribed velocity");
                }

                set_velocity(s, ip, u, v, w);
                continue;
            }

            throw std::runtime_error(
                "Boundary::applyOwnedVelocityConstraints found "
                "an invalid persistent velocity-boundary type");
        }
    }


    // ================================
    // APPLIES THE IMPERMEABILITY CONDITION ON SYMMETRY OR SLIP BOUNDARIES.
    //
    // FOR VELOCITY u AND OUTWARD UNIT NORMAL n, THE NORMAL COMPONENT IS:
    //
    //     u_n = u . n
    //
    // THE CORRECTED VELOCITY IS:
    //
    //     u_new = u - u_n n
    //
    // HENCE:
    //
    //     u_new . n = 0
    //
    // WHILE BOTH TANGENTIAL VELOCITY COMPONENTS REMAIN UNCHANGED.
    //
    // MODIFIED ARRAY:
    //     s.unkno(1:3,ip)
    // ================================
    void Boundary::applySymmetry(CBSStateSI& s)
    {
        validate_boundary_flags(s);

        for (Int ib = 1; ib <= s.cfg.nboun; ++ib)
        {
            const Int bc = s.iside(s.cfg.bsid, ib);

            if (bc != s.cfg.bc_symmetry_no_flux)
            {
                continue;
            }

            Real nx = 0.0;
            Real ny = 0.0;
            Real nz = 0.0;
            unit_outward_normal(s, ib, nx, ny, nz);

            for (Int in = 1; in <= s.cfg.nsidp; ++in)
            {
                const Int ip = s.iside(in, ib);
                check_node_range(s, ip, "Boundary::applySymmetry");

                const Real un =
                    s.unkno(1, ip) * nx +
                    s.unkno(2, ip) * ny +
                    s.unkno(3, ip) * nz;

                // Symmetry/slip BOUNDARY: REMOVE ONLY THE NORMAL VELOCITY
                // COMPONENT. TANGENTIAL COMPONENTS REMAIN UNTOUCHED.
                s.unkno(1, ip) -= un * nx;
                s.unkno(2, ip) -= un * ny;
                s.unkno(3, ip) -= un * nz;
            }
        }
    }

    // ================================
    // APPLIES ALL STRONG NODAL VELOCITY BOUNDARY CONDITIONS.
    //
    // PRESCRIBED VELOCITY:
    //
    //     u = u_bc
    //
    // NO-SLIP WALL, SOLID AND CONFORMAL CHT INTERFACE:
    //
    //     u = 0
    //
    // FOR A MASS-FLOW INLET, THE SCALAR INLET SPEED IS CALCULATED DURING
    // PREPROCESSING AND DIRECTED INTO THE DOMAIN:
    //
    //     u_in = -U_in n
    //
    // WHERE n IS THE OUTWARD UNIT NORMAL. PRESSURE AND SYMMETRY BOUNDARIES DO
    // NOT RECEIVE A STRONG VELOCITY VALUE IN THIS ROUTINE.
    //
    // THE FINAL PRIORITY IS:
    //
    //     ORDINARY FACE CONDITIONS
    //         -> WALL-NODE NO-SLIP
    //         -> MOVING-WALL BC 500
    //         -> MATERIAL-DOMAIN NO-SLIP
    //
    // MODIFIED ARRAY:
    //     s.unkno(1:3,ip)
    // ================================
    void Boundary::applyVelocity(CBSStateSI& s)
    {
        validate_boundary_flags(s);

        for (Int ib = 1; ib <= s.cfg.nboun; ++ib)
        {
            const Int bc = s.iside(s.cfg.bsid, ib);

            for (Int in = 1; in <= s.cfg.nsidp; ++in)
            {
                const Int ip = s.iside(in, ib);
                check_node_range(s, ip, "Boundary::applyVelocity");

                // -------------------------------------------------------------
                // 500 : ADIABATIC WITH PRESCRIBED VELOCITY.
                // -------------------------------------------------------------
                if (bc == s.cfg.bc_adiabatic_prescribed_velocity)
                {
                    set_velocity(s, ip, s.cfg.inlet_u, s.cfg.inlet_v, s.cfg.inlet_w);
                }

                // -------------------------------------------------------------
                // 501 / 502 : CONSTANT-TEMPERATURE NO-SLIP WALLS.
                // -------------------------------------------------------------
                else if (bc == s.cfg.bc_temperature_one_noslip ||
                         bc == s.cfg.bc_temperature_zero_noslip)
                {
                    set_zero_velocity(s, ip);
                }

                // -------------------------------------------------------------
                // 503 : LEGACY PRESCRIBED X-VELOCITY INLET.
                // -------------------------------------------------------------
                else if (bc == s.cfg.bc_temperature_zero_prescribed_velocity)
                {
                    set_velocity(s, ip, 1.0, 0.0, 0.0);
                }

                // -------------------------------------------------------------
                // 504 / 520 : PRESSURE BOUNDARY / PRESSURE OUTLET.
                // NO STRONG VELOCITY IS IMPOSED.
                // -------------------------------------------------------------
                else if (is_pressure_only_bc(s, bc))
                {
                    continue;
                }

                // -------------------------------------------------------------
                // 506 : symmetry/slip. THE VELOCITY PROJECTION IS HANDLED IN
                // applySymmetry().
                // -------------------------------------------------------------
                else if (bc == s.cfg.bc_symmetry_no_flux)
                {
                    continue;
                }

                // -------------------------------------------------------------
                // 507 : LEGACY BACKWARD-FACING-STEP PARABOLIC INLET.
                // THE ORIGINAL PROFILE IS X-DIRECTED AND VARIES WITH y.
                // -------------------------------------------------------------
                else if (bc == s.cfg.bc_bfs_parabolic_inlet)
                {
                    set_velocity(s, ip, bfs_profile_u(s.coord(2, ip)), 0.0, 0.0);
                }

                // -------------------------------------------------------------
                // 508 : RECTANGULAR-CHANNEL PARABOLIC INLET.
                // THE ORIGINAL BENCHMARK PROFILE IS X-DIRECTED AND VARIES WITH y.
                // -------------------------------------------------------------
                else if (bc == s.cfg.bc_parabolic_inlet)
                {
                    set_velocity(s, ip, rectangular_profile_u(s.coord(2, ip)), 0.0, 0.0);
                }

                // -------------------------------------------------------------
                // 510 : PRESCRIBED 3D INLET VELOCITY + PRESCRIBED TEMPERATURE.
                // -------------------------------------------------------------
                else if (bc == s.cfg.bc_velocity_temperature_inlet)
                {
                    set_velocity(s, ip, s.cfg.inlet_u, s.cfg.inlet_v, s.cfg.inlet_w);
                }

                // -------------------------------------------------------------
                // 511 : MASS-FLOW INLET + PRESCRIBED TEMPERATURE.
                //
                // THE PRIORITY-RESOLVED NODAL VELOCITY IS SCALED FROM
                // THE FINAL DISCRETE P1 SUPPORT IN
                // Preprocess::computeMassFlowInletVelocity().
                // -------------------------------------------------------------
                else if (bc == s.cfg.bc_massflow_temperature_inlet)
                {
                    if (s.cfg.mass_flow_inlet_enabled > 0)
                    {
                        set_velocity(
                            s,
                            ip,
                            s.node_velocity_bc_value(1, ip),
                            s.node_velocity_bc_value(2, ip),
                            s.node_velocity_bc_value(3, ip));
                    }
                    else
                    {
                        // FLOW-ONLY BENCHMARKS, SUCH AS THE TURBULENT FLAT PLATE,
                        // OFTEN USE BC 511 AS A UNIFORM VELOCITY INLET WITHOUT A
                        // PRESCRIBED MASS-FLOW RATE.  IN THAT CASE THE VELOCITY
                        // COMPONENTS ARE READ DIRECTLY FROM THE .par FILE.
                        set_velocity(
                            s,
                            ip,
                            s.cfg.inlet_u,
                            s.cfg.inlet_v,
                            s.cfg.inlet_w);
                    }
                }

                // -------------------------------------------------------------
                // 530 / 532 / 901 : NO-SLIP WALL OR CHT INTERFACE.
                // -------------------------------------------------------------
                else if (bc == s.cfg.bc_noslip_adiabatic_wall ||
                         bc == s.cfg.bc_noslip_heatflux_wall ||
                         bc == s.cfg.bc_cht_interface)
                {
                    set_zero_velocity(s, ip);
                }

                // -------------------------------------------------------------
                // 902 : HEAT-FLUX MARKER ONLY.
                // IT IS NOT A VELOCITY BOUNDARY AND NOT A CHT INTERFACE MARKER.
                // -------------------------------------------------------------
                else if (bc == s.cfg.bc_heatflux_marker)
                {
                    continue;
                }
            }
        }

        // WALL-NODE LIST IS APPLIED AFTER ORDINARY BOUNDARY FACES SO STRICT
        // NO-SLIP walls/interfaces REMAIN ENFORCED.  BC 500 IS INTENTIONALLY
        // NOT PART OF wall_node_list.
        for (Int iw = 1; iw <= s.cfg.npoin_wall; ++iw)
        {
            const Int ip = s.wall_node_list(iw);

            if (ip >= 1 && ip <= s.cfg.npoin)
            {
                set_zero_velocity(s, ip);
            }
        }

        // RE-APPLY BC 500 AFTER THE NO-SLIP WALL-NODE PASS.  THIS GIVES THE
        // MOVING LID A CLEAR PRIORITY IN LID-DRIVEN-CAVITY CASES WHERE LID
        // NODES ALSO LIE ON GEOMETRIC WALL EDGES.
        for (Int ib = 1; ib <= s.cfg.nboun; ++ib)
        {
            const Int bc = s.iside(s.cfg.bsid, ib);

            if (bc != s.cfg.bc_adiabatic_prescribed_velocity)
            {
                continue;
            }

            for (Int in = 1; in <= s.cfg.nsidp; ++in)
            {
                const Int ip = s.iside(in, ib);
                set_velocity(s, ip, s.cfg.inlet_u, s.cfg.inlet_v, s.cfg.inlet_w);
            }
        }

        // MATERIAL-DOMAIN ENFORCEMENT IS THE FINAL VELOCITY PRIORITY FOR CHT.
        // THE CONFORMAL FLUID-SOLID INTERFACE IS USUALLY INTERNAL AND THEREFORE
        // ABSENT FROM THE .plt BOUNDARY-FACE BLOCK.  NO-SLIP AT THAT INTERFACE
        // MUST THEREFORE BE ENFORCED FROM MATERIAL ADJACENCY, NOT FROM BC 901.
        enforce_zero_velocity_on_material_solid_touch_nodes(s);
    }

    // ================================
    // APPLIES STRONG DIRICHLET TEMPERATURE BOUNDARY CONDITIONS.
    //
    // A PRESCRIBED TEMPERATURE IS IMPOSED DIRECTLY AS:
    //
    //     T(ip) = T_bc
    //
    // ADIABATIC WALLS, PRESSURE BOUNDARIES, HEAT-FLUX WALLS AND CONFORMAL CHT
    // INTERFACES ARE NOT MODIFIED HERE. THEIR THERMAL BEHAVIOUR IS HANDLED BY
    // THE ENERGY-EQUATION ASSEMBLY:
    //
    //     -k grad(T) . n = q''
    //
    // FOR A CONFORMAL INTERFACE, SHARED MESH NODES PROVIDE TEMPERATURE
    // CONTINUITY WITHOUT IMPOSING A SEPARATE NODAL VALUE.
    //
    // MODIFIED ARRAY:
    //     s.temperature(ip)
    // ================================
    void Boundary::applyTemperature(CBSStateSI& s)
    {
        validate_boundary_flags(s);

        for (Int ib = 1; ib <= s.cfg.nboun; ++ib)
        {
            const Int bc = s.iside(s.cfg.bsid, ib);

            for (Int in = 1; in <= s.cfg.nsidp; ++in)
            {
                const Int ip = s.iside(in, ib);
                check_node_range(s, ip, "Boundary::applyTemperature");

                // -------------------------------------------------------------
                // 501 : CONSTANT NONDIMENSIONAL HOT WALL.
                // -------------------------------------------------------------
                if (bc == s.cfg.bc_temperature_one_noslip)
                {
                    s.temperature(ip) = 1.0;
                }

                // -------------------------------------------------------------
                // 502 : CONSTANT NONDIMENSIONAL COLD WALL.
                // -------------------------------------------------------------
                else if (bc == s.cfg.bc_temperature_zero_noslip)
                {
                    s.temperature(ip) = 0.0;
                }

                // -------------------------------------------------------------
                // 503 : LEGACY PRESCRIBED-VELOCITY INLET WITH T = 0.
                // -------------------------------------------------------------
                else if (bc == s.cfg.bc_temperature_zero_prescribed_velocity)
                {
                    s.temperature(ip) = 0.0;
                }

                // -------------------------------------------------------------
                // 508 : RECTANGULAR PARABOLIC BENCHMARK INLET WITH T = 0.
                // -------------------------------------------------------------
                else if (bc == s.cfg.bc_parabolic_inlet)
                {
                    s.temperature(ip) = 0.0;
                }

                // -------------------------------------------------------------
                // 510 / 511 : PRESCRIBED-TEMPERATURE INLET.
                // -------------------------------------------------------------
                else if (bc == s.cfg.bc_velocity_temperature_inlet ||
                         bc == s.cfg.bc_massflow_temperature_inlet)
                {
                    s.temperature(ip) = s.cfg.inlet_temperature;
                }

                // -------------------------------------------------------------
                // 500, 504, 506, 507, 520, 530:
                // NO STRONG THERMAL VALUE.
                // -------------------------------------------------------------
                else if (bc == s.cfg.bc_adiabatic_prescribed_velocity ||
                         bc == s.cfg.bc_pressure ||
                         bc == s.cfg.bc_symmetry_no_flux ||
                         bc == s.cfg.bc_bfs_parabolic_inlet ||
                         bc == s.cfg.bc_pressure_outlet ||
                         bc == s.cfg.bc_noslip_adiabatic_wall)
                {
                    continue;
                }

                // -------------------------------------------------------------
                // 532 : HEAT-FLUX WALL.
                // NEUMANN HEAT FLUX MUST BE ASSEMBLED IN EnergyAssembly.
                // -------------------------------------------------------------
                else if (bc == s.cfg.bc_noslip_heatflux_wall)
                {
                    continue;
                }

                // -------------------------------------------------------------
                // 901 : CONFORMAL CHT INTERFACE.
                // DO NOT IMPOSE TEMPERATURE STRONGLY; SHARED NODES ENFORCE
                // TEMPERATURE CONTINUITY AND MATERIAL PROPERTIES DEFINE FLUX.
                // -------------------------------------------------------------
                else if (bc == s.cfg.bc_cht_interface)
                {
                    continue;
                }

                // -------------------------------------------------------------
                // 902 : HEAT-FLUX MARKER ONLY.
                // IT MUST NOT BE TREATED AS A CHT INTERFACE OR FIXED TEMPERATURE.
                // -------------------------------------------------------------
                else if (bc == s.cfg.bc_heatflux_marker)
                {
                    continue;
                }
            }
        }
    }

    // ================================
    // APPLIES PRESCRIBED NODAL PRESSURE VALUES.
    //
    // FOR EVERY FIXED-PRESSURE NODE STORED DURING PREPROCESSING:
    //
    //     p(ip) = p_bc
    //
    // INPUTS:
    //     s.bc_list(1:bc_fixed)
    //     s.bc_values(1:bc_fixed)
    //
    // MODIFIED ARRAY:
    //     s.pres(ip)
    // ================================
    void Boundary::applyPressure(CBSStateSI& s)
    {
        for (Int i = 1; i <= s.cfg.bc_fixed; ++i)
        {
            const Int ip = s.bc_list(i);

            check_node_range(s, ip, "Boundary::applyPressure");

            s.pres(ip) = s.bc_values(i);
        }
    }

    // ================================
    // PREVENTS INWARD FLOW THROUGH A PRESSURE-OUTLET BOUNDARY.
    //
    // THE NORMAL VELOCITY IS:
    //
    //     u_n = u . n
    //
    // POSITIVE u_n DENOTES FLOW LEAVING THE DOMAIN. WHEN u_n < 0, THE INWARD
    // NORMAL COMPONENT IS REMOVED:
    //
    //     u_new = u - u_n n
    //
    // TANGENTIAL VELOCITY IS RETAINED. NODES TOUCHED BY SOLID ELEMENTS REMAIN
    // NO-SLIP AND ARE EXCLUDED FROM THE OUTLET CORRECTION.
    //
    // MODIFIED ARRAY:
    //     s.unkno(1:3,ip)
    // ================================
    void Boundary::applyOutletBackflowControl(CBSStateSI& s)
    {
        validate_boundary_flags(s);

        for (Int ib = 1; ib <= s.cfg.nboun; ++ib)
        {
            const Int bc = s.iside(s.cfg.bsid, ib);

            if (bc != s.cfg.bc_pressure_outlet)
            {
                continue;
            }

            Real nx = 0.0;
            Real ny = 0.0;
            Real nz = 0.0;
            unit_outward_normal(s, ib, nx, ny, nz);

            for (Int in = 1; in <= s.cfg.nsidp; ++in)
            {
                const Int ip = s.iside(in, ib);
                check_node_range(s, ip, "Boundary::applyOutletBackflowControl");

                const Int material_mask = s.node_material_mask(ip);
                const Int valid_material_mask =
                    CBSStateSI::node_touches_fluid |
                    CBSStateSI::node_touches_solid;

                if (material_mask < CBSStateSI::node_touches_fluid ||
                    material_mask > valid_material_mask)
                {
                    throw std::runtime_error(
                        "Boundary::applyOutletBackflowControl - material node "
                        "mask has not been built or is invalid");
                }

                if ((material_mask &
                     CBSStateSI::node_touches_solid) != 0)
                {
                    // OUTLET BACKFLOW TREATMENT BELONGS ONLY TO THE FREE-FLUID
                    // VELOCITY SPACE. SOLID-ONLY AND CONFORMAL INTERFACE NODES
                    // REMAIN NO-SLIP.
                    set_zero_velocity(s, ip);
                    continue;
                }

                const Real un =
                    s.unkno(1, ip) * nx +
                    s.unkno(2, ip) * ny +
                    s.unkno(3, ip) * nz;

                // AT A PRESSURE OUTLET, POSITIVE NORMAL VELOCITY LEAVES THE
                // DOMAIN. NEGATIVE NORMAL VELOCITY REPRESENTS BACKFLOW THROUGH
                // THE OUTLET. REMOVE ONLY THAT INWARD NORMAL COMPONENT.
                if (un < 0.0)
                {
                    s.unkno(1, ip) -= un * nx;
                    s.unkno(2, ip) -= un * ny;
                    s.unkno(3, ip) -= un * nz;
                }
            }
        }
    }
}