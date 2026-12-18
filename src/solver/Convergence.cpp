// ================================
// CBS3D
//
// CONVERGENCE MEASURES FOR THE CBS ITERATION LOOP.
//
// FOR A NODAL VARIABLE PHI:
//
//     delta_phi_i = phi_i^(n+1) - phi_i^n
//
// RELATIVE RESIDUAL:
//
//     R_phi =
//         sqrt[ sum_i delta_phi_i^2
//               /
//               (sum_i (phi_i^(n+1))^2 + EPSILON) ]
//
// CURRENT-FIELD L2 NORM:
//
//     ||phi^(n+1)||_2 = sqrt[ sum_i (phi_i^(n+1))^2 ]
//
// VELOCITY AND TEMPERATURE ALSO REPORT A RESIDUAL RECONSTRUCTED ON THE
// ASSEMBLED RHS SCALE:
//
//     r_u,i = delta_u_i / elcoe2(i)
//
//     r_T,i = delta_T_i / elcoe2p(i)
//
// THE CONVERGENCE NORMS ARE EVALUATED ONLY OVER THE PHYSICALLY ACTIVE NODES OF
// EACH FIELD.
// ================================

#include "cbs/solver/Convergence.hpp"
#include "cbs/turbulence/ReynoldsStressModel.hpp"

#ifdef CBS3D_USE_MPI
#include <mpi.h>
#endif

#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <vector>

namespace cbs
{
    namespace
    {
        // SMALL POSITIVE NUMBER USED TO PREVENT DIVISION BY ZERO WHEN THE
        // CURRENT-FIELD L2 NORM IS ZERO.
        constexpr Real eps_norm = 1.0e-30;


        // CHECKS THE DIMENSIONS REQUIRED BY THE THREE-DIMENSIONAL CONVERGENCE
        // CALCULATIONS.
        void validate_convergence_state(const CBSStateSI& s)
        {
            if (s.cfg.ndim != 3)
            {
                throw std::runtime_error(
                    "Convergence - CBS3D convergence requires ndim=3");
            }

            if (s.cfg.npoin < 1)
            {
                throw std::runtime_error(
                    "Convergence - npoin is not initialised");
            }
        }


        // CONVERTS AN INVERSE DIAGONAL BACK TO ITS ORIGINAL DIAGONAL WEIGHT.
        //
        // FOR A NODAL UPDATE:
        //
        //     delta_phi_i = D_i^(-1) r_i
        //
        // THE CORRESPONDING RHS-SCALE RESIDUAL IS:
        //
        //     r_i = delta_phi_i / D_i^(-1)
        //
        // INVALID OR EFFECTIVELY ZERO INVERSE WEIGHTS ARE REPLACED BY ONE TO
        // KEEP THE DIAGNOSTIC CALCULATION FINITE.
        Real safe_inverse_weight(const Real inv_mass)
        {
            if (std::abs(inv_mass) <= 1.0e-300 || !std::isfinite(inv_mass))
            {
                return 1.0;
            }

            return 1.0 / inv_mass;
        }


        // MATERIAL-CONNECTIVITY MASKS USED TO DEFINE THE PHYSICAL DOMAIN OF
        // EACH CONVERGENCE NORM.
        struct MaterialNodeMasks
        {
            std::vector<char> touches_fluid;
            std::vector<char> touches_solid;
            std::vector<char> velocity_active;
            std::vector<char> pressure_active;
            std::vector<char> thermal_active;
        };


        // BUILDS THE MATERIAL-DOMAIN MASKS FROM ELEMENT CONNECTIVITY.
        //
        // A NODE MAY BE:
        //
        //     FLUID-ONLY       TOUCHES FLUID BUT NOT SOLID
        //     SOLID-ONLY       TOUCHES SOLID BUT NOT FLUID
        //     INTERFACE        TOUCHES BOTH FLUID AND SOLID
        //
        // THE ACTIVE CONVERGENCE SPACES ARE:
        //
        //     velocity_active = FLUID AND NOT SOLID
        //
        //     pressure_active = FLUID
        //
        //     thermal_active  = FLUID OR SOLID
        MaterialNodeMasks build_material_node_masks(const CBSStateSI& s)
        {
            MaterialNodeMasks masks;
            masks.touches_fluid.assign(static_cast<std::size_t>(s.cfg.npoin + 1), 0);
            masks.touches_solid.assign(static_cast<std::size_t>(s.cfg.npoin + 1), 0);
            masks.velocity_active.assign(static_cast<std::size_t>(s.cfg.npoin + 1), 0);
            masks.pressure_active.assign(static_cast<std::size_t>(s.cfg.npoin + 1), 0);
            masks.thermal_active.assign(static_cast<std::size_t>(s.cfg.npoin + 1), 0);

            for (Int ie = 1; ie <= s.cfg.nelem; ++ie)
            {
                const bool fluid_element = (s.mat_elem(ie) == 0);

                for (Int in = 1; in <= s.cfg.nep; ++in)
                {
                    const Int ip = s.intma(in, ie);

                    if (ip < 1 || ip > s.cfg.npoin)
                    {
                        throw std::runtime_error(
                            "Convergence - element connectivity node out of range");
                    }

                    if (fluid_element)
                    {
                        masks.touches_fluid[static_cast<std::size_t>(ip)] = 1;
                    }
                    else
                    {
                        masks.touches_solid[static_cast<std::size_t>(ip)] = 1;
                    }
                }
            }

            for (Int ip = 1; ip <= s.cfg.npoin; ++ip)
            {
                const bool fluid =
                    masks.touches_fluid[static_cast<std::size_t>(ip)] != 0;
                const bool solid =
                    masks.touches_solid[static_cast<std::size_t>(ip)] != 0;

                if (!fluid && !solid)
                {
                    throw std::runtime_error(
                        "Convergence - orphan node not touched by any material element");
                }

                // MOMENTUM CONVERGENCE IS MEASURED ONLY WHERE VELOCITY IS A
                // GENUINE FLOW UNKNOWN. SHARED FLUID-SOLID NODES ARE NO-SLIP
                // INTERFACE NODES IN THE CONFORMAL CHT MESH AND MUST NOT DILUTE
                // OR MASK THE VELOCITY RESIDUAL.
                masks.velocity_active[static_cast<std::size_t>(ip)] =
                    static_cast<char>(fluid && !solid);

                // PRESSURE IS A FLUID-DOMAIN FIELD. INTERFACE NODES ARE STILL
                // PRESSURE-ACTIVE BECAUSE THEY BELONG TO FLUID TETRAHEDRA; ONLY
                // SOLID-ONLY NODES ARE EXCLUDED FROM THE PRESSURE NORM.
                masks.pressure_active[static_cast<std::size_t>(ip)] =
                    static_cast<char>(fluid);

                // TEMPERATURE IS SOLVED IN BOTH FLUID AND SOLID. CONFORMAL
                // SHARED NODES NATURALLY CARRY THE CONTINUOUS INTERFACE VALUE.
                masks.thermal_active[static_cast<std::size_t>(ip)] =
                    static_cast<char>(fluid || solid);
            }

            return masks;
        }


        // TESTS WHETHER NODE ip BELONGS TO THE SELECTED ACTIVE FIELD SPACE.
        bool active_at(const std::vector<char>& mask, const Int ip)
        {
            return mask[static_cast<std::size_t>(ip)] != 0;
        }


        // ACCUMULATES ONE CARTESIAN VELOCITY-COMPONENT RESIDUAL.
        //
        // FOR COMPONENT q:
        //
        //     delta_q_i = q_i^(n+1) - q_i^n
        //
        // THE THREE STORED SUMS ARE:
        //
        //     sum_i delta_q_i^2
        //
        //     sum_i (q_i^(n+1))^2
        //
        //     sum_i [delta_q_i / elcoe2(i)]^2
        void accumulate_velocity_component(
            CBSStateSI& s,
            const MaterialNodeMasks& masks,
            const Int ip,
            const Int idim,
            const Int base)
        {
            if (!active_at(masks.velocity_active, ip))
            {
                return;
            }

            const Real old_value = s.unkn1(idim, ip);
            const Real new_value = s.unkno(idim, ip);
            const Real delta = new_value - old_value;

            s.hb[base + 0] += delta * delta;
            s.hb[base + 1] += new_value * new_value;

            // STEP 1/3 VELOCITY UPDATES ARE MULTIPLIED BY elcoe2. DIVIDING BY
            // elcoe2 RECOVERS THE RHS-SCALE ABSOLUTE RESIDUAL FOR ACTIVE FLOW
            // NODES ONLY. SOLID-ONLY AND CONFORMAL INTERFACE NODES ARE SKIPPED.
            const Real rhs_scale = delta * safe_inverse_weight(s.elcoe2(ip));
            s.hb[base + 2] += rhs_scale * rhs_scale;
        }


        // CONVERTS THE THREE ACCUMULATED SUMS FOR ONE FIELD COMPONENT INTO:
        //
        //     RELATIVE RESIDUAL
        //     CURRENT-FIELD L2 NORM
        //     RHS-SCALE RESIDUAL NORM
        void finalise_component(CBSStateSI& s, const Int base)
        {
            s.hb[base + 0] =
                std::sqrt(s.hb[base + 0] / (s.hb[base + 1] + eps_norm));

            s.hb[base + 1] =
                std::sqrt(s.hb[base + 1]);

            s.hb[base + 2] =
                std::sqrt(s.hb[base + 2]);
        }
    }


    // ================================
    // CALCULATES ALL CONVERGENCE MEASURES AFTER ONE COMPLETE CBS ITERATION.
    //
    // VELOCITY:
    //
    //     EVALUATED SEPARATELY FOR u, v AND w ON FLUID-ONLY FLOW NODES
    //
    // PRESSURE:
    //
    //     EVALUATED ON EVERY FLUID-CONNECTED NODE
    //
    // TEMPERATURE:
    //
    //     EVALUATED OVER THE COMPLETE FLUID-SOLID THERMAL DOMAIN
    //
    // INPUTS:
    //     unkn1, pres1, temperature1   PREVIOUS CBS ITERATION
    //     UNKNO, PRES, TEMPERATURE     CURRENT CBS ITERATION
    //     elcoe2                       INVERSE MOMENTUM DIAGONAL
    //     elcoe2p                      INVERSE THERMAL DIAGONAL
    //
    // OUTPUT:
    //     hb[0:14]                     CONVERGENCE MEASURES
    // ================================
    void Convergence::evaluate(CBSStateSI& s)
    {
        validate_convergence_state(s);

        const MaterialNodeMasks masks = build_material_node_masks(s);

        for (Real& value : s.hb)
        {
            value = 0.0;
        }

        for (Int ip = 1; ip <= s.cfg.npoin; ++ip)
        {
            accumulate_velocity_component(s, masks, ip, 1, 0);
            accumulate_velocity_component(s, masks, ip, 2, 3);
            accumulate_velocity_component(s, masks, ip, 3, 6);

            // PRESSURE CONVERGENCE IS MEASURED ONLY ON FLUID-CONNECTED NODES.
            // SOLID-ONLY NODES CARRY NO PRESSURE DEGREE OF FREEDOM AND MUST NOT
            // ENTER EITHER THE PRESSURE UPDATE NORM OR ITS DENOMINATOR.
            if (active_at(masks.pressure_active, ip))
            {
                const Real delta = s.pres(ip) - s.pres1(ip);

                s.hb[9] += delta * delta;
                s.hb[10] += s.pres(ip) * s.pres(ip);
                s.hb[11] += delta * delta;
            }

            // TEMPERATURE CONVERGENCE IS MEASURED OVER THE WHOLE THERMAL DOMAIN:
            // FLUID, SOLID, AND SHARED CONFORMAL INTERFACE NODES.
            if (s.cfg.temp_calc > 0 && active_at(masks.thermal_active, ip))
            {
                const Real delta = s.temperature(ip) - s.temperature1(ip);

                s.hb[12] += delta * delta;
                s.hb[13] += s.temperature(ip) * s.temperature(ip);

                const Real rhs_scale = delta * safe_inverse_weight(s.elcoe2p(ip));
                s.hb[14] += rhs_scale * rhs_scale;
            }
        }

        finalise_component(s, 0);
        finalise_component(s, 3);
        finalise_component(s, 6);

        s.hb[9] =
            std::sqrt(s.hb[9] / (s.hb[10] + eps_norm));

        s.hb[10] =
            std::sqrt(s.hb[10]);

        s.hb[11] =
            std::sqrt(s.hb[11]);

        if (s.cfg.temp_calc > 0)
        {
            s.hb[12] =
                std::sqrt(s.hb[12] / (s.hb[13] + eps_norm));

            s.hb[13] =
                std::sqrt(s.hb[13]);

            s.hb[14] =
                std::sqrt(s.hb[14]);
        }
        else
        {
            s.hb[12] = 0.0;
            s.hb[13] = 0.0;
            s.hb[14] = 0.0;
        }
    }


    // ================================
    // RETURNS THE LARGEST RELATIVE VELOCITY-COMPONENT RESIDUAL:
    //
    //     R_u = max(R_u_x, R_u_y, R_u_z)
    // ================================
    Real Convergence::velocityResidual(const CBSStateSI& s)
    {
        return std::max({ s.hb[0], s.hb[3], s.hb[6] });
    }


    // ================================
    // RETURNS THE RELATIVE PRESSURE RESIDUAL.
    // ================================
    Real Convergence::pressureResidual(const CBSStateSI& s)
    {
        return s.hb[9];
    }


    // ================================
    // RETURNS THE RELATIVE TEMPERATURE RESIDUAL.
    // ================================
    Real Convergence::temperatureResidual(const CBSStateSI& s)
    {
        return s.hb[12];
    }


    // ================================
    // RETURNS THE GLOBAL RELATIVE L2 RESIDUAL OF THE SA WORKING VARIABLE.
    // ================================
    Real Convergence::turbulenceResidual(const CBSStateSI& s)
    {
        if (s.cfg.turbulence_on < 1)
        {
            return 0.0;
        }

        // SSG/LRR-OMEGA: RELATIVE CHANGE OF THE SIX REYNOLDS STRESSES.
        if (s.cfg.turbulence_model == 2)
        {
            return ReynoldsStressModel::residual(s);
        }

        Real delta_sum = 0.0;
        Real value_sum = 0.0;

        // OWNED NODES ONLY.  owned_nodes IS EMPTY IN A SERIAL RUN, IN WHICH CASE
        // EVERY LOCAL NODE IS OWNED BY DEFINITION.
        if (!s.owned_nodes.empty())
        {
            for (Size i = 0; i < s.owned_nodes.size(); ++i)
            {
                const Int ip = s.owned_nodes[i];

                if (s.sa_active_node(ip) == 0)
                {
                    continue;
                }

                const Real delta = s.sa_residual(ip);
                const Real value = s.nu_tilde(ip);

                delta_sum += delta * delta;
                value_sum += value * value;
            }
        }
        else
        {
            for (Int ip = 1; ip <= s.cfg.npoin; ++ip)
            {
                if (s.sa_active_node(ip) == 0)
                {
                    continue;
                }

                const Real delta = s.sa_residual(ip);
                const Real value = s.nu_tilde(ip);

                delta_sum += delta * delta;
                value_sum += value * value;
            }
        }

#ifdef CBS3D_USE_MPI
        if (s.mpi_enabled && s.mpi_size > 1)
        {
            Real local[2] = { delta_sum, value_sum };
            Real global[2] = { 0.0, 0.0 };

            MPI_Allreduce(
                local,
                global,
                2,
                MPI_DOUBLE,
                MPI_SUM,
                MPI_COMM_WORLD);

            delta_sum = global[0];
            value_sum = global[1];
        }
#endif

        const Real denominator = std::sqrt(value_sum);

        if (!(denominator > 1.0e-30) || !std::isfinite(denominator))
        {
            return 0.0;
        }

        return std::sqrt(delta_sum) / denominator;
    }


    // ================================
    // COLLECTS GLOBALLY REDUCED SA EXTREMA FOR THE ITERATION MONITOR.
    // ================================
    Convergence::TurbulenceDiagnostics
    Convergence::turbulenceDiagnostics(const CBSStateSI& s)
    {
        TurbulenceDiagnostics d;

        if (s.cfg.turbulence_on < 1)
        {
            return d;
        }

        Real nu_tilde_min = 1.0e300;
        Real nu_tilde_max = -1.0e300;
        Real nu_t_min = 1.0e300;
        Real nu_t_max = -1.0e300;

        const bool have_owned = !s.owned_nodes.empty();
        const Size node_count = have_owned
            ? s.owned_nodes.size()
            : static_cast<Size>(s.cfg.npoin);

        for (Size i = 0; i < node_count; ++i)
        {
            const Int ip = have_owned
                ? s.owned_nodes[i]
                : static_cast<Int>(i) + 1;

            if (s.sa_active_node(ip) == 0)
            {
                continue;
            }

            nu_tilde_min = std::min(nu_tilde_min, s.nu_tilde(ip));
            nu_tilde_max = std::max(nu_tilde_max, s.nu_tilde(ip));
            nu_t_min = std::min(nu_t_min, s.nu_t(ip));
            nu_t_max = std::max(nu_t_max, s.nu_t(ip));
        }

        // CHI = nu_tilde/nu IS THE QUANTITY THAT ACTUALLY OVERFLOWS WHEN THE SA
        // EQUATION DIVERGES, SO IT IS TRACKED DIRECTLY RATHER THAN INFERRED FROM
        // nu_tilde AND A VISCOSITY QUOTED ELSEWHERE.  IT IS FORMED PER ELEMENT,
        // WHERE THE MOLECULAR VISCOSITY OF THAT ELEMENT IS KNOWN, SO A
        // VARIABLE-PROPERTY CASE REPORTS A MEANINGFUL MAXIMUM.
        Real chi_max = 0.0;

        for (Int ie = 1; ie <= s.cfg.nelem; ++ie)
        {
            Real molecular_nu = 0.0;

            if (s.cfg.dimensional_mode > 0 &&
                s.cfg.material_properties_enabled > 0)
            {
                if (s.rho_e(ie) > 0.0)
                {
                    molecular_nu = s.mu_e(ie) / s.rho_e(ie);
                }
            }
            else
            {
                molecular_nu = s.cfg.ani;
            }

            if (molecular_nu > 0.0)
            {
                chi_max = std::max(chi_max, s.nu_tilde_e(ie) / molecular_nu);
            }
        }

        Real mu_t_max = -1.0e300;
        Real mu_eff_max = -1.0e300;

        for (Int ie = 1; ie <= s.cfg.nelem; ++ie)
        {
            mu_t_max = std::max(mu_t_max, s.mu_t_e(ie));
            mu_eff_max = std::max(mu_eff_max, s.mu_eff_e(ie));
        }

        // ELEMENTS ARE OWNED BY EXACTLY ONE RANK, SO NO OWNERSHIP FILTER IS
        // NEEDED FOR THE ELEMENT EXTREMA.

#ifdef CBS3D_USE_MPI
        if (s.mpi_enabled && s.mpi_size > 1)
        {
            Real local_min[2] = { nu_tilde_min, nu_t_min };
            Real global_min[2] = { 0.0, 0.0 };

            MPI_Allreduce(
                local_min, global_min, 2, MPI_DOUBLE, MPI_MIN, MPI_COMM_WORLD);

            nu_tilde_min = global_min[0];
            nu_t_min = global_min[1];

            Real local_max[5] =
                { nu_tilde_max, nu_t_max, mu_t_max, mu_eff_max, chi_max };
            Real global_max[5] = { 0.0, 0.0, 0.0, 0.0, 0.0 };

            MPI_Allreduce(
                local_max, global_max, 5, MPI_DOUBLE, MPI_MAX, MPI_COMM_WORLD);

            nu_tilde_max = global_max[0];
            nu_t_max = global_max[1];
            mu_t_max = global_max[2];
            mu_eff_max = global_max[3];
            chi_max = global_max[4];
        }
#endif

        d.nu_tilde_min = nu_tilde_min;
        d.nu_tilde_max = nu_tilde_max;
        d.nu_t_min = nu_t_min;
        d.nu_t_max = nu_t_max;
        d.mu_t_max = mu_t_max;
        d.mu_eff_max = mu_eff_max;
        d.chi_max = chi_max;
        d.residual = turbulenceResidual(s);

        if (s.cfg.turbulence_model == 2)
        {
            const ReynoldsStressModel::Diagnostics r =
                ReynoldsStressModel::diagnostics(s);
            d.rsm_k_min = r.k_min;
            d.rsm_k_max = r.k_max;
            d.rsm_omega_min = r.omega_min;
            d.rsm_omega_max = r.omega_max;
            for (Int i = 0; i < 4; ++i)
            {
                d.rsm_clips[i] = s.rsm_clips[i];
            }
        }

        return d;
    }


    // ================================
    // CHECKS THE ENABLED STEADY-STATE STOPPING CRITERIA.
    //
    // VELOCITY CRITERION:
    //
    //     max(R_u, R_v, R_w) < l2norm_vel_tolerance
    //
    // TEMPERATURE CRITERION:
    //
    //     R_T < l2norm_temp_tolerance
    //
    // PRESSURE CRITERION:
    //
    //     R_p < l2norm_pres_tolerance
    //
    // A CRITERION IS IGNORED WHEN ITS CORRESPONDING CHECK IS DISABLED. THE
    // PRESSURE CRITERION IS ALSO IGNORED WHEN ITS TOLERANCE IS NON-POSITIVE.
    // ================================
    bool Convergence::steadyStateReached(const CBSStateSI& s)
    {
        const bool velocity_ok =
            (s.cfg.vel_check < 1) ||
            (velocityResidual(s) < s.cfg.l2norm_vel_tolerance);

        const bool temperature_ok =
            (s.cfg.temp_check < 1) ||
            (s.cfg.temp_calc < 1) ||
            (temperatureResidual(s) < s.cfg.l2norm_temp_tolerance);

        // PRESSURE CONVERGENCE IS REPORTED, BUT THE EXISTING CBS2D++_SI STOP
        // RULE IS velocity/temperature BASED. PRESERVE THAT BEHAVIOUR UNLESS
        // l2norm_pres_tolerance IS EXPLICITLY SET POSITIVE.
        const bool pressure_ok =
            (s.cfg.l2norm_pres_tolerance <= 0.0) ||
            (pressureResidual(s) < s.cfg.l2norm_pres_tolerance);

        // THE TURBULENCE CRITERION IS OPT-IN THROUGH sa_check.  WHEN IT IS
        // ENABLED THE SA RESIDUAL MUST HAVE CONVERGED AS WELL, SO A RANS RUN
        // CANNOT BE DECLARED STEADY ON THE FLOW RESIDUALS ALONE WHILE THE EDDY
        // VISCOSITY IS STILL DEVELOPING.
        const bool turbulence_ok =
            (s.cfg.sa_check < 1) ||
            (s.cfg.turbulence_on < 1) ||
            (turbulenceResidual(s) < s.cfg.l2norm_sa_tolerance);

        return velocity_ok && temperature_ok && pressure_ok && turbulence_ok;
    }
}
