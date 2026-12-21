// ================================
// CBS3D
//
// TIME-STEP CALCULATION FOR THE THREE-DIMENSIONAL SEMI-IMPLICIT CBS SOLVER.
//
// THE LOCAL STABILITY TIME STEP IS BASED ON THE ADVECTIVE AND DIFFUSIVE
// RESTRICTIONS:
//
//     dt_adv  = h / |u|
//
//     dt_diff = h^2 / (2 D)
//
//     dt_e = C_safety min(dt_adv, dt_diff)
//
// THE ROUTINE ALSO CONSTRUCTS THE INVERSE MOMENTUM AND THERMAL TIME DIAGONALS
// AND SCALES THE PRESSURE STIFFNESS COEFFICIENTS BY THE LOCAL ELEMENT TIME
// STEP.
// ================================

#include "cbs/timestep/TimeStep.hpp"

#include "cbs/turbulence/SpalartAllmaras.hpp"
#include "cbs/turbulence/RSMHeatFlux.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>

namespace cbs
{
    namespace
    {
        // RETURNS THE COMPACT ONE-DIMENSIONAL STORAGE POSITION OF LOCAL
        // NODE local_node IN TETRAHEDRAL ELEMENT ie.
        Int element_node_index(
            const CBSStateSI& s,
            const Int ie,
            const Int local_node)
        {
            return (ie - 1) * s.cfg.nep + local_node;
        }

        // RETURNS THE COMPACT STORAGE POSITION OF ONE OFF-DIAGONAL
        // PRESSURE COEFFICIENT IN TETRAHEDRAL ELEMENT ie.
        Int pressure_offdiag_index(
            const CBSStateSI& s,
            const Int ie,
            const Int ig)
        {
            return (ie - 1) * s.cfg.gsdim + ig;
        }

        // CALCULATES THE MAGNITUDE OF THE NODAL VELOCITY:
        //
        //     |u_i| = sqrt(u_i^2 + v_i^2 + w_i^2)
        Real node_speed(const CBSStateSI& s, const Int ip)
        {
            return std::sqrt(
                s.unkno(1, ip) * s.unkno(1, ip) +
                s.unkno(2, ip) * s.unkno(2, ip) +
                s.unkno(3, ip) * s.unkno(3, ip));
        }

        // RETURNS THE MAXIMUM NODAL VELOCITY MAGNITUDE IN ONE ELEMENT:
        //
        //     U_e = max_a |u_a|
        Real element_max_speed(const CBSStateSI& s, const Int ie)
        {
            Real vmax = 0.0;

            for (Int in = 1; in <= s.cfg.nep; ++in)
            {
                const Int ip = s.intma(in, ie);
                vmax = std::max(vmax, node_speed(s, ip));
            }

            return vmax;
        }

        // CALCULATES THE MAGNITUDE OF THE ELEMENT-AVERAGE VELOCITY:
        //
        //     u_bar_e = (1 / n_e) sum_a u_a
        //
        //     U_e = |u_bar_e|
        Real element_centroid_speed(const CBSStateSI& s, const Int ie)
        {
            Real u = 0.0;
            Real v = 0.0;
            Real w = 0.0;

            for (Int in = 1; in <= s.cfg.nep; ++in)
            {
                const Int ip = s.intma(in, ie);
                u += s.unkno(1, ip);
                v += s.unkno(2, ip);
                w += s.unkno(3, ip);
            }

            u /= static_cast<Real>(s.cfg.nep);
            v /= static_cast<Real>(s.cfg.nep);
            w /= static_cast<Real>(s.cfg.nep);

            return std::sqrt(u * u + v * v + w * w);
        }

        // PREVENTS DIVISION BY ZERO IN THE ADVECTIVE STABILITY LIMIT.
        Real safe_speed(const Real value)
        {
            return std::max(value, 1.0e-14);
        }

        // RETURNS THE STANDARD GEOMETRIC ELEMENT LENGTH CALCULATED
        // DURING MESH PREPROCESSING.
        Real standard_element_length(const CBSStateSI& s, const Int ie)
        {
            const Real h = s.alen_e(ie);

            if (h <= 0.0 || !std::isfinite(h))
            {
                throw std::runtime_error(
                    "TimeStep - invalid alen_e at element "
                    + std::to_string(ie)
                    + ". Run Preprocess::elementSize before timestep computation.");
            }

            return h;
        }

        // CALCULATES THE ARITHMETIC MEAN OF THE CHARACTERISTIC LENGTHS
        // STORED AT THE FOUR NODES OF ONE TETRAHEDRON:
        //
        //     h_bar_e = (1 / 4) sum_a h_a
        Real nodal_length_average(const CBSStateSI& s, const Int ie)
        {
            Real h = 0.0;

            for (Int in = 1; in <= s.cfg.nep; ++in)
            {
                const Int ip = s.intma(in, ie);

                if (s.alen(ip) <= 0.0 || !std::isfinite(s.alen(ip)))
                {
                    return standard_element_length(s, ie);
                }

                h += s.alen(ip);
            }

            return h / static_cast<Real>(s.cfg.nep);
        }

        // SELECTS THE CHARACTERISTIC ELEMENT LENGTH ACCORDING TO HTYPE.
        //
        //     HTYPE = 1 : STANDARD GEOMETRIC LENGTH
        //     HTYPE = 2 : MINIMUM OF THE GEOMETRIC AND MEAN NODAL LENGTHS
        //     HTYPE = 3 : STANDARD LENGTH WITH CENTROIDAL VELOCITY
        Real timestep_length(const CBSStateSI& s, const Int ie)
        {
            if (s.cfg.htype == 1)
            {
                return standard_element_length(s, ie);
            }

            if (s.cfg.htype == 2)
            {
                // LEGACY htype=2: SUPG BY CHECKING EACH NODE OF THE ELEMENT.
                // A FULL DIRECTIONAL SUPG LENGTH NEEDS THE VELOCITY-DIRECTION
                // PROJECTION FROM findh_calc.  UNTIL THAT FULL KERNEL IS PORTED,
                // USE THE NODAL CHARACTERISTIC LENGTH IF AVAILABLE; OTHERWISE
                // FALL BACK TO THE CONSERVATIVE ELEMENT HEIGHT.
                return std::min(standard_element_length(s, ie), nodal_length_average(s, ie));
            }

            if (s.cfg.htype == 3)
            {
                // LEGACY htype=3: SUPG USING centroidal/element-average VELOCITY.
                // THE GEOMETRIC h IS RETAINED HERE; THE SPEED IS TAKEN FROM THE
                // CENTROIDAL AVERAGE IN timestep_speed().
                return standard_element_length(s, ie);
            }

            throw std::runtime_error(
                "TimeStep - htype must be 1, 2, or 3");
        }

        // SELECTS THE CHARACTERISTIC VELOCITY USED IN dt_adv = h / U.
        Real timestep_speed(const CBSStateSI& s, const Int ie)
        {
            if (s.cfg.htype == 3)
            {
                return element_centroid_speed(s, ie);
            }

            return element_max_speed(s, ie);
        }

        // SELECTS THE DIFFUSIVITY CONTROLLING THE ELEMENT STABILITY LIMIT.
        //
        // IN NON-DIMENSIONAL MODE:
        //
        //     D_e = ANI
        //
        // IN DIMENSIONAL CHT MODE:
        //
        //     D_e = alpha_e                         SOLID
        //
        //     D_e = max(alpha_e, nu_e)             FLUID
        //
        // WHERE:
        //
        //     alpha_e = k_e / (rho_e cp_e)
        //     nu_e    = mu_e / rho_e
        Real element_diffusivity_for_timestep(
            const CBSStateSI& s,
            const Int ie)
        {
            Real diff = s.cfg.ani;

            if (s.cfg.dimensional_mode > 0 && s.cfg.material_properties_enabled > 0)
            {
                if (s.alpha_e(ie) <= 0.0 || !std::isfinite(s.alpha_e(ie)))
                {
                    throw std::runtime_error(
                        "TimeStep - invalid thermal diffusivity alpha_e at element "
                        + std::to_string(ie));
                }

                diff = s.alpha_e(ie);

                if (s.mat_elem(ie) == 0)
                {
                    if (s.rho_e(ie) <= 0.0 || s.mu_e(ie) < 0.0)
                    {
                        throw std::runtime_error(
                            "TimeStep - invalid fluid rho/mu at element "
                            + std::to_string(ie));
                    }

                    Real nu = s.mu_e(ie) / s.rho_e(ie);

                    if (s.cfg.turbulence_on > 0)
                    {
                        if (s.mu_eff_e(ie) < 0.0 || !std::isfinite(s.mu_eff_e(ie)))
                        {
                            throw std::runtime_error(
                                "TimeStep - invalid effective viscosity at element "
                                + std::to_string(ie));
                        }

                        nu = s.mu_eff_e(ie) / s.rho_e(ie);

                        if (s.cfg.temp_calc > 0 &&
                            s.cfg.turbulent_thermal_diffusivity_on > 0)
                        {
                            if (s.k_eff_e(ie) <= 0.0 || !std::isfinite(s.k_eff_e(ie)))
                            {
                                throw std::runtime_error(
                                    "TimeStep - invalid effective thermal conductivity at element "
                                    + std::to_string(ie));
                            }

                            const Real k_bound = s.cfg.rsm_heat_flux_model == 1
                                ? turbulence::conductivityBound(turbulence::thermalConductivity(s, ie))
                                : s.k_eff_e(ie);
                            const Real alpha_eff = k_bound / s.rho_cp_e(ie);
                            diff = std::max(diff, alpha_eff);
                        }
                    }

                    // THERMAL DIFFUSION CONSTRAINS THE PSEUDO-TIME ONLY
                    // WHEN THE ENERGY EQUATION IS ACTUALLY BEING ADVANCED.
                    // FOR AN ISOTHERMAL FLUID CALCULATION, THE ACTIVE
                    // RESTRICTIONS ARE MOMENTUM AND, WHEN ENABLED, SA.
                    if (s.cfg.temp_calc > 0)
                    {
                        diff = std::max(diff, nu);
                    }
                    else
                    {
                        diff = nu;
                    }

                    // SPALART-ALLMARAS DIFFUSION LIMIT.
                    //
                    // THE SA TRANSPORT EQUATION IS ADVANCED EXPLICITLY AND ITS
                    // DIFFUSION COEFFICIENT IS
                    //
                    //     D_SA = (nu + nu_tilde) / SIGMA
                    //
                    // WHICH IS NOT nu_eff.  SINCE nu_t = nu_tilde * fv1 WITH
                    // fv1 <= 1, THE TRANSPORTED VARIABLE EXCEEDS THE EDDY
                    // VISCOSITY IT PRODUCES, AND SIGMA = 2/3 DIVIDES RATHER THAN
                    // MULTIPLIES, SO D_SA CAN EXCEED nu_eff BY A FACTOR OF ORDER
                    // 1/sigma EVEN WHERE THE MODEL IS BEHAVING.  SIZING THE
                    // TIMESTEP ON nu_eff ALONE THEREFORE LEAVES THE SA EQUATION
                    // UNPROTECTED, WHICH MATTERS BECAUSE SA HAS ALREADY BEEN
                    // OBSERVED TO DESTABILISE ON THIS SOLVER WHILE THE MOMENTUM
                    // FIELD STILL LOOKED HEALTHY.
                    if (s.cfg.turbulence_on > 0)
                    {
                        const turbulence::SpalartAllmarasConstants sa_constants;

                        const Real nu_tilde_e = s.nu_tilde_e(ie);

                        if (!std::isfinite(nu_tilde_e))
                        {
                            throw std::runtime_error(
                                "TimeStep - non-finite nu_tilde_e at element "
                                + std::to_string(ie));
                        }

                        const Real molecular_nu = s.mu_e(ie) / s.rho_e(ie);
                        Real sa_transport_viscosity = nu_tilde_e;

                        if (s.cfg.turbulence_model == 1 && nu_tilde_e < 0.0)
                        {
                            const Real chi_value = turbulence::chi(
                                nu_tilde_e,
                                molecular_nu);
                            const Real fn_value = turbulence::negativeBranchFn(
                                chi_value,
                                sa_constants);
                            sa_transport_viscosity = nu_tilde_e * fn_value;
                        }
                        else if (nu_tilde_e < 0.0)
                        {
                            throw std::runtime_error(
                                "TimeStep - negative nu_tilde_e in non-SA-neg model at element "
                                + std::to_string(ie));
                        }

                        const Real sa_diffusivity =
                            (molecular_nu + sa_transport_viscosity) /
                            sa_constants.sigma;

                        if (!(sa_diffusivity > 0.0) ||
                            !std::isfinite(sa_diffusivity))
                        {
                            throw std::runtime_error(
                                "TimeStep - invalid SA transport diffusivity at element "
                                + std::to_string(ie));
                        }

                        diff = std::max(diff, sa_diffusivity);
                    }

                    // SSG/LRR-OMEGA TRANSPORT DIFFUSIVITY.  THE SEVEN STRESS
                    // AND omega EQUATIONS ARE EXPLICIT; THEIR LARGEST
                    // DIFFUSIVITY (BOUNDED BY THE TRACE OF R FOR THE
                    // GENERALISED FORM) MUST ENTER THE SAME DIFFUSIVE LIMIT.
                    if (s.cfg.turbulence_on > 0 && s.cfg.turbulence_model == 2)
                    {
                        const Real rsm_diffusivity = s.rsm_diffusivity_e(ie);

                        if (!(rsm_diffusivity > 0.0) || !std::isfinite(rsm_diffusivity))
                        {
                            throw std::runtime_error(
                                "TimeStep - invalid Reynolds-stress transport diffusivity at element "
                                + std::to_string(ie));
                        }

                        diff = std::max(diff, rsm_diffusivity);
                    }
                }
            }

            if (diff <= 0.0 || !std::isfinite(diff))
            {
                throw std::runtime_error(
                    "TimeStep - invalid timestep diffusivity at element "
                    + std::to_string(ie));
            }

            return diff;
        }


        // CALCULATES THE LOCAL ELEMENT STABILITY TIME STEP:
        //
        //     dt_adv  = h / |u|                    FLUID ELEMENTS
        //
        //     dt_diff = h^2 / (2 D_e)
        //
        //     dt_e = csafm min(dt_adv, dt_diff)
        //
        // SOLID ELEMENTS HAVE NO ADVECTIVE RESTRICTION. WHEN ILOTS = 2, THE
        // RESULT IS ADDITIONALLY LIMITED BY DELTR.
        Real local_stability_dt(
            const CBSStateSI& s,
            const Int ie,
            const Real h,
            const Real speed)
        {
            const Real diffusivity = element_diffusivity_for_timestep(s, ie);

            const Real advective_dt =
                (s.mat_elem(ie) == 0)
                ? h / safe_speed(speed)
                : std::numeric_limits<Real>::max();

            const Real diffusive_dt = h * h * (0.5 / diffusivity);

            Real dt = s.cfg.csafm * std::min(advective_dt, diffusive_dt);

            if (s.cfg.ilots == 2)
            {
                // LEGACY ilots==2 KEEPS THE LOCAL TIMESTEP STRUCTURE BUT CAPS IT
                // BY THE real-time/diffusion CONTROL DELTR WHEN PROVIDED.
                if (s.cfg.deltr > 0.0 && std::isfinite(s.cfg.deltr))
                {
                    dt = std::min(dt, s.cfg.deltr);
                }
            }

            if (dt <= 0.0 || !std::isfinite(dt))
            {
                throw std::runtime_error(
                    "TimeStep - invalid local stability timestep at element "
                    + std::to_string(ie));
            }

            return dt;
        }

        // CALCULATES THE CHARACTERISTIC LENGTH AT EVERY NODE FROM THE
        // MINIMUM ALTITUDE OF THE CONNECTED TETRAHEDRA.
        //
        // FOR A TETRAHEDRON:
        //
        //     V_e = A_i h_i / 3
        //
        // THEREFORE THE ALTITUDE OPPOSITE LOCAL NODE I IS:
        //
        //     h_i = 3 V_e / A_i
        //
        // SINCE det(J_e) = 6 V_e, THE IMPLEMENTED THREE-DIMENSIONAL FORM IS:
        //
        //     h_i = 0.5 det(J_e) / A_i
        //
        // THE NODAL LENGTH IS THE MINIMUM ALTITUDE AMONG ALL ELEMENTS SHARING
        // THAT NODE.
        void compute_nodal_lengths_from_elements(CBSStateSI& s)
        {
            // USE THE MINIMUM TETRAHEDRAL ALTITUDE CONNECTED TO EACH NODE.
            // IN THREE DIMENSIONS:
            //
            //     h_i = 3 V_e / A_i = 0.5 det(J_e) / A_i
            const Real lfact = (s.cfg.ndim == 2) ? 1.0 : 0.5;
            const Real big = std::numeric_limits<Real>::max();

            s.alen.fill(big);

            for (Int ie = 1; ie <= s.cfg.nelem; ++ie)
            {
                if (s.detJ(ie) <= 0.0 || !std::isfinite(s.detJ(ie)))
                {
                    throw std::runtime_error(
                        "TimeStep - invalid detJ in nodal length; run Preprocess first");
                }

                const Real volum = lfact * s.detJ(ie);

                for (Int in = 1; in <= s.cfg.nep; ++in)
                {
                    const Int ip = s.intma(in, ie);
                    const Real face_area = s.annxf(s.cfg.ndim1, in, ie);

                    if (face_area <= 0.0 || !std::isfinite(face_area))
                    {
                        throw std::runtime_error(
                            "TimeStep - invalid face area in nodal length; run Preprocess::getNormals first");
                    }

                    const Real hite = volum / face_area;
                    s.alen(ip) = std::min(s.alen(ip), hite);
                }
            }
        }

        // STORES THE NODAL VELOCITY MAGNITUDE AND UNIT DIRECTION:
        //
        //     velcp_i = |u_i|
        //
        //     e_u,i = u_i / |u_i|
        //
        // THE UNIT VECTOR IS SET TO ZERO AT STATIONARY NODES.
        void compute_velocity_helpers(CBSStateSI& s)
        {
            for (Int ip = 1; ip <= s.cfg.npoin; ++ip)
            {
                const Real speed = node_speed(s, ip);
                s.velcp(ip) = speed;

                if (speed > 1.0e-14)
                {
                    s.unkno_unit_vec(1, ip) = s.unkno(1, ip) / speed;
                    s.unkno_unit_vec(2, ip) = s.unkno(2, ip) / speed;
                    s.unkno_unit_vec(3, ip) = s.unkno(3, ip) / speed;
                }
                else
                {
                    s.unkno_unit_vec(1, ip) = 0.0;
                    s.unkno_unit_vec(2, ip) = 0.0;
                    s.unkno_unit_vec(3, ip) = 0.0;
                }
            }
        }

        // IDENTIFIES WHETHER EACH NODE IS CONNECTED TO AT LEAST ONE FLUID
        // ELEMENT and/or AT LEAST ONE SOLID ELEMENT.
        //
        // INTERFACE NODES THEREFORE HAVE BOTH FLAGS EQUAL TO ONE.
        void build_node_material_touch_flags(
            const CBSStateSI& s,
            std::vector<char>& touches_fluid,
            std::vector<char>& touches_solid)
        {
            touches_fluid.assign(static_cast<std::size_t>(s.cfg.npoin + 1), 0);
            touches_solid.assign(static_cast<std::size_t>(s.cfg.npoin + 1), 0);

            for (Int ie = 1; ie <= s.cfg.nelem; ++ie)
            {
                const bool fluid_element = (s.mat_elem(ie) == 0);

                for (Int in = 1; in <= s.cfg.nep; ++in)
                {
                    const Int ip = s.intma(in, ie);

                    if (fluid_element)
                    {
                        touches_fluid[static_cast<std::size_t>(ip)] = 1;
                    }
                    else
                    {
                        touches_solid[static_cast<std::size_t>(ip)] = 1;
                    }
                }
            }
        }

        // CHECKS THE PROBLEM SIZES AND TIME-STEP CONTROLS REQUIRED BY ALL
        // PUBLIC ROUTINES IN THIS MODULE.
        void validate_common_inputs(const CBSStateSI& s)
        {
            if (s.cfg.nelem < 1 || s.cfg.npoin < 1)
            {
                throw std::runtime_error(
                    "TimeStep - problem sizes are not initialised");
            }

            if (s.cfg.csafm <= 0.0 || !std::isfinite(s.cfg.csafm))
            {
                throw std::runtime_error(
                    "TimeStep - csafm must be positive");
            }

            if (s.cfg.dtfix <= 0.0 || !std::isfinite(s.cfg.dtfix))
            {
                throw std::runtime_error(
                    "TimeStep - dtfix must be positive");
            }

            if (s.cfg.htype < 1 || s.cfg.htype > 3)
            {
                throw std::runtime_error(
                    "TimeStep - htype must be 1, 2, or 3");
            }
        }
    }

    // ================================
    // CALCULATES THE ELEMENT AND NODAL TIME STEPS FOR ONE CBS ITERATION.
    //
    // FIXED-STEP MODE ASSIGNS:
    //
    //     delte(e) = deltp(i) = deltp2(i) = dtfix
    //
    // OTHERWISE, EACH ELEMENT RECEIVES:
    //
    //     dt_e = csafm min(h_e / U_e, h_e^2 / (2 D_e))
    //
    // AND THE GLOBAL TIME STEP IS:
    //
    //     dtreal = min_e(dt_e)
    //
    // LOCAL VALUES ARE RETAINED ONLY FOR ILOTS = 1 OR ILOTS = 2. TRANSIENT
    // CALCULATIONS AND THE PRESSURE-SOLVER MODES REQUIRING A COMMON OPERATOR
    // USE THE GLOBAL MINIMUM.
    //
    // INPUTS:
    //     VELOCITY FIELD, ELEMENT LENGTHS, MATERIAL DIFFUSIVITIES AND CONTROLS
    //
    // OUTPUTS:
    //     delte, deltp, deltp1, deltp2, beta1 and dtreal
    // ================================
    void TimeStep::computeTimeStep(CBSStateSI& s, const Int iitime)
    {
        validate_common_inputs(s);

        if (s.cfg.cbs_scheme != 1 && s.cfg.cbs_scheme != 0)
        {
            throw std::runtime_error(
                "TimeStep::computeTimeStep - cbs_scheme must be 1 semi-implicit or 0 explicit");
        }

        if (s.cfg.cbs_scheme == 0)
        {
            // THE TIMESTEP INFRASTRUCTURE ACCEPTS THE EXPLICIT-MODE FLAG, BUT
            // THE EXPLICIT CBS3D STEP KERNELS MUST BE PORTED BEFORE THIS PATH
            // CAN BE USED SAFELY BY THE SOLVER DRIVER.
            throw std::runtime_error(
                "Fully explicit CBS3D mode was requested, but explicit CBS3D step kernels are not yet ported.");
        }

        if (s.cfg.ilots <= -1 || s.cfg.dtfixed > 0 ||
            (s.cfg.dtfix_end > 0 && iitime <= s.cfg.dtfix_end))
        {
            for (Int ie = 1; ie <= s.cfg.nelem; ++ie)
            {
                s.delte(ie) = s.cfg.dtfix;
            }

            for (Int ip = 1; ip <= s.cfg.npoin; ++ip)
            {
                s.deltp(ip) = s.cfg.dtfix;
                s.deltp2(ip) = s.cfg.dtfix;
                s.beta1(ip) = 1.0;
            }

            s.cfg.dtreal = s.cfg.dtfix;
            return;
        }

        compute_velocity_helpers(s);

        // NODAL CHARACTERISTIC LENGTHS ARE NEEDED BY THE htype=2 PATH AND BY
        // LEGACY-STYLE DIAGNOSTICS EVEN WHEN ELEMENT TIMESTEPS ARE ULTIMATELY
        // FORCED TO A GLOBAL MINIMUM.
        compute_nodal_lengths_from_elements(s);

        computeNodalLocalTimeStep(s);

        Real dt_min = std::numeric_limits<Real>::max();

        for (Int ie = 1; ie <= s.cfg.nelem; ++ie)
        {
            const Real h = timestep_length(s, ie);
            const Real speed = timestep_speed(s, ie);

            s.delte(ie) = local_stability_dt(s, ie, h, speed);
            dt_min = std::min(dt_min, s.delte(ie));
        }

        if (dt_min <= 0.0 || !std::isfinite(dt_min))
        {
            throw std::runtime_error(
                "TimeStep::computeTimeStep - invalid global minimum timestep");
        }

        // CORRECT LEGACY ILOTS SEMANTICS:
        //
        //   ILOTS == 1 : RETAIN LOCAL element/nodal TIMESTEP
        //   ILOTS == 2 : RETAIN LOCAL TIMESTEP WITH EXTRA CAP ALREADY APPLIED
        //   OTHERWISE  : FORCE GLOBAL MINIMUM TIMESTEP
        //
        // TRANSIENT REAL-TIME RUNS ALSO USE ONE GLOBAL dt.
        if (s.cfg.transient_on > 0 ||
            s.cfg.solver_opt > 1 ||
            s.cfg.dtfixed == -1 ||
            (s.cfg.ilots != 1 && s.cfg.ilots != 2))
        {
            for (Int ie = 1; ie <= s.cfg.nelem; ++ie)
            {
                s.delte(ie) = dt_min;
            }

            for (Int ip = 1; ip <= s.cfg.npoin; ++ip)
            {
                s.deltp(ip) = dt_min;
                s.deltp2(ip) = dt_min;
            }
        }

        if (s.cfg.rem_deltp > 0)
        {
            for (Int ip = 1; ip <= s.cfg.npoin; ++ip)
            {
                if (s.deltp1(ip) > 0.0)
                {
                    s.deltp(ip) = std::min(s.deltp(ip), s.deltp1(ip));
                    s.deltp2(ip) = std::min(s.deltp2(ip), s.deltp1(ip));
                }

                s.deltp1(ip) = s.deltp(ip);
            }
        }
        else
        {
            for (Int ip = 1; ip <= s.cfg.npoin; ++ip)
            {
                s.deltp1(ip) = s.deltp(ip);
            }
        }

        s.cfg.dtreal = dt_min;
    }

    // ================================
    // CALCULATES A LOCAL STABILITY TIME STEP AT EVERY NODE.
    //
    //     dt_adv,i  = h_i / |u_i|
    //
    //     dt_diff,i = h_i^2 / (2 ANI)
    //
    //     dt_i = csafm min(dt_adv,i, dt_diff,i)
    //
    // WHEN beta_opt IS ENABLED, THE NODAL BLENDING PARAMETER IS:
    //
    //     beta_i = dt_diff,i / (dt_adv,i + dt_diff,i)
    //
    // LIMITED TO THE INTERVAL [0,1].
    // ================================
    void TimeStep::computeNodalLocalTimeStep(CBSStateSI& s)
    {
        validate_common_inputs(s);

        for (Int ip = 1; ip <= s.cfg.npoin; ++ip)
        {
            const Real h =
                (s.alen(ip) > 0.0 && std::isfinite(s.alen(ip)))
                    ? s.alen(ip)
                    : 0.0;

            const Real speed = safe_speed(node_speed(s, ip));

            if (h <= 0.0)
            {
                s.deltp(ip) = s.cfg.dtfix;
                s.deltp2(ip) = s.cfg.dtfix;
                s.beta1(ip) = 1.0;
                s.vvis(ip) = 0.0;
                continue;
            }

            const Real advective_dt = h / speed;
            const Real diffusive_dt = h * h * (0.5 / s.cfg.ani);

            s.vvis(ip) = diffusive_dt;

            Real dt = s.cfg.csafm * std::min(advective_dt, diffusive_dt);

            if (s.cfg.ilots == 2 &&
                s.cfg.deltr > 0.0 &&
                std::isfinite(s.cfg.deltr))
            {
                dt = std::min(dt, s.cfg.deltr);
            }

            if (dt <= 0.0 || !std::isfinite(dt))
            {
                throw std::runtime_error(
                    "TimeStep::computeNodalLocalTimeStep - invalid nodal timestep at node "
                    + std::to_string(ip));
            }

            s.deltp(ip) = dt;
            s.deltp2(ip) = dt;

            if (s.cfg.beta_opt > 0)
            {
                const Real denom = advective_dt + diffusive_dt + 1.0e-30;
                s.beta1(ip) = std::clamp(diffusive_dt / denom, 0.0, 1.0);
            }
            else
            {
                s.beta1(ip) = 1.0;
            }
        }
    }

    // ================================
    // APPLIES THE OPTIONAL PRESSURE-BASED TIME-STEP RESTRICTION BEFORE CBS
    // STEP 2.
    //
    // AT EVERY ELEMENT NODE, THE CANDIDATE VALUE IS:
    //
    //     dt_p = csafm2 h (|p_old| + epsilon1) / |u|
    //
    // AND THE ELEMENT TIME STEP IS REDUCED TO THE MINIMUM ADMISSIBLE VALUE.
    //
    // THIS ROUTINE ONLY DECREASES DELTE; IT NEVER INCREASES THE STABILITY
    // TIME STEP CALCULATED PREVIOUSLY.
    // ================================
    void TimeStep::applyStep2PressureTimeStepCorrection(CBSStateSI& s)
    {
        if (s.cfg.step2_check < 1)
        {
            return;
        }

        if (s.cfg.csafm2 <= 0.0 || !std::isfinite(s.cfg.csafm2))
        {
            throw std::runtime_error(
                "TimeStep::applyStep2PressureTimeStepCorrection - csafm2 must be positive");
        }

        for (Int ie = 1; ie <= s.cfg.nelem; ++ie)
        {
            Real dt_face_min = s.delte(ie);

            for (Int in = 1; in <= s.cfg.nep; ++in)
            {
                const Int ip = s.intma(in, ie);

                const Real pscale =
                    std::abs(s.pres1(ip)) + s.cfg.epsilon1;

                const Real speed = node_speed(s, ip);

                if (speed > 1.0e-14 && pscale > 0.0)
                {
                    const Real h =
                        (s.alen(ip) > 0.0)
                            ? s.alen(ip)
                            : standard_element_length(s, ie);

                    const Real candidate =
                        s.cfg.csafm2 * h * pscale / speed;

                    if (candidate > 0.0 && std::isfinite(candidate))
                    {
                        dt_face_min = std::min(dt_face_min, candidate);
                    }
                }
            }

            s.delte(ie) = dt_face_min;
        }
    }

    // ================================
    // FORMS THE TIME-DEPENDENT LEFT-HAND-SIDE COEFFICIENTS USED BY THE
    // MOMENTUM, ENERGY AND PRESSURE EQUATIONS.
    //
    // MOMENTUM DIAGONAL, FLUID DOMAIN ONLY:
    //
    //     M_u,i / dt = sum_e m_i^(e) / dt_e
    //
    //     elcoe2(i) = [M_u,i / dt]^-1
    //
    // THERMAL CAPACITANCE DIAGONAL, FLUID AND SOLID DOMAINS:
    //
    //     C_T,i / dt = sum_e rho_e cp_e m_i^(e) / dt_e
    //
    //     elcoe2p(i) = [C_T,i / dt]^-1
    //
    // PRESSURE OPERATOR, FLUID ELEMENTS ONLY:
    //
    //     A_p^(e) = dt_e H^(e)
    //
    //     gstif^(e) = dt_e gstifE^(e)
    //
    //     pdiag_i = sum_e dt_e pdiagE_i^(e)
    //
    // PRESCRIBED-PRESSURE NODES ARE CONVERTED TO UNIT DIAGONAL EQUATIONS.
    // SOLID-ONLY NODES REMAIN INACTIVE IN MOMENTUM AND PRESSURE.
    // ================================
    void TimeStep::updateLhsDiagonal(CBSStateSI& s)
    {
        s.elcoe2.fill(0.0);
        s.elcoe2p.fill(0.0);
        s.pdiag.fill(0.0);

        std::vector<char> touches_fluid;
        std::vector<char> touches_solid;
        build_node_material_touch_flags(s, touches_fluid, touches_solid);

        // MOMENTUM AND THERMAL mass/capacitance ARE DIFFERENT FIELDS IN CHT.
        //
        //   elcoe2  : INVERSE MOMENTUM mass/time DIAGONAL, FLUID DOMAIN ONLY.
        //   elcoe2p : INVERSE THERMAL capacitance/time DIAGONAL, FLUID + SOLID.
        //
        // SOLID ELEMENTS HAVE NO VELOCITY EQUATION AND MUST NOT CONTRIBUTE TO
        // elcoe2.  THEY DO CONTRIBUTE TO elcoe2p BECAUSE STEP 4 SOLVES THERMAL
        // DIFFUSION IN BOTH DOMAINS.
        for (Int ie = 1; ie <= s.cfg.nelem; ++ie)
        {
            const Real dt = s.delte(ie);

            if (dt <= 0.0 || !std::isfinite(dt))
            {
                throw std::runtime_error(
                    "TimeStep::updateLhsDiagonal - non-positive local timestep at element "
                    + std::to_string(ie));
            }

            const bool fluid_element = (s.mat_elem(ie) == 0);

            for (Int in = 1; in <= s.cfg.nep; ++in)
            {
                const Int ip = s.intma(in, ie);
                const Real mass = s.elcoe_e(element_node_index(s, ie, in));

                if (mass <= 0.0 || !std::isfinite(mass))
                {
                    throw std::runtime_error(
                        "TimeStep::updateLhsDiagonal - invalid element-node mass");
                }

                if (fluid_element)
                {
                    s.elcoe2(ip) += mass / dt;
                }

                s.elcoe2p(ip) += s.rho_cp_e(ie) * mass / dt;
            }
        }

        for (Int ip = 1; ip <= s.cfg.npoin; ++ip)
        {
            const bool fluid =
                touches_fluid[static_cast<std::size_t>(ip)] != 0;
            const bool solid =
                touches_solid[static_cast<std::size_t>(ip)] != 0;

            if (!fluid && !solid)
            {
                throw std::runtime_error(
                    "TimeStep::updateLhsDiagonal - orphan node detected at node "
                    + std::to_string(ip));
            }

            if (fluid)
            {
                if (s.elcoe2(ip) <= 0.0 || !std::isfinite(s.elcoe2(ip)))
                {
                    throw std::runtime_error(
                        "TimeStep::updateLhsDiagonal - non-positive fluid momentum mass/time diagonal at node "
                        + std::to_string(ip));
                }

                s.elcoe2(ip) = 1.0 / s.elcoe2(ip);
            }
            else
            {
                // SOLID-ONLY NODE: NO velocity/momentum EQUATION.
                s.elcoe2(ip) = 0.0;
            }

            if (s.elcoe2p(ip) <= 0.0 || !std::isfinite(s.elcoe2p(ip)))
            {
                throw std::runtime_error(
                    "TimeStep::updateLhsDiagonal - non-positive capacitance/time diagonal at node "
                    + std::to_string(ip));
            }

            s.elcoe2p(ip) = 1.0 / s.elcoe2p(ip);
        }

        // PRESSURE STIFFNESS AND PRESSURE JACOBI DIAGONAL ARE FLUID-DOMAIN
        // OPERATORS.  SOLID ELEMENTS ARE EXPLICITLY SKIPPED RATHER THAN RELYING
        // ON THEIR ASSEMBLED PRESSURE COEFFICIENTS BEING ZERO.
        for (Int ie = 1; ie <= s.cfg.nelem; ++ie)
        {
            const Real dt = s.delte(ie);

            if (s.mat_elem(ie) != 0)
            {
                for (Int ig = 1; ig <= s.cfg.gsdim; ++ig)
                {
                    const Int idx = pressure_offdiag_index(s, ie, ig);
                    s.gstif(idx) = 0.0;
                }

                continue;
            }

            for (Int ig = 1; ig <= s.cfg.gsdim; ++ig)
            {
                const Int idx = pressure_offdiag_index(s, ie, ig);
                s.gstif(idx) = s.gstifE(idx) * dt;
            }

            for (Int in = 1; in <= s.cfg.nep; ++in)
            {
                const Int idx = element_node_index(s, ie, in);
                const Int ip = s.intma(in, ie);

                s.pdiag(ip) += s.pdiagE(idx) * dt;
            }
        }

        for (Int ip = 1; ip <= s.cfg.npoin; ++ip)
        {
            const bool fluid =
                touches_fluid[static_cast<std::size_t>(ip)] != 0;
            const bool solid =
                touches_solid[static_cast<std::size_t>(ip)] != 0;

            if (fluid)
            {
                if (std::abs(s.pdiag(ip)) <= 1.0e-14 || !std::isfinite(s.pdiag(ip)))
                {
                    throw std::runtime_error(
                        "TimeStep::updateLhsDiagonal - zero pressure diagonal on fluid-connected node "
                        + std::to_string(ip));
                }
            }
            else if (solid)
            {
                // SOLID-ONLY NODE: INACTIVE PRESSURE LOCATION, NOT A PRESSURE BC.
                // DO NOT ADD IT TO bc_list; CG/matvec LOGIC MUST EXCLUDE IT FROM
                // PRESSURE DOT PRODUCTS AND PRESSURE UPDATES.
                s.pdiag(ip) = 0.0;
                s.pres(ip) = 0.0;
                s.rhs1(ip) = 0.0;
            }
        }

        // REAL PRESSURE CONSTRAINTS ONLY: OUTLET NODES OR ONE REFERENCE NODE FOR
        // CLOSED FLUID CAVITIES.  SOLID-ONLY INACTIVE NODES MUST NOT BE INSERTED
        // INTO THIS LIST.
        for (Int i = 1; i <= s.cfg.bc_fixed; ++i)
        {
            const Int ip = s.bc_list(i);

            if (ip < 1 || ip > s.cfg.npoin)
            {
                throw std::runtime_error(
                    "TimeStep::updateLhsDiagonal - fixed pressure node out of range");
            }

            if (touches_fluid[static_cast<std::size_t>(ip)] == 0)
            {
                throw std::runtime_error(
                    "TimeStep::updateLhsDiagonal - fixed pressure node is not connected to the fluid pressure domain, node "
                    + std::to_string(ip));
            }

            s.pdiag(ip) = 1.0;
            s.pres(ip) = s.bc_values(i);
            s.rhs1(ip) = s.bc_values(i);
        }
    }

}
