// ================================
// CBS3D
//
// ENERGY-EQUATION RESIDUAL ASSEMBLY FOR THREE-DIMENSIONAL CONJUGATE HEAT
// TRANSFER.
//
// GOVERNING EQUATION:
//
//     rho cp [ dT/dt + u . grad(T) ]
//         = div(k grad(T)) + Q
//
// THE ASSEMBLED THERMAL RESIDUAL IS:
//
//     r_T = r_conv + r_stab + r_diff + r_source + r_flux
//
// WHERE:
//
//     r_conv    FLUID CONVECTION
//     r_stab    CBS/SUPG-style THERMAL STABILISATION
//     r_diff    THERMAL DIFFUSION IN FLUID AND SOLID
//     r_source  VOLUMETRIC HEAT GENERATION
//     r_flux    PRESCRIBED SURFACE HEAT FLUX
//
// THE NODAL UPDATE IS PERFORMED LATER IN Steps::step4Energy():
//
//     T^(n+1) = T^n + elcoe2p * rhs1
//
// THE TEMPERATURE STORED IN temperature1 IS USED DURING ASSEMBLY, WHILE THE
// CORRECTED VELOCITY AVAILABLE AFTER CBS STEP 3 IS USED FOR FLUID CONVECTION.
// ================================

#include "cbs/assembly/EnergyAssembly.hpp"

#include <cmath>
#include <stdexcept>
#include <string>

namespace cbs
{
    namespace
    {
        int material_filter = 0;

        // RETURNS THE ONE-DIMENSIONAL STORAGE POSITION OF:
        //
        //     dN_local_node / dx_dim
        //
        // FOR TETRAHEDRAL ELEMENT ie.
        Int dNkdx_index(
            const CBSStateSI& s,
            Int ie,
            Int dim,
            Int local_node)
        {
            return (ie - 1) * s.cfg.ndim * s.cfg.nep
                + (dim - 1) * s.cfg.nep
                + local_node;
        }


        // FLUID ELEMENTS ARE IDENTIFIED BY:
        //
        //     mat_elem(e) = 0


        // CHECKS THE FIXED DIMENSIONS REQUIRED BY THE PRESENT THREE-DIMENSIONAL
        // P1 TETRAHEDRAL ENERGY FORMULATION.
        void validate_energy_dimensions(const CBSStateSI& s)
        {
            if (s.cfg.ndim != 3 ||
                s.cfg.nep != 4 ||
                s.cfg.nsid != 4 ||
                s.cfg.nsidp != 3 ||
                s.cfg.ndim1 != 4)
            {
                throw std::runtime_error(
                    "EnergyAssembly - CBS3D energy assembly requires ndim=3, nep=4, nsid=4, nsidp=3, ndim1=4");
            }
        }


        // RETURNS ONE CARTESIAN DERIVATIVE OF A TETRAHEDRAL SHAPE FUNCTION:
        //
        //     grad(N_a)_dim = dN_a / dx_dim
        Real grad(
            const CBSStateSI& s,
            Int ie,
            Int dim,
            Int local_node)
        {
            return s.dNkdx(dNkdx_index(s, ie, dim, local_node));
        }


        // ================================
        // CALCULATES THE CONSTANT TEMPERATURE GRADIENT INSIDE ONE P1
        // TETRAHEDRAL ELEMENT.
        //
        // THE FINITE-ELEMENT INTERPOLATION IS:
        //
        //     T(x,y,z) = sum_a N_a(x,y,z) T_a
        //
        // THEREFORE:
        //
        //     grad(T) = sum_a T_a grad(N_a)
        //
        // SINCE grad(N_a) IS CONSTANT IN A LINEAR TETRAHEDRON, grad(T) IS ALSO
        // CONSTANT INSIDE THE ELEMENT.
        //
        // THE TEMPERATURE FROM THE BEGINNING OF THE CBS ITERATION,
        // temperature1, IS USED SO THAT THE THERMAL RESIDUAL REMAINS EXPLICIT
        // IN TEMPERATURE.
        // ================================
        void compute_temperature_gradient(
            const CBSStateSI& s,
            Int ie,
            Real& dTdx,
            Real& dTdy,
            Real& dTdz)
        {
            dTdx = 0.0;
            dTdy = 0.0;
            dTdz = 0.0;

            // STEP 4 USES THE TEMPERATURE SAVED AT THE START OF THE CBS
            // ITERATION.  THIS KEEPS THE SCALAR UPDATE EXPLICIT IN TEMPERATURE,
            // AS IN CBS2D++_SI.
            for (Int a = 1; a <= s.cfg.nep; ++a)
            {
                const Int ip = s.intma(a, ie);
                const Real T = s.temperature1(ip);

                dTdx += grad(s, ie, 1, a) * T;
                dTdy += grad(s, ie, 2, a) * T;
                dTdz += grad(s, ie, 3, a) * T;
            }
        }


        // CHECKS THE ELEMENT THERMAL PROPERTIES REQUIRED BY THE ENERGY
        // EQUATION:
        //
        //     rho_cp_e = rho_e cp_e > 0
        //
        //     k_e > 0
        //
        //     Qvol_e IS FINITE
        void validate_material_properties(
            const CBSStateSI& s,
            Int ie)
        {
            if (s.rho_cp_e(ie) <= 0.0 || !std::isfinite(s.rho_cp_e(ie)))
            {
                throw std::runtime_error(
                    "EnergyAssembly::assembleStep4Rhs - invalid rho*Cp at element "
                    + std::to_string(ie));
            }

            if (s.k_e(ie) <= 0.0 || !std::isfinite(s.k_e(ie)))
            {
                throw std::runtime_error(
                    "EnergyAssembly::assembleStep4Rhs - invalid thermal conductivity at element "
                    + std::to_string(ie));
            }

            if (!std::isfinite(s.Qvol_e(ie)))
            {
                throw std::runtime_error(
                    "EnergyAssembly::assembleStep4Rhs - invalid volumetric source at element "
                    + std::to_string(ie));
            }
        }


        // ================================
        // DIVERGENCE OF THE P1 VELOCITY IN ONE ELEMENT (CONSTANT):
        //
        //     div(u_h) = sum_b u_b . grad(N_b)
        //
        // THE CBS VELOCITY SATISFIES CONTINUITY ONLY WEAKLY, SO div(u_h) IS
        // SMALL BUT NOT ZERO. WITH THE CONVECTIVE FORM ALONE THE GLOBAL HEAT
        // BALANCE CARRIES AN ERROR int rhoCp (T - T_ref) div(u_h); WITH LOCAL
        // TIME STEPPING (LARGER PRESSURE STABILISATION) THIS WAS 24 % OF THE
        // HEAT INPUT ON THE U-CHANNEL CHECK CASE. ADDING (T - T_ref) div(u_h)
        // GIVES THE CONSERVATIVE FORM div(rhoCp u (T - T_ref)), WHOSE ELEMENT
        // sum IS EXACTLY THE BOUNDARY ENTHALPY FLUX RELATIVE TO THE INLET
        // TEMPERATURE T_ref.
        // ================================
        Real element_velocity_divergence(
            const CBSStateSI& s,
            Int ie)
        {
            Real div_u = 0.0;

            for (Int b = 1; b <= s.cfg.nep; ++b)
            {
                const Int ip = s.intma(b, ie);

                div_u +=
                    s.unkno(1, ip) * grad(s, ie, 1, b) +
                    s.unkno(2, ip) * grad(s, ie, 2, b) +
                    s.unkno(3, ip) * grad(s, ie, 3, b);
            }

            return div_u;
        }


        // ================================
        // ADDS THE GALERKIN CONVECTION CONTRIBUTION FOR ONE FLUID ELEMENT.
        //
        // STRONG THERMAL-ADVECTION TERM:
        //
        //     rho cp u . grad(T)
        //
        // WEAK RESIDUAL CONTRIBUTION:
        //
        //     r_conv,a^(e)
        //       = -integral(V_e) N_a rho cp
        //          [u . grad(T)] dV
        //
        // FOR P1 TETRAHEDRA:
        //
        //     integral(V_e) N_a N_b dV
        //       = V_e/10    WHEN A = b
        //       = V_e/20    WHEN A != b
        //
        // HENCE:
        //
        //     r_conv,a^(e)
        //       = -RHO cp V_e/20
        //          [(sum_b u_b + u_a) . grad(T)]
        //
        // SINCE:
        //
        //     det(J_e) = 6 V_e
        //
        // THE IMPLEMENTED FACTOR IS:
        //
        //     rho cp det(J_e) / 120
        //
        // THE CORRECTED VELOCITY FROM CBS STEP 3 IS USED.
        // ================================
        void add_fluid_convection(
            const CBSStateSI& s,
            Int ie,
            Real dTdx,
            Real dTdy,
            Real dTdz,
            Real lrhs[5])
        {
            // WEAK ADVECTION TERM:
            //
            //   - int_Omega N_a rhoCp (u.gradT) dOmega
            //
            // FOR P1 TETRAHEDRA, u IS LINEARLY INTERPOLATED AND gradT IS
            // CONSTANT.  THE EXACT MASS-INTEGRATED NODAL FACTOR IS:
            //
            //   int N_a N_b dOmega =
            //       V/10 IF a=b
            //       V/20 IF a!=b
            //
            // THEREFORE:
            //
            //   R_a_conv = -rhoCp * V/20 * (sum_b u_b + u_a).gradT
            //
            // WITH detJ = 6V, V/20 = detJ/120.
            const Real adv_factor = s.rho_cp_e(ie) * s.detJ(ie) / 120.0;

            Real u_sum = 0.0;
            Real v_sum = 0.0;
            Real w_sum = 0.0;

            for (Int b = 1; b <= s.cfg.nep; ++b)
            {
                const Int ip = s.intma(b, ie);

                // USE THE CORRECTED VELOCITY AVAILABLE AFTER STEP 3.
                u_sum += s.unkno(1, ip);
                v_sum += s.unkno(2, ip);
                w_sum += s.unkno(3, ip);
            }

            // CONSERVATIVE CORRECTION (SEE element_velocity_divergence):
            //
            //   - int_Omega N_a rhoCp (T - T_ref) div(u_h) dOmega
            //
            // SO THAT THE ELEMENT sum OF THE ADVECTION TERM IS THE BOUNDARY
            // FLUX OF rhoCp u (T - T_ref) EVEN THOUGH THE DISCRETE CBS VELOCITY
            // IS ONLY WEAKLY DIVERGENCE-FREE.
            const Real div_u = element_velocity_divergence(s, ie);
            const Real t_ref = s.cfg.inlet_temperature;
            Real t_sum = 0.0;

            for (Int b = 1; b <= s.cfg.nep; ++b)
            {
                t_sum += s.temperature1(s.intma(b, ie)) - t_ref;
            }

            for (Int a = 1; a <= s.cfg.nep; ++a)
            {
                const Int ip = s.intma(a, ie);

                const Real u_weight = u_sum + s.unkno(1, ip);
                const Real v_weight = v_sum + s.unkno(2, ip);
                const Real w_weight = w_sum + s.unkno(3, ip);

                const Real advT =
                    u_weight * dTdx +
                    v_weight * dTdy +
                    w_weight * dTdz;

                const Real theta_weight =
                    t_sum + (s.temperature1(ip) - t_ref);

                lrhs[a] -= adv_factor * (advT + div_u * theta_weight);
            }
        }


        // ================================
        // ADDS THE CBS CONVECTION-STABILISATION CONTRIBUTION FOR ONE
        // FLUID ELEMENT.
        //
        // THE IMPLEMENTED SCALAR CHARACTERISTIC TERM IS:
        //
        //     r_stab,a^(e)
        //       = dt_e/2 integral(V_e)
        //          rho cp [u_bar . grad(N_a)]
        //                 [u_bar . grad(T)] dV
        //
        // WHERE THE ELEMENT-AVERAGE VELOCITY IS:
        //
        //     u_bar = (1/4) sum_a u_a
        //
        // BECAUSE THE VELOCITY AVERAGES AND THE P1 GRADIENTS ARE CONSTANT
        // WITHIN THE ELEMENT:
        //
        //     r_stab,a^(e)
        //       = dt_e/2 rho cp V_e
        //          [u_bar . grad(N_a)]
        //          [u_bar . grad(T)]
        //
        // THIS TERM IS APPLIED ONLY TO FLUID ELEMENTS.
        // ================================
        void add_fluid_convection_stabilisation(
            const CBSStateSI& s,
            Int ie,
            Real dTdx,
            Real dTdy,
            Real dTdz,
            Real lrhs[5])
        {
            // SCALAR CBS/SUPG-style CHARACTERISTIC CORRECTION FOR THERMAL
            // ADVECTION:
            //
            //   - dt/2 int_Omega rhoCp (u.gradN_a) (u.gradT) dOmega   (RESIDUAL SIGN)
            //
            // THIS IS THE SCALAR ANALOGUE OF THE Step-1 CHARACTERISTIC
            // CORRECTION USED FOR MOMENTUM.  IT IS APPLIED ONLY IN THE FLUID,
            // WHERE THERMAL ADVECTION EXISTS.  THE ELEMENT-AVERAGE VELOCITY IS
            // USED TO KEEP THE FIRST CHT PORT ROBUST AND DETERMINISTIC.
            const Real dt = s.delte(ie);

            if (dt <= 0.0 || !std::isfinite(dt))
            {
                throw std::runtime_error(
                    "EnergyAssembly::assembleStep4Rhs - element timestep must be positive for thermal stabilisation at element "
                    + std::to_string(ie));
            }

            Real ubar = 0.0;
            Real vbar = 0.0;
            Real wbar = 0.0;

            for (Int a = 1; a <= s.cfg.nep; ++a)
            {
                const Int ip = s.intma(a, ie);

                ubar += s.unkno(1, ip);
                vbar += s.unkno(2, ip);
                wbar += s.unkno(3, ip);
            }

            ubar /= static_cast<Real>(s.cfg.nep);
            vbar /= static_cast<Real>(s.cfg.nep);
            wbar /= static_cast<Real>(s.cfg.nep);

            const Real advT =
                ubar * dTdx +
                vbar * dTdy +
                wbar * dTdz;

            const Real volume = s.detJ(ie) / 6.0;
            const Real tau_factor = 0.5 * dt * s.rho_cp_e(ie) * volume;

            for (Int a = 1; a <= s.cfg.nep; ++a)
            {
                const Real u_gradNa =
                    ubar * grad(s, ie, 1, a) +
                    vbar * grad(s, ie, 2, a) +
                    wbar * grad(s, ie, 3, a);

                lrhs[a] -= tau_factor * u_gradNa * advT;
            }
        }


        // ================================
        // ADDS THE THERMAL-DIFFUSION CONTRIBUTION FOR ONE ELEMENT.
        //
        // CONDUCTIVE TERM:
        //
        //     div(k grad(T))
        //
        // AFTER INTEGRATION BY PARTS:
        //
        //     r_diff,a^(e)
        //       = -integral(V_e)
        //          k grad(N_a) . grad(T) dV
        //
        //       + integral(Gamma_e)
        //          N_a k grad(T) . n dGamma
        //
        // THE VOLUME CONTRIBUTION IS ASSEMBLED HERE:
        //
        //     r_diff,a^(e)
        //       = -k_e V_e grad(N_a) . grad(T)
        //
        // PRESCRIBED EXTERNAL HEAT FLUX IS ADDED SEPARATELY BY
        // add_prescribed_heat_flux().
        //
        // THIS TERM IS ASSEMBLED IN BOTH FLUID AND SOLID ELEMENTS.
        // ================================
        void add_thermal_diffusion(
            const CBSStateSI& s,
            Int ie,
            Real dTdx,
            Real dTdy,
            Real dTdz,
            Real lrhs[5])
        {
            // DIFFUSION WEAK FORM AFTER INTEGRATION BY PARTS:
            //
            //   - int_Omega k grad(N_a).grad(T) dOmega
            //
            // EXTERNAL NEUMANN HEAT FLUX IS NOT INCLUDED HERE.  IT IS ADDED
            // EXPLICITLY ONLY FOR BC 532 IN add_prescribed_heat_flux().
            const Real volume = s.detJ(ie) / 6.0;

            // LAMINAR AND SOLID CALCULATION:
            //
            //     k_used = k_e
            //
            // TURBULENT FLUID HEAT-TRANSFER CALCULATION:
            //
            //     k_used = k_eff_e
            //
            // WHERE:
            //
            //     k_eff_e = k_e + rho cp nu_t / Pr_t
            //
            // THE TURBULENT ADDITION IS NEVER APPLIED IN SOLID ELEMENTS.
            Real k = s.k_e(ie);

            if (s.cfg.turbulence_on > 0 &&
                s.cfg.turbulent_thermal_diffusivity_on > 0 &&
                is_fluid_element(s, ie))
            {
                k = s.k_eff_e(ie);
            }

            if (k <= 0.0 || !std::isfinite(k))
            {
                throw std::runtime_error(
                    "EnergyAssembly::assembleStep4Rhs - invalid effective thermal conductivity at element "
                    + std::to_string(ie));
            }

            for (Int a = 1; a <= s.cfg.nep; ++a)
            {
                const Real gradNi_dot_gradT =
                    grad(s, ie, 1, a) * dTdx +
                    grad(s, ie, 2, a) * dTdy +
                    grad(s, ie, 3, a) * dTdz;

                lrhs[a] -= k * volume * gradNi_dot_gradT;
            }
        }


        // ================================
        // RESOLVES THE ELEMENT VOLUMETRIC HEAT SOURCE.
        //
        // INPUT CONTRACT:
        //
        //     FLUID ELEMENT (mat_elem == 0)
        //         Q_e = Qvol_e FROM .matprop
        //
        //     SOLID ELEMENT (mat_elem != 0)
        //         source_solid != 0  -> Q_e = source_solid FROM .par
        //         source_solid == 0  -> Q_e = Qvol_e FROM .matprop
        //
        // A NON-ZERO .par SOURCE AND NON-ZERO SOLID .matprop SOURCE ARE NOT
        // ADDED TOGETHER.  THAT AMBIGUOUS DOUBLE SPECIFICATION IS REJECTED.
        // ================================
        Real element_volumetric_source(
            const CBSStateSI& s,
            Int ie)
        {
            const Real material_source = s.Qvol_e(ie);

            if (!std::isfinite(material_source))
            {
                throw std::runtime_error(
                    "EnergyAssembly::assembleStep4Rhs - non-finite .matprop volumetric source at element "
                    + std::to_string(ie));
            }

            if (is_fluid_element(s, ie))
            {
                return material_source;
            }

            const Real parameter_source = s.cfg.source_solid;

            if (!std::isfinite(parameter_source))
            {
                throw std::runtime_error(
                    "EnergyAssembly::assembleStep4Rhs - non-finite source_solid in .par");
            }

            if (parameter_source != 0.0 && material_source != 0.0)
            {
                throw std::runtime_error(
                    "EnergyAssembly::assembleStep4Rhs - solid volumetric heat source is specified in both .par source_solid and .matprop Qvol; use exactly one source definition");
            }

            return parameter_source != 0.0
                ? parameter_source
                : material_source;
        }


        // ================================
        // ADDS A UNIFORM ELEMENT VOLUMETRIC HEAT SOURCE.
        //
        // WEAK SOURCE CONTRIBUTION:
        //
        //     r_source,a^(e)
        //       = integral(V_e) N_a Q_e dV
        //
        // FOR A P1 TETRAHEDRON:
        //
        //     integral(V_e) N_a dV = V_e/4
        //
        // THEREFORE:
        //
        //     r_source,a^(e) = Q_e V_e/4
        //
        // SINCE det(J_e) = 6V_e:
        //
        //     V_e/4 = det(J_e)/24
        //
        // WHICH IS REPRESENTED BY mass_factor.
        // ================================
        void add_volumetric_source(
            const CBSStateSI& s,
            Int ie,
            Real lrhs[5])
        {
            // DIMENSIONAL SOURCE TERM:
            //
            //   int_Omega N_a Q dOmega = Q * V/4 = Q * detJ/24.
            //
            // SOLID source_solid IS READ FROM .par. PER-MATERIAL Qvol_e FROM
            // .matprop REMAINS AVAILABLE WHEN source_solid IS ZERO AND IS THE
            // ONLY VOLUMETRIC-SOURCE MECHANISM FOR FLUID ELEMENTS.
            const Real qvol = element_volumetric_source(s, ie);

            if (qvol == 0.0)
            {
                return;
            }

            const Real source = qvol * s.heat_source_scale * s.detJ(ie) * s.cfg.mass_factor;

            for (Int a = 1; a <= s.cfg.nep; ++a)
            {
                lrhs[a] += source;
            }
        }


        // ================================
        // ADDS THE PRESCRIBED EXTERNAL HEAT-FLUX CONTRIBUTION ON BC 532.
        //
        // THE ADOPTED SIGN CONVENTION IS:
        //
        //     POSITIVE heat_flux_bc = HEAT ENTERING THE THERMAL DOMAIN
        //
        // FOR A TRIANGULAR P1 BOUNDARY FACE:
        //
        //     r_flux,a^(f)
        //       = integral(Gamma_f) N_a q'' dGamma
        //
        // SINCE:
        //
        //     integral(Gamma_f) N_a dGamma = A_f/3
        //
        // EACH FACE NODE RECEIVES:
        //
        //     r_flux,a^(f) = q'' A_f/3
        //
        // NO HEAT-FLUX TERM IS APPLIED ON BC 901. THAT BOUNDARY IS THE
        // CONFORMAL FLUID-SOLID INTERFACE.
        // ================================
        void add_prescribed_heat_flux(CBSStateSI& s)
        {
            // PRESCRIBED HEAT FLUX IS APPLIED ONLY ON BC 532.
            //
            // FOR A TRIANGULAR P1 FACE:
            //
            //   int_Gamma N_a q'' dGamma = q'' * A/3.
            //
            // POSITIVE heat_flux_bc MEANS HEAT ENTERING THE COMPUTATIONAL
            // THERMAL DOMAIN.
            if (s.cfg.heat_flux_bc == 0.0)
            {
                return;
            }

            for (Int ib = 1; ib <= s.cfg.nboun; ++ib)
            {
                const Int bc = s.iside(s.cfg.bsid, ib);

                if (bc != s.cfg.bc_noslip_heatflux_wall)
                {
                    continue;
                }

                const Real area = s.face_norm(4, ib);

                if (area <= 0.0 || !std::isfinite(area))
                {
                    throw std::runtime_error(
                        "EnergyAssembly::assembleStep4Rhs - invalid heat-flux boundary face area");
                }

                const Real contribution =
                    s.heat_source_scale * s.cfg.heat_flux_bc * area / static_cast<Real>(s.cfg.nsidp);

                for (Int in = 1; in <= s.cfg.nsidp; ++in)
                {
                    const Int ip = s.iside(in, ib);

                    if (ip < 1 || ip > s.cfg.npoin)
                    {
                        throw std::runtime_error(
                            "EnergyAssembly::assembleStep4Rhs - heat-flux boundary node out of range");
                    }

                    s.rhs1(ip) += contribution;
                }
            }
        }
    }


    // ================================
    // ASSEMBLES THE COMPLETE CBS STEP 4 THERMAL RESIDUAL.
    //
    // FOR EVERY TETRAHEDRAL ELEMENT:
    //
    //     1. VALIDATE GEOMETRY AND MATERIAL PROPERTIES.
    //     2. CALCULATE grad(T) FROM temperature1.
    //     3. ADD CONVECTION AND STABILISATION FOR FLUID ELEMENTS.
    //     4. ADD DIFFUSION FOR FLUID AND SOLID ELEMENTS.
    //     5. ADD VOLUMETRIC HEAT GENERATION.
    //     6. SCATTER THE ELEMENT RESIDUAL INTO rhs1.
    //
    // AFTER ALL VOLUME TERMS ARE ASSEMBLED, PRESCRIBED HEAT FLUX IS ADDED ON
    // BC 532 BOUNDARY FACES.
    //
    // FLUID-SOLID INTERFACE CONTINUITY REQUIRES NO SEPARATE BOUNDARY TERM
    // BECAUSE THE CONFORMAL MESH SHARES THE SAME NODAL TEMPERATURE UNKNOWNS
    // ACROSS BC 901.
    //
    // INPUTS:
    //     temperature1  TEMPERATURE AT THE BEGINNING OF THE CBS ITERATION
    //     UNKNO         CORRECTED VELOCITY FROM CBS STEP 3
    //     rho_cp_e      ELEMENT VOLUMETRIC HEAT CAPACITY
    //     k_e           ELEMENT THERMAL CONDUCTIVITY
    //     Qvol_e        OPTIONAL PER-MATERIAL VOLUMETRIC HEAT SOURCE
    //     source_solid  OPTIONAL UNIFORM SOLID SOURCE FROM .par
    //     DELTE         ELEMENT TIME STEP USED BY STABILISATION
    //
    // OUTPUT:
    //     rhs1          ASSEMBLED GLOBAL THERMAL RESIDUAL
    // ================================
    void EnergyAssembly::setMaterialFilter(const int filter)
    {
        if (filter < 0 || filter > 2)
        {
            throw std::runtime_error("EnergyAssembly::setMaterialFilter - filter must be 0, 1 or 2");
        }

        material_filter = filter;
    }

    void EnergyAssembly::assembleStep4Rhs(CBSStateSI& s)
    {
        validate_energy_dimensions(s);

        s.rhs1.fill(0.0);

        for (Int ie = 1; ie <= s.cfg.nelem; ++ie)
        {
            if (s.detJ(ie) <= 0.0 || !std::isfinite(s.detJ(ie)))
            {
                throw std::runtime_error(
                    "EnergyAssembly::assembleStep4Rhs - invalid detJ at element "
                    + std::to_string(ie));
            }

            validate_material_properties(s, ie);

            if ((material_filter == 1 && !is_fluid_element(s, ie)) ||
                (material_filter == 2 && is_fluid_element(s, ie)))
            {
                continue;
            }

            Real dTdx = 0.0;
            Real dTdy = 0.0;
            Real dTdz = 0.0;

            compute_temperature_gradient(s, ie, dTdx, dTdy, dTdz);

            Real lrhs[5] = { 0.0, 0.0, 0.0, 0.0, 0.0 };

            if (is_fluid_element(s, ie))
            {
                add_fluid_convection(s, ie, dTdx, dTdy, dTdz, lrhs);
                add_fluid_convection_stabilisation(s, ie, dTdx, dTdy, dTdz, lrhs);
            }

            // DIFFUSION AND VOLUMETRIC SOURCE ARE ASSEMBLED IN BOTH FLUID AND
            // SOLID MATERIALS. INTERFACE CONTINUITY IS HANDLED NATURALLY BY
            // THE CONFORMAL SHARED-NODE FEM MESH, SO BC 901 HAS NO BOUNDARY RHS.
            // IN MPI PRODUCTION, rhs1 IS REVERSE-ADDED FROM GHOSTS TO OWNERS
            // IMMEDIATELY AFTER THIS SHARED ASSEMBLY, WHICH ALSO PARALLELISES
            // THE VOLUMETRIC-SOURCE CONTRIBUTION WITHOUT A SEPARATE COLLECTIVE.
            add_thermal_diffusion(s, ie, dTdx, dTdy, dTdz, lrhs);
            add_volumetric_source(s, ie, lrhs);

            for (Int a = 1; a <= s.cfg.nep; ++a)
            {
                const Int ip = s.intma(a, ie);
                s.rhs1(ip) += lrhs[a];
            }
        }

        add_prescribed_heat_flux(s);
    }


    // ================================
    // LINEAR ELEMENT OPERATOR OF THE STEP-4 RESIDUAL (SEE THE HEADER).
    // EACH BLOCK MIRRORS THE FUNCTION ABOVE THAT ASSEMBLES IT:
    //   add_fluid_convection            -a_f [w_a . gradN_b + div_u (1 + d_ab)]
    //   add_fluid_convection_stabilisation  -tau (u_bar.gradN_a)(u_bar.gradN_b)
    //   add_thermal_diffusion           -k V gradN_a . gradN_b
    // THE T_ref SHIFT AND THE SOURCES ARE CONSTANT AND STAY IN THE RHS.
    // ================================
    void EnergyAssembly::elementOperator(const CBSStateSI& s, Int ie, Real M[5][5])
    {
        for (Int a = 0; a <= 4; ++a)
        {
            for (Int b = 0; b <= 4; ++b)
            {
                M[a][b] = 0.0;
            }
        }

        const Real volume = s.detJ(ie) / 6.0;

        if (is_fluid_element(s, ie))
        {
            const Real adv_factor = s.rho_cp_e(ie) * s.detJ(ie) / 120.0;
            const Real div_u = element_velocity_divergence(s, ie);

            Real u_sum = 0.0;
            Real v_sum = 0.0;
            Real w_sum = 0.0;
            for (Int b = 1; b <= s.cfg.nep; ++b)
            {
                const Int ip = s.intma(b, ie);
                u_sum += s.unkno(1, ip);
                v_sum += s.unkno(2, ip);
                w_sum += s.unkno(3, ip);
            }

            const Real tau_factor = 0.5 * s.delte(ie) * s.rho_cp_e(ie) * volume;
            const Real ubar = u_sum / static_cast<Real>(s.cfg.nep);
            const Real vbar = v_sum / static_cast<Real>(s.cfg.nep);
            const Real wbar = w_sum / static_cast<Real>(s.cfg.nep);

            for (Int a = 1; a <= s.cfg.nep; ++a)
            {
                const Int ip = s.intma(a, ie);
                const Real u_weight = u_sum + s.unkno(1, ip);
                const Real v_weight = v_sum + s.unkno(2, ip);
                const Real w_weight = w_sum + s.unkno(3, ip);

                const Real u_gradNa =
                    ubar * grad(s, ie, 1, a) +
                    vbar * grad(s, ie, 2, a) +
                    wbar * grad(s, ie, 3, a);

                for (Int b = 1; b <= s.cfg.nep; ++b)
                {
                    const Real u_gradNb =
                        ubar * grad(s, ie, 1, b) +
                        vbar * grad(s, ie, 2, b) +
                        wbar * grad(s, ie, 3, b);

                    M[a][b] -= adv_factor *
                        (u_weight * grad(s, ie, 1, b) +
                         v_weight * grad(s, ie, 2, b) +
                         w_weight * grad(s, ie, 3, b) +
                         div_u * (a == b ? 2.0 : 1.0));

                    M[a][b] -= tau_factor * u_gradNa * u_gradNb;
                }
            }
        }

        Real k = s.k_e(ie);
        if (s.cfg.turbulence_on > 0 &&
            s.cfg.turbulent_thermal_diffusivity_on > 0 &&
            is_fluid_element(s, ie))
        {
            k = s.k_eff_e(ie);
        }

        for (Int a = 1; a <= s.cfg.nep; ++a)
        {
            for (Int b = 1; b <= s.cfg.nep; ++b)
            {
                M[a][b] -= k * volume *
                    (grad(s, ie, 1, a) * grad(s, ie, 1, b) +
                     grad(s, ie, 2, a) * grad(s, ie, 2, b) +
                     grad(s, ie, 3, a) * grad(s, ie, 3, b));
            }
        }
    }


}
