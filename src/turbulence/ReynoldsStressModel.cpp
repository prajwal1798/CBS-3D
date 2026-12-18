// ================================
// CBS3D
//
// SSG/LRR-OMEGA REYNOLDS-STRESS MODEL: FIELD MANAGEMENT AND CBS TRANSPORT STEP.
//
//     (M_L/dt + C)(phi^{n+1} - phi^n) = - INT N_a div(u phi)
//                                       - dt/2 INT div(u N_a) div(u phi)
//                                       - INT grad(N_a) . K grad(phi)
//                                       + INT N_a S(phi)
//
//     phi = R_11, R_22, R_33, R_12, R_13, R_23, omega
//
//     K_R     = (nu + D_SD nu_t / C_mu) I                  SIMPLE
//             = nu I + D_GGD R / (C_mu omega)               GENERALISED
//     K_omega = (nu + sigma_w nu_t) I,   nu_t = k / omega
//
//     S_ij    = P_ij + PI_ij - (2/3) C_mu k omega delta_ij
//     S_omega = alpha (omega/k) P_kk/2 - beta omega^2
//               + (sigma_d/omega) max(grad k . grad omega, 0)
// ================================

#include "cbs/turbulence/ReynoldsStressModel.hpp"

#include "cbs/assembly/LiuNithiarasuKernels.hpp"
#include "cbs/assembly/ScalarTransportAssembly.hpp"
#include "cbs/boundary/DistributedSymmetry.hpp"
#include "cbs/parallel/HaloExchange.hpp"
#include "cbs/turbulence/SSGLRROmega.hpp"

#ifdef CBS3D_USE_MPI
#include <mpi.h>
#endif

#include <algorithm>
#include <cmath>
#include <iostream>
#include <ios>
#include <sstream>
#include <stdexcept>
#include <string>

namespace cbs
{
    namespace
    {
        constexpr Int n_stress = 6;
        constexpr Int n_fields = 7;
        constexpr Int omega_row = 7;

        // (i, j) OF EACH STRESS COMPONENT.
        constexpr Int comp_i[7] = { 0, 1, 2, 3, 1, 1, 2 };
        constexpr Int comp_j[7] = { 0, 1, 2, 3, 2, 3, 3 };

        bool parallel(const CBSStateSI& s)
        {
            return s.mpi_enabled && s.mpi_size > 1;
        }

        Real allreduce(const CBSStateSI& s, Real value, const bool maximum)
        {
#ifdef CBS3D_USE_MPI
            if (parallel(s))
            {
                Real global = value;
                if (MPI_Allreduce(&value, &global, 1, MPI_DOUBLE,
                        maximum ? MPI_MAX : MPI_MIN, MPI_COMM_WORLD) != MPI_SUCCESS)
                {
                    throw std::runtime_error("ReynoldsStressModel - MPI_Allreduce failed");
                }
                return global;
            }
#else
            (void)s;
            (void)maximum;
#endif
            return value;
        }

        Int dNkdx_index(const CBSStateSI& s, const Int ie, const Int dim, const Int a)
        {
            return (ie - 1) * s.cfg.ndim * s.cfg.nep + (dim - 1) * s.cfg.nep + a;
        }

        Real molecular_nu(const CBSStateSI& s, const Int ie)
        {
            const Real rho = s.rho_e(ie);
            const Real mu = s.mu_e(ie);
            if (!(rho > 0.0) || !(mu > 0.0) || !std::isfinite(rho) || !std::isfinite(mu))
            {
                throw std::runtime_error(
                    "ReynoldsStressModel - invalid fluid density or viscosity at element "
                    + std::to_string(ie));
            }
            return mu / rho;
        }

        void element_geometry(
            const CBSStateSI& s,
            const Int ie,
            ScalarTransportElement& e)
        {
            e.volume = s.detJ(ie) / 6.0;
            e.dt = s.delte(ie);
            for (Int a = 1; a <= 4; ++a)
            {
                const Int ip = s.intma(a, ie);
                for (Int i = 1; i <= 3; ++i)
                {
                    e.grad_n[a][i] = s.dNkdx(dNkdx_index(s, ie, i, a));
                    e.velocity[a][i] = s.unkno(i, ip);
                }
            }
            ScalarTransportAssembly::completeKinematics(e);
        }

        // G_ij = du_i/dx_j, CONSTANT IN THE ELEMENT.
        void velocity_gradient(const ScalarTransportElement& e, Real g[4][4])
        {
            for (Int i = 1; i <= 3; ++i)
            {
                for (Int j = 1; j <= 3; ++j)
                {
                    g[i][j] = 0.0;
                    for (Int a = 1; a <= 4; ++a)
                    {
                        g[i][j] += e.velocity[a][i] * e.grad_n[a][j];
                    }
                }
            }
        }

        void stress_tensor(const Real r[7], Real t[4][4])
        {
            for (Int i = 1; i <= 3; ++i)
            {
                for (Int j = 1; j <= 3; ++j)
                {
                    t[i][j] = r[turbulence::rsm_index(i, j)];
                }
            }
        }

        // DEVIATORIC STRAIN S*_ij OF ONE ELEMENT, SIX COMPONENTS.
        void deviatoric_strain(const Real g[4][4], Real out[7])
        {
            const Real div_u = g[1][1] + g[2][2] + g[3][3];
            for (Int c = 1; c <= n_stress; ++c)
            {
                const Int i = comp_i[c];
                const Int j = comp_j[c];
                out[c] = 0.5 * (g[i][j] + g[j][i]) - (i == j ? div_u / 3.0 : 0.0);
            }
        }

        void element_velocity_gradient(const CBSStateSI& s, const Int ie, Real g[4][4])
        {
            for (Int i = 1; i <= 3; ++i)
            {
                for (Int j = 1; j <= 3; ++j)
                {
                    g[i][j] = 0.0;
                    for (Int a = 1; a <= 4; ++a)
                    {
                        g[i][j] += s.unkno(i, s.intma(a, ie))
                            * s.dNkdx(dNkdx_index(s, ie, j, a));
                    }
                }
            }
        }

        // LARGEST TRANSPORT DIFFUSIVITY OF THE SEVEN EQUATIONS IN ONE ELEMENT.
        // FOR THE GENERALISED FORM THE LARGEST EIGENVALUE OF THE POSITIVE
        // SEMI-DEFINITE R IS BOUNDED BY ITS TRACE 2k.
        Real transport_diffusivity(
            const CBSStateSI& s,
            const Real nu,
            const Real k,
            const Real omega,
            const turbulence::SSGLRROmegaCoefficients& b,
            const Real c_mu)
        {
            const Real nu_t = k / omega;
            const Real d_stress = s.cfg.rsm_diffusion == 0
                ? nu + b.d_sd * nu_t / c_mu
                : nu + b.d_ggd * 2.0 * k / (c_mu * omega);
            const Real d_omega = nu + b.sigma_w * nu_t;
            return std::max(d_stress, d_omega);
        }
    }

    // ================================
    // ALLOCATION
    // ================================
    void ReynoldsStressModel::allocate(CBSStateSI& s)
    {
        const Int npoin = s.cfg.npoin;
        const Int nelem = s.cfg.nelem;

        s.rsm.resize(n_stress, npoin);
        s.rsm1.resize(n_stress, npoin);
        s.rsm_omega.resize(npoin);
        s.rsm_omega1.resize(npoin);
        s.rsm_omega_wall.resize(npoin);
        s.rsm_k.resize(npoin);
        s.rsm_rhs.resize(n_fields, npoin);
        s.rsm_lhs.resize(n_fields, npoin);
        s.rsm_residual.resize(n_fields, npoin);
        s.rsm_k_e.resize(nelem);
        s.rsm_omega_e.resize(nelem);
        s.rsm_f1_e.resize(nelem);
        s.rsm_diffusivity_e.resize(nelem);
        s.rsm_strain_bar_e.resize(n_stress, nelem);

        s.rsm.fill(0.0);
        s.rsm1.fill(0.0);
        s.rsm_omega.fill(0.0);
        s.rsm_omega1.fill(0.0);
        s.rsm_omega_wall.fill(0.0);
        s.rsm_k.fill(0.0);
        s.rsm_rhs.fill(0.0);
        s.rsm_lhs.fill(0.0);
        s.rsm_residual.fill(0.0);
        s.rsm_k_e.fill(0.0);
        s.rsm_omega_e.fill(0.0);
        // F1 = 0 SELECTS THE eps SET, WHOSE DIFFUSIVITIES ARE THE LARGER, SO
        // THE FIRST TIMESTEP BOUND IS CONSERVATIVE.
        s.rsm_f1_e.fill(0.0);
        s.rsm_diffusivity_e.fill(0.0);
        s.rsm_strain_bar_e.fill(0.0);
    }

    // ================================
    // PREPARATION
    // ================================
    void ReynoldsStressModel::prepare(CBSStateSI& s)
    {
        if (s.cfg.turbulence_on < 1 || s.cfg.turbulence_model != 2)
        {
            return;
        }

        if (!s.mpi_enabled)
        {
            throw std::runtime_error(
                "ReynoldsStressModel - SSG/LRR-omega is implemented in cbs3d_parallel only");
        }

        if (s.cfg.istart > 1)
        {
            throw std::runtime_error(
                "ReynoldsStressModel - restart of an SSG/LRR-omega run is not yet "
                "implemented; start from istart = 1");
        }

        allocate(s);

        const turbulence::SSGLRROmegaConstants c;

        // SINGLE FLUID VISCOSITY FOR THE INLET omega.
        Real nu_min = 1.0e300;
        Real nu_max = 0.0;
        for (Int ie = 1; ie <= s.cfg.nelem; ++ie)
        {
            if (!is_fluid_element(s, ie))
            {
                continue;
            }
            const Real nu = molecular_nu(s, ie);
            nu_min = std::min(nu_min, nu);
            nu_max = std::max(nu_max, nu);
        }
        nu_min = allreduce(s, nu_min, false);
        nu_max = allreduce(s, nu_max, true);
        if (!(nu_max > 0.0) || nu_max > nu_min * (1.0 + 1.0e-12))
        {
            throw std::runtime_error(
                "ReynoldsStressModel - the inlet omega requires one fluid viscosity; "
                "found fluid kinematic viscosities between "
                + std::to_string(nu_min) + " and " + std::to_string(nu_max));
        }

        const Real tu_u = s.cfg.rsm_inlet_intensity * s.cfg.rsm_inlet_reference_velocity;
        s.rsm_inlet_k = std::max(1.5 * tu_u * tu_u, s.cfg.rsm_k_min);
        s.rsm_inlet_omega = std::max(
            s.rsm_inlet_k / (s.cfg.rsm_inlet_viscosity_ratio * nu_max),
            s.cfg.rsm_omega_min);

        // WALL omega = 60 nu / (beta1 d1^2), d1 THE SMALLEST WALL DISTANCE OF
        // AN OFF-WALL NODE JOINED TO THE WALL NODE BY AN ELEMENT.  THE
        // QUANTITY d1^2/nu IS MINIMISED OVER EVERY RANK (THE LARGEST omega).
        Array1D<Real> d1_over_nu(s.cfg.npoin);
        d1_over_nu.fill(1.0e300);
        for (Int ie = 1; ie <= s.cfg.nelem; ++ie)
        {
            if (!is_fluid_element(s, ie))
            {
                continue;
            }
            const Real nu = molecular_nu(s, ie);
            for (Int a = 1; a <= 4; ++a)
            {
                const Int ia = s.intma(a, ie);
                if (s.sa_wall_node(ia) == 0)
                {
                    continue;
                }
                for (Int b = 1; b <= 4; ++b)
                {
                    const Int ib = s.intma(b, ie);
                    if (s.sa_wall_node(ib) != 0)
                    {
                        continue;
                    }
                    const Real d = s.wall_distance(ib);
                    if (d > 0.0 && std::isfinite(d))
                    {
                        d1_over_nu(ia) = std::min(d1_over_nu(ia), d * d / nu);
                    }
                }
            }
        }

#ifdef CBS3D_USE_MPI
        if (parallel(s))
        {
            HaloExchange::minGhostContributionsToOwners(
                d1_over_nu, s.partition_metadata, MPI_COMM_WORLD);
            HaloExchange::broadcastOwnedToGhosts(
                d1_over_nu, s.partition_metadata, MPI_COMM_WORLD);
        }
#endif

        Int isolated_wall_node = 0;
        for (Int ip = 1; ip <= s.cfg.npoin; ++ip)
        {
            if (s.sa_wall_node(ip) == 0 || s.sa_active_node(ip) == 0)
            {
                continue;
            }
            if (!(d1_over_nu(ip) < 1.0e299))
            {
                isolated_wall_node = ip;
                break;
            }
            s.rsm_omega_wall(ip) = 60.0 / (c.beta_w * d1_over_nu(ip));
        }

        if (allreduce(s, static_cast<Real>(isolated_wall_node), true) > 0.0)
        {
            throw std::runtime_error(
                "ReynoldsStressModel - a fluid wall node has no off-wall neighbour, so "
                "omega_wall = 60 nu/(beta1 d1^2) is undefined; refine the mesh there");
        }

        // FRESH START: THE INLET STATE EVERYWHERE, THEN THE STRONG VALUES.
        for (Int ip = 1; ip <= s.cfg.npoin; ++ip)
        {
            for (Int comp = 1; comp <= 3; ++comp)
            {
                s.rsm(comp, ip) = (2.0 / 3.0) * s.rsm_inlet_k;
            }
            for (Int comp = 4; comp <= n_stress; ++comp)
            {
                s.rsm(comp, ip) = 0.0;
            }
            s.rsm_omega(ip) = s.rsm_inlet_omega;
        }

        applyBoundaryValues(s);

        s.rsm1 = s.rsm;
        s.rsm_omega1 = s.rsm_omega;

        // RELAXED STRAIN STARTS FROM THE INITIAL VELOCITY FIELD.
        for (Int ie = 1; ie <= s.cfg.nelem; ++ie)
        {
            if (!is_fluid_element(s, ie))
            {
                continue;
            }
            Real g[4][4] = {};
            element_velocity_gradient(s, ie, g);
            Real strain[7] = {};
            deviatoric_strain(g, strain);
            for (Int comp = 1; comp <= n_stress; ++comp)
            {
                s.rsm_strain_bar_e(comp, ie) = strain[comp];
            }
        }

        updateEddyViscosity(s);

        if (s.mpi_rank == 0)
        {
            std::cout
                << "  SSG/LRR-omega Reynolds-stress model\n"
                << "    diffusion                " << (s.cfg.rsm_diffusion == 0 ? "simple gradient" : "generalised gradient") << "\n"
                << "    momentum split           " << (s.cfg.rsm_momentum_split == 0 ? "timestep only" : "relaxed Boussinesq") << "\n"
                << "    inlet k / omega          " << s.rsm_inlet_k << " / " << s.rsm_inlet_omega << "\n"
                << "    k_min / omega_min        " << s.cfg.rsm_k_min << " / " << s.cfg.rsm_omega_min << "\n"
                << "    realizability            " << (s.cfg.rsm_realizability == 1 ? "components + eigenvalue projection" : "components") << "\n";
        }
    }

    // ================================
    // STRONG VALUES
    // ================================
    void ReynoldsStressModel::applyBoundaryValues(CBSStateSI& s)
    {
        const Real k_in = s.rsm_inlet_k;

        for (Int ip = 1; ip <= s.cfg.npoin; ++ip)
        {
            if (s.sa_active_node(ip) == 0)
            {
                for (Int comp = 1; comp <= n_stress; ++comp)
                {
                    s.rsm(comp, ip) = 0.0;
                }
                s.rsm_omega(ip) = s.cfg.rsm_omega_min;
                continue;
            }

            // THE WALL CONDITION TAKES PRECEDENCE OVER THE INLET CONDITION AT
            // THE NODES WHERE THE INLET MEETS A WALL.
            if (s.sa_wall_node(ip) != 0)
            {
                for (Int comp = 1; comp <= n_stress; ++comp)
                {
                    s.rsm(comp, ip) = 0.0;
                }
                s.rsm_omega(ip) = s.rsm_omega_wall(ip);
                continue;
            }

            if (s.sa_inlet_node(ip) != 0)
            {
                for (Int comp = 1; comp <= 3; ++comp)
                {
                    s.rsm(comp, ip) = (2.0 / 3.0) * k_in;
                }
                for (Int comp = 4; comp <= n_stress; ++comp)
                {
                    s.rsm(comp, ip) = 0.0;
                }
                s.rsm_omega(ip) = s.rsm_inlet_omega;
            }
        }
    }

    // ================================
    // ELEMENT ASSEMBLY
    // ================================
    void ReynoldsStressModel::assembleTransportRhs(CBSStateSI& s)
    {
        s.rsm_rhs.fill(0.0);
        s.rsm_lhs.fill(0.0);

        const turbulence::SSGLRROmegaConstants c;
        const Real c_mu = c.c_mu;
        const Real k_min = s.cfg.rsm_k_min;
        const Real omega_min = s.cfg.rsm_omega_min;
        int bad_element = 0;

        for (Int colour = 0; colour < s.ncolor; ++colour)
        {
            const Int cbeg = s.color_ptr[static_cast<Size>(colour)];
            const Int cend = s.color_ptr[static_cast<Size>(colour) + 1];

#ifdef CBS3D_USE_OPENMP
#pragma omp parallel for schedule(static)
#endif
            for (Int kk = cbeg; kk < cend; ++kk)
            {
                const Int ie = s.color_elem[static_cast<Size>(kk)];
                if (!is_fluid_element(s, ie))
                {
                    continue;
                }

                if (!(s.detJ(ie) > 0.0) || !(s.delte(ie) > 0.0) ||
                    !std::isfinite(s.detJ(ie)) || !std::isfinite(s.delte(ie)))
                {
#ifdef CBS3D_USE_OPENMP
#pragma omp atomic write
#endif
                    bad_element = 1;
                    continue;
                }

                ScalarTransportElement e;
                element_geometry(s, ie, e);
                const Real nodal_volume = 0.25 * e.volume;
                const Real nu = s.mu_e(ie) / s.rho_e(ie);

                // NODAL FIELDS AT THE OLD LEVEL AND ELEMENT MEANS.
                Real q[8][5] = {};
                Real mean[8] = {};
                Real d_mean = 0.0;
                Real k_node[5] = {};
                for (Int a = 1; a <= 4; ++a)
                {
                    const Int ip = s.intma(a, ie);
                    for (Int comp = 1; comp <= n_stress; ++comp)
                    {
                        q[comp][a] = s.rsm1(comp, ip);
                        mean[comp] += 0.25 * q[comp][a];
                    }
                    q[omega_row][a] = s.rsm_omega1(ip);
                    mean[omega_row] += 0.25 * q[omega_row][a];
                    k_node[a] = 0.5 * (q[1][a] + q[2][a] + q[3][a]);
                    d_mean += 0.25 * s.wall_distance(ip);
                }

                const Real k_raw = 0.5 * (mean[1] + mean[2] + mean[3]);
                const Real k = std::max(k_raw, k_min);
                const Real omega = std::max(mean[omega_row], omega_min);
                const Real d = std::max(d_mean, s.cfg.sa_min_wall_distance);
                const Real nu_t = k / omega;

                Real grad_k[4] = {};
                Real grad_w[4] = {};
                ScalarTransportAssembly::gradient(e, k_node, grad_k);
                ScalarTransportAssembly::gradient(e, q[omega_row], grad_w);
                const Real grad_kw =
                    grad_k[1] * grad_w[1] + grad_k[2] * grad_w[2] + grad_k[3] * grad_w[3];

                const Real f1 = turbulence::blendingF1(k, omega, d, nu, grad_kw, c);
                const turbulence::SSGLRROmegaCoefficients b =
                    turbulence::blendedCoefficients(f1, c);

                Real g[4][4] = {};
                velocity_gradient(e, g);

                Real r_mean[4][4] = {};
                stress_tensor(mean, r_mean);

                Real p_mean[4][4] = {};
                turbulence::production(r_mean, g, p_mean);
                const Real p_kk = p_mean[1][1] + p_mean[2][2] + p_mean[3][3];

                // PRESSURE-STRAIN AND DISSIPATION FROM THE ELEMENT MEANS.  AN
                // ELEMENT WHOSE MEAN k IS BELOW k_min (FOR EXAMPLE A CORNER
                // TETRAHEDRON WITH ALL NODES ON WALLS) HAS NO DEFINED
                // ANISOTROPY; THE NONLINEAR SINK/REDISTRIBUTION IS THEN OMITTED
                // THERE AND ONLY TRANSPORT AND PRODUCTION REMAIN.
                Real pi[4][4] = {};
                Real eps = 0.0;
                if (k_raw >= k_min)
                {
                    turbulence::pressureStrain(r_mean, g, omega, c_mu, b, pi);
                    eps = c_mu * k * omega;
                }

                // DIFFUSIVITY TENSORS.
                Real k_stress[4][4] = {};
                Real k_omega[4][4] = {};
                for (Int i = 1; i <= 3; ++i)
                {
                    for (Int j = 1; j <= 3; ++j)
                    {
                        const Real delta = i == j ? 1.0 : 0.0;
                        k_stress[i][j] = s.cfg.rsm_diffusion == 0
                            ? delta * (nu + b.d_sd * nu_t / c_mu)
                            : delta * nu + b.d_ggd * r_mean[i][j] / (c_mu * omega);
                        k_omega[i][j] = delta * (nu + b.sigma_w * nu_t);
                    }
                }

                Real local_rhs[8][5] = {};
                Real local_lhs[8][5] = {};

                // SIX STRESS EQUATIONS.
                for (Int comp = 1; comp <= n_stress; ++comp)
                {
                    const Int i = comp_i[comp];
                    const Int j = comp_j[comp];
                    const bool diagonal = i == j;

                    Real transport[5] = {};
                    ScalarTransportAssembly::residual(e, q[comp], k_stress, transport);

                    // NODAL PRODUCTION: P_ij IS LINEAR IN R, SO THE CONSISTENT
                    // LOAD OF ITS NODAL VALUES IS EXACT.
                    Real p_node[5] = {};
                    for (Int a = 1; a <= 4; ++a)
                    {
                        Real r_node[4][4] = {};
                        Real column[7] = {};
                        for (Int m = 1; m <= n_stress; ++m)
                        {
                            column[m] = q[m][a];
                        }
                        stress_tensor(column, r_node);
                        Real value = 0.0;
                        for (Int m = 1; m <= 3; ++m)
                        {
                            value -= r_node[i][m] * g[j][m] + r_node[j][m] * g[i][m];
                        }
                        p_node[a] = value;
                    }

                    const Real source =
                        pi[i][j] - (diagonal ? (2.0 / 3.0) * eps : 0.0);
                    const Real implicit = k_raw >= k_min
                        ? turbulence::stressImplicitCoefficient(k, omega, p_kk, c_mu, b, diagonal)
                        : 0.0;

                    for (Int a = 1; a <= 4; ++a)
                    {
                        local_rhs[comp][a] =
                            transport[a]
                            + liu_nithiarasu::consistent_linear_load(e.volume, p_node, a)
                            + nodal_volume * source;
                        local_lhs[comp][a] = nodal_volume * implicit;
                    }
                }

                // omega EQUATION.
                {
                    Real transport[5] = {};
                    ScalarTransportAssembly::residual(e, q[omega_row], k_omega, transport);

                    const Real source =
                        b.alpha * (omega / k) * 0.5 * p_kk
                        - b.beta * omega * omega
                        + b.sigma_d * std::max(grad_kw, 0.0) / omega;
                    const Real implicit = 2.0 * b.beta * omega;

                    for (Int a = 1; a <= 4; ++a)
                    {
                        local_rhs[omega_row][a] = transport[a] + nodal_volume * source;
                        local_lhs[omega_row][a] = nodal_volume * implicit;
                    }
                }

                for (Int a = 1; a <= 4; ++a)
                {
                    const Int ip = s.intma(a, ie);
                    for (Int row = 1; row <= n_fields; ++row)
                    {
                        s.rsm_rhs(row, ip) += local_rhs[row][a];
                        s.rsm_lhs(row, ip) += local_lhs[row][a];
                    }
                }

                s.rsm_f1_e(ie) = f1;
            }
        }

        if (bad_element != 0)
        {
            throw std::runtime_error(
                "ReynoldsStressModel::assembleTransportRhs - invalid detJ or element timestep");
        }
    }

    // ================================
    // NODAL UPDATE AND REALIZABILITY
    // ================================
    void ReynoldsStressModel::updateFields(CBSStateSI& s)
    {
        long long clips[4] = { 0, 0, 0, 0 };
        Int failed_node = 0;
        Int failed_row = 0;

        const bool have_owned = !s.owned_nodes.empty();
        const Int count = have_owned
            ? static_cast<Int>(s.owned_nodes.size())
            : s.cfg.npoin;
        const bool project = s.cfg.rsm_realizability == 1;

        for (Int index = 0; index < count; ++index)
        {
            const Int ip = have_owned
                ? s.owned_nodes[static_cast<Size>(index)]
                : index + 1;

            for (Int row = 1; row <= n_fields; ++row)
            {
                s.rsm_residual(row, ip) = 0.0;
            }

            if (s.sa_active_node(ip) == 0 || s.sa_wall_node(ip) != 0 ||
                s.sa_inlet_node(ip) != 0)
            {
                continue;
            }

            const Real m = s.elcoe2(ip);
            if (!(m > 0.0) || !std::isfinite(m))
            {
                continue;
            }

            Real r[7] = {};
            for (Int comp = 1; comp <= n_stress; ++comp)
            {
                const Real old_value = s.rsm1(comp, ip);
                r[comp] = old_value
                    + m * s.rsm_rhs(comp, ip) / (1.0 + m * s.rsm_lhs(comp, ip));
                if (!std::isfinite(r[comp]) && failed_node == 0)
                {
                    failed_node = ip;
                    failed_row = comp;
                }
            }

            Real omega = s.rsm_omega1(ip)
                + m * s.rsm_rhs(omega_row, ip) / (1.0 + m * s.rsm_lhs(omega_row, ip));
            if (!std::isfinite(omega) && failed_node == 0)
            {
                failed_node = ip;
                failed_row = omega_row;
            }

            if (failed_node != 0)
            {
                break;
            }

            if (omega < s.cfg.rsm_omega_min)
            {
                omega = s.cfg.rsm_omega_min;
                ++clips[3];
            }

            Int local_clips[3] = { 0, 0, 0 };
            turbulence::realize(r, project, local_clips);
            clips[0] += local_clips[0];
            clips[1] += local_clips[1];
            clips[2] += local_clips[2];

            for (Int comp = 1; comp <= n_stress; ++comp)
            {
                s.rsm(comp, ip) = r[comp];
                s.rsm_residual(comp, ip) = r[comp] - s.rsm1(comp, ip);
            }
            s.rsm_omega(ip) = omega;
            s.rsm_residual(omega_row, ip) = omega - s.rsm_omega1(ip);
        }

        if (failed_node != 0)
        {
            std::ostringstream text;
            text.setf(std::ios::scientific);
            text.precision(8);
            text << "ReynoldsStressModel - non-finite update"
                 << "\n  rank           " << s.mpi_rank
                 << "\n  node           " << failed_node
                 << "\n  equation row   " << failed_row << " (1-6 R_ij, 7 omega)"
                 << "\n  xyz            " << s.coord(1, failed_node) << " "
                 << s.coord(2, failed_node) << " " << s.coord(3, failed_node)
                 << "\n  wall distance  " << s.wall_distance(failed_node)
                 << "\n  rhs            " << s.rsm_rhs(failed_row, failed_node)
                 << "\n  implicit       " << s.rsm_lhs(failed_row, failed_node)
                 << "\n  dt/M           " << s.elcoe2(failed_node);
            throw std::runtime_error(text.str());
        }

#ifdef CBS3D_USE_MPI
        if (parallel(s))
        {
            long long global[4] = { 0, 0, 0, 0 };
            if (MPI_Allreduce(clips, global, 4, MPI_LONG_LONG, MPI_SUM, MPI_COMM_WORLD)
                != MPI_SUCCESS)
            {
                throw std::runtime_error("ReynoldsStressModel - clip-count reduction failed");
            }
            for (Int i = 0; i < 4; ++i)
            {
                clips[i] = global[i];
            }
        }
#endif
        for (Int i = 0; i < 4; ++i)
        {
            s.rsm_clips[i] = clips[i];
        }
    }

    // ================================
    // ONE TRANSPORT STEP
    // ================================
    void ReynoldsStressModel::advance(
        CBSStateSI& s,
        const DistributedSymmetryProjector* symmetry)
    {
        if (s.cfg.turbulence_on < 1 || s.cfg.turbulence_model != 2)
        {
            return;
        }

        s.rsm1 = s.rsm;
        s.rsm_omega1 = s.rsm_omega;

        assembleTransportRhs(s);

#ifdef CBS3D_USE_MPI
        if (parallel(s))
        {
            HaloExchange::sumGhostContributionsToOwners(
                s.rsm_rhs, s.partition_metadata, MPI_COMM_WORLD);
            HaloExchange::sumGhostContributionsToOwners(
                s.rsm_lhs, s.partition_metadata, MPI_COMM_WORLD);
        }
#endif

        updateFields(s);
        applyBoundaryValues(s);

        if (symmetry != nullptr)
        {
            symmetry->applyTensorOwned(s, s.rsm, 1);
        }

#ifdef CBS3D_USE_MPI
        if (parallel(s))
        {
            HaloExchange::broadcastOwnedToGhosts(
                s.rsm, s.partition_metadata, MPI_COMM_WORLD);
            HaloExchange::broadcastOwnedToGhosts(
                s.rsm_omega, s.partition_metadata, MPI_COMM_WORLD);
            HaloExchange::broadcastOwnedToGhosts(
                s.rsm_residual, s.partition_metadata, MPI_COMM_WORLD);
        }
#endif

        updateEddyViscosity(s);
    }

    // ================================
    // EDDY VISCOSITY AND EFFECTIVE PROPERTIES
    // ================================
    void ReynoldsStressModel::updateEddyViscosity(CBSStateSI& s)
    {
        const turbulence::SSGLRROmegaConstants c;
        const Real theta = s.cfg.rsm_split_theta;

        s.nu_t.fill(0.0);
        s.mu_t.fill(0.0);
        s.sa_nodal_weight.fill(0.0);

        for (Int ie = 1; ie <= s.cfg.nelem; ++ie)
        {
            s.nu_tilde_e(ie) = 0.0;
            s.nu_t_e(ie) = 0.0;
            s.mu_t_e(ie) = 0.0;
            s.mu_eff_e(ie) = s.mu_e(ie);
            s.k_eff_e(ie) = s.k_e(ie);

            if (!is_fluid_element(s, ie))
            {
                continue;
            }

            Real k = 0.0;
            Real omega = 0.0;
            for (Int a = 1; a <= 4; ++a)
            {
                const Int ip = s.intma(a, ie);
                k += 0.125 * (s.rsm(1, ip) + s.rsm(2, ip) + s.rsm(3, ip));
                omega += 0.25 * s.rsm_omega(ip);
            }
            k = std::max(k, 0.0);
            omega = std::max(omega, s.cfg.rsm_omega_min);

            const Real nu = molecular_nu(s, ie);
            const Real nu_t = k / omega;
            const Real mu_t = s.rho_e(ie) * nu_t;

            s.rsm_k_e(ie) = k;
            s.rsm_omega_e(ie) = omega;
            s.nu_t_e(ie) = nu_t;
            s.mu_t_e(ie) = mu_t;
            s.mu_eff_e(ie) = s.mu_e(ie) + mu_t;

            if (s.cfg.turbulent_thermal_diffusivity_on > 0)
            {
                s.k_eff_e(ie) = s.k_e(ie) + s.rho_cp_e(ie) * nu_t / s.cfg.sa_prandtl_t;
            }

            const turbulence::SSGLRROmegaCoefficients b =
                turbulence::blendedCoefficients(s.rsm_f1_e(ie), c);
            s.rsm_diffusivity_e(ie) = transport_diffusivity(
                s, nu, std::max(k, s.cfg.rsm_k_min), omega, b, c.c_mu);

            if (s.cfg.rsm_momentum_split == 1)
            {
                Real g[4][4] = {};
                element_velocity_gradient(s, ie, g);
                Real strain[7] = {};
                deviatoric_strain(g, strain);
                for (Int comp = 1; comp <= n_stress; ++comp)
                {
                    s.rsm_strain_bar_e(comp, ie) +=
                        theta * (strain[comp] - s.rsm_strain_bar_e(comp, ie));
                }
            }

            const Real volume = s.detJ(ie) / 6.0;
            for (Int a = 1; a <= 4; ++a)
            {
                const Int ip = s.intma(a, ie);
                s.nu_t(ip) += volume * nu_t;
                s.mu_t(ip) += volume * mu_t;
                s.sa_nodal_weight(ip) += volume;
            }
        }

#ifdef CBS3D_USE_MPI
        if (parallel(s))
        {
            HaloExchange::sumGhostContributionsToOwners(
                s.nu_t, s.partition_metadata, MPI_COMM_WORLD);
            HaloExchange::sumGhostContributionsToOwners(
                s.mu_t, s.partition_metadata, MPI_COMM_WORLD);
            HaloExchange::sumGhostContributionsToOwners(
                s.sa_nodal_weight, s.partition_metadata, MPI_COMM_WORLD);
        }
#endif

        for (Int ip = 1; ip <= s.cfg.npoin; ++ip)
        {
            const Real weight = s.sa_nodal_weight(ip);
            if (weight > 0.0)
            {
                s.nu_t(ip) /= weight;
                s.mu_t(ip) /= weight;
            }
            else
            {
                s.nu_t(ip) = 0.0;
                s.mu_t(ip) = 0.0;
            }
            s.rsm_k(ip) = 0.5 * (s.rsm(1, ip) + s.rsm(2, ip) + s.rsm(3, ip));
        }

#ifdef CBS3D_USE_MPI
        if (parallel(s))
        {
            HaloExchange::broadcastOwnedToGhosts(
                s.nu_t, s.partition_metadata, MPI_COMM_WORLD);
            HaloExchange::broadcastOwnedToGhosts(
                s.mu_t, s.partition_metadata, MPI_COMM_WORLD);
        }
#endif
    }

    // ================================
    // CONVERGENCE MONITORS
    // ================================
    Real ReynoldsStressModel::residual(const CBSStateSI& s)
    {
        if (s.cfg.turbulence_on < 1 || s.cfg.turbulence_model != 2)
        {
            return 0.0;
        }

        Real sums[2] = { 0.0, 0.0 };
        const bool have_owned = !s.owned_nodes.empty();
        const Int count = have_owned ? static_cast<Int>(s.owned_nodes.size()) : s.cfg.npoin;
        for (Int index = 0; index < count; ++index)
        {
            const Int ip = have_owned ? s.owned_nodes[static_cast<Size>(index)] : index + 1;
            if (s.sa_active_node(ip) == 0)
            {
                continue;
            }
            for (Int comp = 1; comp <= n_stress; ++comp)
            {
                sums[0] += s.rsm_residual(comp, ip) * s.rsm_residual(comp, ip);
                sums[1] += s.rsm(comp, ip) * s.rsm(comp, ip);
            }
        }

#ifdef CBS3D_USE_MPI
        if (parallel(s))
        {
            Real global[2] = { 0.0, 0.0 };
            MPI_Allreduce(sums, global, 2, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
            sums[0] = global[0];
            sums[1] = global[1];
        }
#endif

        const Real denominator = std::sqrt(sums[1]);
        if (!(denominator > 1.0e-30) || !std::isfinite(denominator))
        {
            return 0.0;
        }
        return std::sqrt(sums[0]) / denominator;
    }

    ReynoldsStressModel::Diagnostics ReynoldsStressModel::diagnostics(const CBSStateSI& s)
    {
        Diagnostics d;
        if (s.cfg.turbulence_on < 1 || s.cfg.turbulence_model != 2)
        {
            return d;
        }

        Real k_min = 1.0e300;
        Real k_max = -1.0e300;
        Real w_min = 1.0e300;
        Real w_max = -1.0e300;
        Real nu_t_max = 0.0;

        const bool have_owned = !s.owned_nodes.empty();
        const Int count = have_owned ? static_cast<Int>(s.owned_nodes.size()) : s.cfg.npoin;
        for (Int index = 0; index < count; ++index)
        {
            const Int ip = have_owned ? s.owned_nodes[static_cast<Size>(index)] : index + 1;
            if (s.sa_active_node(ip) == 0)
            {
                continue;
            }
            k_min = std::min(k_min, s.rsm_k(ip));
            k_max = std::max(k_max, s.rsm_k(ip));
            w_min = std::min(w_min, s.rsm_omega(ip));
            w_max = std::max(w_max, s.rsm_omega(ip));
            nu_t_max = std::max(nu_t_max, s.nu_t(ip));
        }

        d.k_min = allreduce(s, k_min, false);
        d.k_max = allreduce(s, k_max, true);
        d.omega_min = allreduce(s, w_min, false);
        d.omega_max = allreduce(s, w_max, true);
        d.nu_t_max = allreduce(s, nu_t_max, true);
        d.residual = residual(s);
        return d;
    }
}
