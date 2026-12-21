#pragma once

// ================================
// CBS3D
// DALY-HARLOW GENERALISED GRADIENT DIFFUSION HYPOTHESIS (GGDH).
// R_ij = +<u_i' u_j'>, eps = C_mu k omega.
// <u_i' T'> = -C_theta R_ij/(C_mu omega) dT/dx_j.
// K_ij = lambda delta_ij + rho cp C_theta R_ij/(C_mu omega).
// ELEMENT CONSTANT COEFFICIENT EVALUATED AT THE P1 TET CENTROID.
// ================================

#include "cbs/core/CBSStateSI.hpp"
#include "cbs/turbulence/SSGLRROmega.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <stdexcept>

namespace cbs::turbulence
{
    using ThermalTensor = std::array<std::array<Real, 3>, 3>;

    inline ThermalTensor thermalConductivity(const CBSStateSI& s, const Int ie)
    {
        const bool turbulent = is_fluid_element(s, ie) &&
            s.cfg.turbulence_on > 0 && s.cfg.turbulent_thermal_diffusivity_on > 0;
        const bool ggdh = turbulent && s.cfg.turbulence_model == 2 &&
            s.cfg.rsm_heat_flux_model == 1;
        const Real lambda = ggdh || !turbulent ? s.k_e(ie) : s.k_eff_e(ie);
        if (!(lambda > 0.0) || !std::isfinite(lambda))
            throw std::runtime_error("RSMHeatFlux - invalid conductivity");

        ThermalTensor K{};
        for (Int i = 0; i < 3; ++i) K[i][i] = lambda;
        if (!ggdh) return K;

        ThermalTensor R{};
        Real omega = 0.0;
        for (Int a = 1; a <= 4; ++a)
        {
            const Int ip = s.intma(a, ie);
            omega += 0.25 * s.rsm_omega(ip);
            for (Int i = 0; i < 3; ++i)
                for (Int j = 0; j < 3; ++j)
                    R[i][j] += 0.25 * s.rsm(rsm_index(i + 1, j + 1), ip);
        }
        if (!(omega > 0.0) || !std::isfinite(omega) ||
            !(s.rho_cp_e(ie) > 0.0) || !std::isfinite(s.rho_cp_e(ie)) ||
            !(s.cfg.rsm_heat_flux_c_theta > 0.0) || !std::isfinite(s.cfg.rsm_heat_flux_c_theta))
            throw std::runtime_error("RSMHeatFlux - invalid omega, rho cp or C_theta");

        // A PSD REYNOLDS TENSOR MAKES THE DIFFUSIVITY PSD. CHECK PRINCIPAL
        // MINORS IN NORMALISED UNITS; DO NOT SILENTLY REPAIR INVALID STRESSES.
        Real scale = 0.0;
        for (const auto& row : R)
            for (Real v : row)
            {
                if (!std::isfinite(v)) throw std::runtime_error("RSMHeatFlux - nonfinite stress");
                scale = std::max(scale, std::abs(v));
            }
        if (scale > 0.0)
        {
            ThermalTensor N = R;
            for (auto& row : N) for (Real& v : row) v /= scale;
            constexpr Real tol = 1.0e-12;
            const Real det = N[0][0]*(N[1][1]*N[2][2]-N[1][2]*N[2][1])
                - N[0][1]*(N[1][0]*N[2][2]-N[1][2]*N[2][0])
                + N[0][2]*(N[1][0]*N[2][1]-N[1][1]*N[2][0]);
            bool psd = det >= -tol;
            for (Int i = 0; i < 3; ++i)
            {
                psd = psd && N[i][i] >= -tol;
                for (Int j = i + 1; j < 3; ++j)
                    psd = psd && N[i][i]*N[j][j] - N[i][j]*N[j][i] >= -tol;
            }
            if (!psd) throw std::runtime_error("RSMHeatFlux - non-realizable Reynolds tensor");
        }

        const SSGLRROmegaConstants constants;
        const Real factor = s.rho_cp_e(ie)*s.cfg.rsm_heat_flux_c_theta/(constants.c_mu*omega);
        for (Int i = 0; i < 3; ++i)
            for (Int j = 0; j < 3; ++j)
            {
                K[i][j] += factor*R[i][j];
                if (!std::isfinite(K[i][j]))
                    throw std::runtime_error("RSMHeatFlux - nonfinite tensor conductivity");
            }
        return K;
    }

    // INDUCED INFINITY NORM BOUNDS THE MAXIMUM EIGENVALUE OF SYMMETRIC K.
    // USE IN EXISTING EXPLICIT DIFFUSIVE TIMESTEP ESTIMATE (NOT A CFL PROOF).
    inline Real conductivityBound(const ThermalTensor& K)
    {
        Real bound = 0.0;
        for (const auto& row : K)
        {
            Real sum = 0.0;
            for (Real v : row) sum += std::abs(v);
            bound = std::max(bound, sum);
        }
        return bound;
    }
}
