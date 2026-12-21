// ================================
// CBS3D
//
// PRODUCTION VALIDATION FOR THE SOLID VOLUMETRIC-SOURCE INPUT CONTRACT.
// ================================

#include "cbs/assembly/EnergyAssembly.hpp"
#include "cbs/core/CBSStateSI.hpp"
#include "cbs/turbulence/RSMHeatFlux.hpp"

#include <array>
#include <cmath>
#include <iostream>
#include <stdexcept>
#include <string>

namespace
{
    using cbs::CBSStateSI;
    using cbs::Int;
    using cbs::Real;

    constexpr Real tolerance = 1.0e-12;

    Int gradient_index(const Int dim, const Int local_node)
    {
        return (dim - 1) * 4 + local_node;
    }

    CBSStateSI make_reference_tetrahedron(const Int material_id)
    {
        CBSStateSI s;
        s.set_problem_sizes(1, 4, 0, 0);

        s.cfg.temp_calc = 1;
        s.cfg.source_solid = 0.0;
        s.cfg.heat_flux_bc = 0.0;
        s.cfg.turbulence_on = 0;
        s.cfg.turbulent_thermal_diffusivity_on = 0;

        for (Int a = 1; a <= 4; ++a)
        {
            s.intma(a, 1) = a;
        }

        const std::array<Real, 4> dNdx = {-1.0, 1.0, 0.0, 0.0};
        const std::array<Real, 4> dNdy = {-1.0, 0.0, 1.0, 0.0};
        const std::array<Real, 4> dNdz = {-1.0, 0.0, 0.0, 1.0};

        for (Int a = 1; a <= 4; ++a)
        {
            s.dNkdx(gradient_index(1, a)) = dNdx[static_cast<std::size_t>(a - 1)];
            s.dNkdx(gradient_index(2, a)) = dNdy[static_cast<std::size_t>(a - 1)];
            s.dNkdx(gradient_index(3, a)) = dNdz[static_cast<std::size_t>(a - 1)];
        }

        s.detJ(1) = 1.0;
        s.delte(1) = 1.0e-2;
        s.mat_elem(1) = material_id;

        s.rho_e(1) = 1.0;
        s.cp_e(1) = 1.0;
        s.rho_cp_e(1) = 1.0;
        s.k_e(1) = 1.0;
        s.k_eff_e(1) = 1.0;
        s.Qvol_e(1) = 0.0;

        s.temperature.fill(300.0);
        s.temperature1.fill(300.0);
        s.unkno.fill(0.0);
        s.rhs1.fill(0.0);

        return s;
    }

    bool test_ggdh()
    {
        CBSStateSI s = make_reference_tetrahedron(0);
        s.cfg.turbulence_on = 1;
        s.cfg.turbulence_model = 2;
        s.cfg.turbulent_thermal_diffusivity_on = 1;
        s.cfg.rsm_heat_flux_model = 1;
        s.cfg.rsm_heat_flux_c_theta = 0.3;
        s.rsm.resize(6, 4);
        s.rsm_omega.resize(4);
        s.rsm_omega.fill(10.0);
        // R = [2,0.5,0; 0.5,1,0; 0,0,3]; factor = 1/3.
        for (Int a=1; a<=4; ++a)
        {
            s.rsm(1,a)=2.0; s.rsm(2,a)=1.0; s.rsm(3,a)=3.0;
            s.rsm(4,a)=0.5; s.rsm(5,a)=0.0; s.rsm(6,a)=0.0;
        }
        const auto K = cbs::turbulence::thermalConductivity(s,1);
        bool pass = std::abs(K[0][0]-5.0/3.0)<tolerance &&
                    std::abs(K[1][1]-4.0/3.0)<tolerance &&
                    std::abs(K[2][2]-2.0)<tolerance &&
                    std::abs(K[0][1]-1.0/6.0)<tolerance &&
                    K[0][1]==K[1][0] &&
                    cbs::turbulence::conductivityBound(K)>=2.0-tolerance;

        // T=300+x, gradT=(1,0,0): nonzero cross-stream heat flux, y.
        s.temperature1(2)=301.0;
        cbs::EnergyAssembly::assembleStep4Rhs(s);
        pass = pass && std::abs(s.rhs1(2)+5.0/18.0)<tolerance &&
                       std::abs(s.rhs1(3)+1.0/36.0)<tolerance &&
                       std::abs(s.rhs1(4))<tolerance;
        Real M[5][5] = {};
        cbs::EnergyAssembly::elementOperator(s,1,M);
        Real sum_rhs=0.0;
        for (Int a=1; a<=4; ++a)
        {
            Real row=0.0, col=0.0, rhs=0.0;
            for (Int b=1; b<=4; ++b)
            {
                row+=M[a][b]; col+=M[b][a];
                rhs+=M[a][b]*(s.temperature1(b)-300.0);
                pass=pass && std::abs(M[a][b]-M[b][a])<tolerance;
            }
            sum_rhs+=s.rhs1(a);
            pass=pass && std::abs(row)<tolerance && std::abs(col)<tolerance &&
                std::abs(rhs-s.rhs1(a))<tolerance;
        }
        pass=pass && std::abs(sum_rhs)<tolerance;
        // Isotropic R reduces exactly to SGDH when C_theta = 3*C_mu/(2*Pr_t).
        s.cfg.rsm_heat_flux_c_theta=1.5*0.09/0.9;
        for (Int a=1; a<=4; ++a)
        {
            s.rsm(1,a)=2.0; s.rsm(2,a)=2.0; s.rsm(3,a)=2.0; s.rsm(4,a)=0.0;
        }
        const auto isotropic=cbs::turbulence::thermalConductivity(s,1);
        pass=pass && std::abs(isotropic[0][0]-(1+3.0/10.0/0.9))<tolerance &&
                    isotropic[0][1]==0.0;
        // Legacy scalar path and solid isolation.
        s.cfg.rsm_heat_flux_model=0; s.k_eff_e(1)=7.0;
        const auto legacy=cbs::turbulence::thermalConductivity(s,1);
        pass=pass && legacy[0][0]==7.0 && legacy[0][1]==0.0;
        s.cfg.rsm_heat_flux_model=1; s.mat_elem(1)=1;
        const auto solid=cbs::turbulence::thermalConductivity(s,1);
        pass=pass && solid[0][0]==1.0 && solid[0][1]==0.0;
        s.mat_elem(1)=0; s.rsm_omega.fill(0.0);
        bool bad_omega=false, bad_R=false;
        try { (void)cbs::turbulence::thermalConductivity(s,1); }
        catch(const std::runtime_error&) { bad_omega=true; }
        s.rsm_omega.fill(10.0);
        for (Int a=1; a<=4; ++a) s.rsm(4,a)=3.0;
        try { (void)cbs::turbulence::thermalConductivity(s,1); }
        catch(const std::runtime_error&) { bad_R=true; }
        pass=pass && bad_omega && bad_R;
        std::cout<<"GGDH analytic flux, residual/matrix, conservation, isotropic limit, solid, rejection: "
                 <<(pass?"PASS":"FAIL")<<"\n";
        return pass;
    }

    bool check_rhs(
        const std::string& name,
        CBSStateSI& s,
        const Real expected)
    {
        cbs::EnergyAssembly::assembleStep4Rhs(s);

        bool passed = true;

        for (Int a = 1; a <= 4; ++a)
        {
            passed = passed &&
                std::abs(s.rhs1(a) - expected) <= tolerance;
        }

        std::cout << name << ": " << (passed ? "PASS" : "FAIL") << "\n";
        return passed;
    }

    bool test_par_source_on_solid()
    {
        CBSStateSI s = make_reference_tetrahedron(1);
        s.cfg.source_solid = 24.0;

        // detJ=1 => V=1/6 AND Q*V/4 = Q*detJ/24 = 1.
        return check_rhs(".par source_solid on solid", s, 1.0);
    }

    bool test_matprop_fallback_on_solid()
    {
        CBSStateSI s = make_reference_tetrahedron(1);
        s.Qvol_e(1) = 24.0;

        return check_rhs(".matprop Qvol fallback on solid", s, 1.0);
    }

    bool test_par_source_not_applied_to_fluid()
    {
        CBSStateSI s = make_reference_tetrahedron(0);
        s.cfg.source_solid = 24.0;

        return check_rhs(".par source_solid ignored by fluid", s, 0.0);
    }

    bool test_double_specification_rejected()
    {
        CBSStateSI s = make_reference_tetrahedron(1);
        s.cfg.source_solid = 24.0;
        s.Qvol_e(1) = 12.0;

        try
        {
            cbs::EnergyAssembly::assembleStep4Rhs(s);
        }
        catch (const std::runtime_error& error)
        {
            const std::string message = error.what();
            const bool passed =
                message.find("specified in both .par source_solid and .matprop Qvol")
                != std::string::npos;

            std::cout
                << "double source specification rejected: "
                << (passed ? "PASS" : "FAIL") << "\n";

            return passed;
        }

        std::cout << "double source specification rejected: FAIL\n";
        return false;
    }
}

int main()
{
    int failures = 0;

    failures += test_ggdh() ? 0 : 1;
    failures += test_par_source_on_solid() ? 0 : 1;
    failures += test_matprop_fallback_on_solid() ? 0 : 1;
    failures += test_par_source_not_applied_to_fluid() ? 0 : 1;
    failures += test_double_specification_rejected() ? 0 : 1;

    if (failures == 0)
    {
        std::cout << "SOLID VOLUMETRIC SOURCE VALIDATION: ALL TESTS PASSED\n";
        return 0;
    }

    std::cout
        << "SOLID VOLUMETRIC SOURCE VALIDATION: "
        << failures << " TEST(S) FAILED\n";

    return 1;
}
