#include "cbs/turbulence/SpalartAllmaras.hpp"

#include <cmath>
#include <stdexcept>
#include <string>

namespace cbs
{
    namespace turbulence
    {
        namespace
        {
            const Real small_number = 1.0e-30;

            Real require_positive_value(Real value, const char* name)
            {
                if (!std::isfinite(value) || value <= 0.0)
                {
                    throw std::runtime_error(
                        std::string("SpalartAllmaras - non-positive or non-finite ")
                        + name);
                }

                return value;
            }

            Real clamp_real(Real value, Real lower, Real upper)
            {
                if (value < lower)
                {
                    return lower;
                }

                if (value > upper)
                {
                    return upper;
                }

                return value;
            }
        }

        // ================================
        // RETURNS THE DERIVED DESTRUCTION CONSTANT
        //
        //     cw1 = cb1/kappa^2 + (1 + cb2)/sigma
        //
        // THIS VALUE IS NOT AN INDEPENDENT MODEL CONSTANT.  COMPUTING IT HERE
        // PREVENTS THE CODE FROM SILENTLY USING AN INCONSISTENT SET OF CONSTANTS.
        // ================================
        Real SpalartAllmarasConstants::cw1() const
        {
            return cb1 / (kappa * kappa) + (1.0 + cb2) / sigma;
        }

        // ================================
        // CALCULATES
        //
        //     CHI = nu_tilde / nu
        //
        // WHERE nu IS THE MOLECULAR KINEMATIC VISCOSITY.  THE MOLECULAR VISCOSITY
        // MUST BE POSITIVE; OTHERWISE THE SA NON-DIMENSIONAL FUNCTIONS ARE NOT
        // MATHEMATICALLY DEFINED.
        // ================================
        Real chi(Real nu_tilde, Real molecular_nu)
        {
            return nu_tilde / require_positive_value(molecular_nu, "molecular_nu");
        }

        // ================================
        // CALCULATES THE VISCOUS DAMPING FUNCTION
        //
        //     fv1 = chi^3 / (chi^3 + cv1^3)
        //
        // THIS FUNCTION CONVERTS THE TRANSPORTED SA VARIABLE INTO EDDY VISCOSITY.
        // ================================
        Real fv1(Real chi_value, const SpalartAllmarasConstants& c)
        {
            if (!(chi_value > 0.0) || !std::isfinite(chi_value))
            {
                return 0.0;
            }

            const Real cv13 = c.cv1 * c.cv1 * c.cv1;

            // FOR LARGE CHI THE DIRECT FORM OVERFLOWS: chi^3 EXCEEDS THE DOUBLE
            // RANGE ONCE CHI PASSES ROUGHLY 5.6e102, AND THE EXPRESSION THEN
            // EVALUATES AS inf/inf = NaN, WHICH PROPAGATES SILENTLY INTO nu_t,
            // mu_t AND mu_eff.  THE ALGEBRAICALLY IDENTICAL RECIPROCAL FORM
            //
            //     fv1 = 1 / (1 + (cv1/chi)^3)
            //
            // IS EXACT FOR THE SAME INPUTS AND CANNOT OVERFLOW, BECAUSE
            // cv1/chi < 1 IN THIS BRANCH.  THE CROSSOVER IS PLACED WELL BELOW
            // THE OVERFLOW LIMIT SO THAT BOTH BRANCHES ARE EVALUATED IN A RANGE
            // WHERE EACH IS ACCURATE.
            //
            // THIS IS A ROBUSTNESS GUARD, NOT A STABILITY FIX.  A CHI LARGE
            // ENOUGH TO REACH EITHER BRANCH ALREADY INDICATES A DIVERGING
            // SOLUTION; THE VALUE OF THIS CHANGE IS THAT THE DIVERGENCE IS
            // REPORTED BY THE SA CEILING CHECK RATHER THAN SURFACING SEVERAL
            // STEPS LATER AS A NON-FINITE VISCOSITY IN THE MOMENTUM ASSEMBLY.
            if (chi_value > 1.0e6)
            {
                const Real ratio = c.cv1 / chi_value;
                const Real ratio3 = ratio * ratio * ratio;

                return 1.0 / (1.0 + ratio3);
            }

            const Real chi3 = chi_value * chi_value * chi_value;
            const Real denominator = chi3 + cv13;

            if (std::abs(denominator) <= small_number)
            {
                return 0.0;
            }

            return chi3 / denominator;
        }

        // ================================
        // CALCULATES
        //
        //     fv2 = 1 - chi/(1 + CHI fv1)
        //
        // THIS TERM APPEARS IN THE MODIFIED VORTICITY S_tilde.
        // ================================
        Real fv2(Real chi_value, Real fv1_value)
        {
            const Real denominator = 1.0 + chi_value * fv1_value;

            if (std::abs(denominator) <= small_number)
            {
                return 0.0;
            }

            return 1.0 - chi_value / denominator;
        }

        // ================================
        // CALCULATES THE TRIP-SUPPRESSION FUNCTION USED BY THE STANDARD SA
        // EQUATION:
        //
        //     ft2 = ct3 exp(-ct4 chi^2)
        // ================================
        Real ft2(Real chi_value, const SpalartAllmarasConstants& c)
        {
            return c.ct3 * std::exp(-c.ct4 * chi_value * chi_value);
        }

        // ================================
        // CALCULATES THE CORRECTION TERM
        //
        //     S_bar = nu_tilde fv2 / (kappa^2 d^2)
        //
        // WHERE d IS THE TRUE DISTANCE TO THE NEAREST NO-SLIP WALL.  THE WALL
        // DISTANCE MUST ALREADY HAVE BEEN COMPUTED BY THE WALL-DISTANCE MODULE.
        // ================================
        Real sBar(
            Real nu_tilde,
            Real molecular_nu,
            Real wall_distance,
            const SpalartAllmarasConstants& c)
        {
            const Real d = require_positive_value(wall_distance, "wall_distance");
            const Real chi_value = chi(nu_tilde, molecular_nu);
            const Real fv1_value = fv1(chi_value, c);
            const Real fv2_value = fv2(chi_value, fv1_value);

            return nu_tilde * fv2_value / (c.kappa * c.kappa * d * d);
        }

        // ================================
        // CALCULATES THE LIMITED MODIFIED VORTICITY S_tilde.
        //
        // WITHOUT PROTECTION, S_tilde CAN BECOME ZERO OR NEGATIVE WHEN S_bar IS
        // SUFFICIENTLY NEGATIVE.  THAT WOULD MAKE THE R-FUNCTION UNDEFINED OR
        // NUMERICALLY UNSTABLE.  THE LIMITER USED HERE FOLLOWS THE USUAL
        // ALLMARAS-JOHNSON-SPALART PROTECTED FORM.
        // ================================
        Real limitedSTilde(
            Real omega,
            Real s_bar,
            const SpalartAllmarasConstants& c)
        {
            if (!std::isfinite(omega) || omega < 0.0)
            {
                throw std::runtime_error(
                    "SpalartAllmaras - omega must be non-negative and finite");
            }

            if (!std::isfinite(s_bar))
            {
                throw std::runtime_error(
                    "SpalartAllmaras - s_bar must be finite");
            }

            if (s_bar >= -c.c2 * omega)
            {
                const Real value = omega + s_bar;
                return value > 0.0 ? value : 0.0;
            }

            const Real denominator = (c.c3 - 2.0 * c.c2) * omega - s_bar;

            if (std::abs(denominator) <= small_number)
            {
                return omega > 0.0 ? omega : 0.0;
            }

            const Real value = omega
                + omega * (c.c2 * c.c2 * omega + c.c3 * s_bar) / denominator;

            return value > 0.0 ? value : 0.0;
        }

        // ================================
        // CALCULATES THE WALL-DESTRUCTION ARGUMENT
        //
        //     r = nu_tilde / (S_tilde kappa^2 d^2)
        //
        // AND LIMITS IT TO [0, 10].  IF S_tilde IS ZERO OR EXTREMELY SMALL, THE
        // LIMITING VALUE 10 IS RETURNED.
        // ================================
        Real rFunction(
            Real nu_tilde,
            Real s_tilde,
            Real wall_distance,
            const SpalartAllmarasConstants& c)
        {
            const Real d = require_positive_value(wall_distance, "wall_distance");

            if (!std::isfinite(s_tilde) || s_tilde <= small_number)
            {
                return 10.0;
            }

            const Real denominator = s_tilde * c.kappa * c.kappa * d * d;

            if (denominator <= small_number)
            {
                return 10.0;
            }

            return clamp_real(nu_tilde / denominator, 0.0, 10.0);
        }

        // ================================
        // CALCULATES THE WALL FUNCTION
        //
        //     fw = g [(1 + cw3^6)/(g^6 + cw3^6)]^(1/6)
        //
        // WHERE
        //
        //     g = r + cw2 (r^6 - r)
        // ================================
        Real fw(Real r_value, const SpalartAllmarasConstants& c)
        {
            const Real r = clamp_real(r_value, 0.0, 10.0);
            const Real r6 = std::pow(r, 6.0);
            const Real g = r + c.cw2 * (r6 - r);
            const Real g6 = std::pow(g, 6.0);
            const Real cw36 = std::pow(c.cw3, 6.0);

            return g * std::pow((1.0 + cw36) / (g6 + cw36), 1.0 / 6.0);
        }

        // ================================
        // CONVERTS THE TRANSPORTED SA VARIABLE INTO TURBULENT KINEMATIC VISCOSITY:
        //
        //     nu_t = nu_tilde fv1
        //
        // THE FIRST IMPLEMENTATION IS THE NON-NEGATIVE STANDARD SA PATH.  IF A
        // NUMERICAL UPDATE GIVES A NON-POSITIVE nu_tilde, IT IS NOT ALLOWED TO
        // PRODUCE NEGATIVE TURBULENT VISCOSITY.
        // ================================
        Real eddyKinematicViscosity(
            Real nu_tilde,
            Real molecular_nu,
            const SpalartAllmarasConstants& c)
        {
            if (nu_tilde <= 0.0)
            {
                return 0.0;
            }

            const Real chi_value = chi(nu_tilde, molecular_nu);
            return nu_tilde * fv1(chi_value, c);
        }

        // ================================
        // SA-NEG AUXILIARY FUNCTION:
        //
        //     fn = (cn1 + chi^3)/(cn1 - chi^3)
        //
        // THIS FUNCTION IS NOT USED IN THE STANDARD SA BRANCH.  IT IS KEPT HERE SO
        // THAT THE LATER ROBUST NEGATIVE BRANCH CAN BE ADDED WITHOUT CHANGING THE
        // PUBLIC TURBULENCE INTERFACE.
        // ================================
        Real negativeBranchFn(
            Real chi_value,
            const SpalartAllmarasConstants& c)
        {
            const Real chi3 = chi_value * chi_value * chi_value;
            const Real denominator = c.cn1 - chi3;

            if (std::abs(denominator) <= small_number)
            {
                throw std::runtime_error(
                    "SpalartAllmaras - singular SA-neg fn denominator");
            }

            return (c.cn1 + chi3) / denominator;
        }

        // ================================
        // CALCULATES THE POINTWISE PRODUCTION TERM
        //
        //     P = cb1 (1 - ft2) S_tilde nu_tilde
        // ================================
        Real productionTerm(
            Real nu_tilde,
            Real s_tilde,
            Real ft2_value,
            const SpalartAllmarasConstants& c)
        {
            return c.cb1 * (1.0 - ft2_value) * s_tilde * nu_tilde;
        }

        // ================================
        // CALCULATES THE COEFFICIENT MULTIPLYING nu_tilde^2 IN THE DESTRUCTION
        // TERM:
        //
        //     D = C_D nu_tilde^2
        //
        // WHERE
        //
        //     C_D = [cw1 fw - cb1 ft2/kappa^2]/d^2
        //
        // THIS COEFFICIENT IS USEFUL WHEN TREATING DESTRUCTION SEMI-IMPLICITLY.
        // ================================
        Real destructionCoefficient(
            Real wall_distance,
            Real fw_value,
            Real ft2_value,
            const SpalartAllmarasConstants& c)
        {
            const Real d = require_positive_value(wall_distance, "wall_distance");
            return (c.cw1() * fw_value - c.cb1 * ft2_value / (c.kappa * c.kappa))
                / (d * d);
        }

        // ================================
        // CALCULATES THE POINTWISE DESTRUCTION TERM
        //
        //     D = [cw1 fw - cb1 ft2/kappa^2] (nu_tilde/d)^2
        // ================================
        Real destructionTerm(
            Real nu_tilde,
            Real wall_distance,
            Real fw_value,
            Real ft2_value,
            const SpalartAllmarasConstants& c)
        {
            return destructionCoefficient(wall_distance, fw_value, ft2_value, c)
                * nu_tilde * nu_tilde;
        }
    }
}
