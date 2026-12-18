// ================================
// CBS3D
//
// GENERIC CBS SCALAR-TRANSPORT ELEMENT RESIDUAL ON P1 TETRAHEDRA.
//
//     r_a = - INT N_a div(u q) - dt/2 INT div(u N_a) div(u q)
//           - INT grad(N_a) . K grad(q)
// ================================

#include "cbs/assembly/ScalarTransportAssembly.hpp"
#include "cbs/assembly/LiuNithiarasuKernels.hpp"

namespace cbs
{
    void ScalarTransportAssembly::completeKinematics(ScalarTransportElement& e)
    {
        e.div_u = 0.0;
        for (Int a = 1; a <= 4; ++a)
        {
            for (Int i = 1; i <= 3; ++i)
            {
                e.div_u += e.velocity[a][i] * e.grad_n[a][i];
            }
        }
    }

    void ScalarTransportAssembly::gradient(
        const ScalarTransportElement& e,
        const Real q[5],
        Real grad_q[4])
    {
        for (Int j = 1; j <= 3; ++j)
        {
            grad_q[j] = 0.0;
            for (Int a = 1; a <= 4; ++a)
            {
                grad_q[j] += q[a] * e.grad_n[a][j];
            }
        }
    }

    void ScalarTransportAssembly::residual(
        const ScalarTransportElement& e,
        const Real q[5],
        const Real k[4][4],
        Real r[5])
    {
        Real grad_q[4] = {};
        gradient(e, q, grad_q);

        Real div_uq[5] = {};
        liu_nithiarasu::conservative_scalar_divergence_nodes(
            e.velocity,
            q,
            grad_q,
            e.div_u,
            div_uq);

        // DIFFUSIVE FLUX K grad(q), CONSTANT IN THE ELEMENT.
        Real flux[4] = {};
        for (Int i = 1; i <= 3; ++i)
        {
            for (Int j = 1; j <= 3; ++j)
            {
                flux[i] += k[i][j] * grad_q[j];
            }
        }

        for (Int a = 1; a <= 4; ++a)
        {
            const Real convection =
                -liu_nithiarasu::consistent_linear_load(e.volume, div_uq, a);

            Real grad_na[4] = { 0.0, e.grad_n[a][1], e.grad_n[a][2], e.grad_n[a][3] };
            Real div_u_na[5] = {};
            liu_nithiarasu::test_function_divergence_nodes(
                e.velocity,
                grad_na,
                e.div_u,
                a,
                div_u_na);
            const Real characteristic = -0.5 * e.dt *
                liu_nithiarasu::p1_product_integral(e.volume, div_u_na, div_uq);

            const Real diffusion = -e.volume *
                (grad_na[1] * flux[1] + grad_na[2] * flux[2] + grad_na[3] * flux[3]);

            r[a] = convection + characteristic + diffusion;
        }
    }
}
