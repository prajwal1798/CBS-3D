// ================================
// CBS3D
//
// FILE      : WallForce.cpp
// PURPOSE   : FORCE OF THE FLUID ON SELECTED BOUNDARY FACES (SEE THE HEADER).
//
// METHOD    : FOR EACH SELECTED TRIANGULAR BOUNDARY FACE f WITH PARENT
//             TETRAHEDRON e:
//
//               a_f    = AREA-WEIGHTED OUTWARD NORMAL OF THE FLUID (face_norm)
//               p_f    = MEAN OF THE THREE NODAL KINEMATIC PRESSURES
//               G_ij   = d u_i / d x_j = SUM_a u_i(a) dN_a/dx_j   (CONSTANT IN e)
//               nu_e   = KINEMATIC VISCOSITY USED BY THE MOMENTUM EQUATION
//
//               F_i   += rho_e [ p_f a_i - nu_e (G_ij + G_ji) a_j ]
//               Fp_i  += rho_e   p_f a_i
//
//             EVERY ELEMENT BELONGS TO ONE RANK ONLY, SO EVERY FACE IS
//             COUNTED ONCE; THE RANK SUMS ARE ADDED WITH MPI_Allreduce.
// ================================

#include "cbs/io/WallForce.hpp"

#include <array>
#include <cmath>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <stdexcept>
#include <vector>

#ifdef CBS3D_USE_MPI
#include <mpi.h>
#endif

namespace fs = std::filesystem;

namespace cbs
{
    namespace
    {
        // ================================
        // MONITOR STATE (ONE MONITOR PER RUN)
        // ================================
        bool enabled = false;
        Int every = 1;
        std::vector<Int> faces;          // SELECTED LOCAL BOUNDARY FACES
        std::string csv_path;

        std::string env(const char* name)
        {
            const char* value = std::getenv(name);
            return value ? std::string(value) : std::string();
        }

        // ================================
        // dN_a/dx_j OF ELEMENT ie (LAYOUT OF s.dNkdx)
        // ================================
        Real shape_gradient(const CBSStateSI& s, const Int ie, const Int dim, const Int a)
        {
            return s.dNkdx((ie - 1) * s.cfg.ndim * s.cfg.nep + (dim - 1) * s.cfg.nep + a);
        }

        // ================================
        // KINEMATIC VISCOSITY OF ELEMENT ie, AS IN THE MOMENTUM EQUATION
        // ================================
        Real kinematic_viscosity(const CBSStateSI& s, const Int ie)
        {
            if (s.cfg.dimensional_mode > 0 && s.cfg.material_properties_enabled > 0)
            {
                const Real mu = (s.cfg.turbulence_on > 0) ? s.mu_eff_e(ie) : s.mu_e(ie);
                return mu / s.rho_e(ie);
            }
            return s.cfg.ani;
        }

        Real density(const CBSStateSI& s, const Int ie)
        {
            if (s.cfg.dimensional_mode > 0 && s.cfg.material_properties_enabled > 0)
            {
                return s.rho_e(ie);
            }
            return 1.0;
        }

        void sum_over_ranks(Real* values, const int count)
        {
#ifdef CBS3D_USE_MPI
            int initialised = 0;
            MPI_Initialized(&initialised);
            if (initialised)
            {
                MPI_Allreduce(MPI_IN_PLACE, values, count, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
            }
#else
            (void)values;
            (void)count;
#endif
        }
    }

    // ================================
    // SWITCHES, FACE SELECTION, CSV HEADER
    // ================================
    void WallForce::initialise(CBSStateSI& s, const std::string& case_name)
    {
        enabled = false;
        faces.clear();

        const std::string bc_text = env("CBS3D_FORCE_BC");
        if (bc_text.empty())
        {
            return;
        }

        const Int bc = std::atoi(bc_text.c_str());
        every = std::max<Int>(1, std::atoi(env("CBS3D_FORCE_EVERY").empty()
                                               ? "1" : env("CBS3D_FORCE_EVERY").c_str()));

        // OPTIONAL BOX FOR THE FACE CENTROIDS
        bool use_box = false;
        std::array<Real, 6> box = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
        const std::string box_text = env("CBS3D_FORCE_BOX");
        if (!box_text.empty())
        {
            std::istringstream in(box_text);
            for (Real& value : box)
            {
                if (!(in >> value))
                {
                    throw std::runtime_error("WallForce - CBS3D_FORCE_BOX must be 'x0 x1 y0 y1 z0 z1'");
                }
            }
            use_box = true;
        }

        for (Int ib = 1; ib <= s.cfg.nboun; ++ib)
        {
            if (s.iside(s.cfg.bsid, ib) != bc)
            {
                continue;
            }

            if (use_box)
            {
                Real centroid[3] = {0.0, 0.0, 0.0};
                for (Int k = 1; k <= 3; ++k)
                {
                    const Int ip = s.iside(k, ib);
                    for (Int d = 1; d <= 3; ++d)
                    {
                        centroid[d - 1] += s.coord(d, ip) / 3.0;
                    }
                }
                bool inside = true;
                for (int d = 0; d < 3; ++d)
                {
                    inside = inside && centroid[d] >= box[2 * d] && centroid[d] <= box[2 * d + 1];
                }
                if (!inside)
                {
                    continue;
                }
            }

            faces.push_back(ib);
        }

        Real count = static_cast<Real>(faces.size());
        sum_over_ranks(&count, 1);
        enabled = true;

        if (s.mpi_rank == 0)
        {
            const fs::path dir = fs::path("output") / case_name;
            fs::create_directories(dir);
            csv_path = (dir / (case_name + "_forces.csv")).string();

            if (!fs::exists(csv_path))
            {
                std::ofstream out(csv_path);
                out << "iteration,time,Fx,Fy,Fz,Fpx,Fpy,Fpz,area\n";
            }

            std::cout << "WALL FORCE  : " << static_cast<long long>(count) << " faces with code " << bc
                      << (use_box ? " inside CBS3D_FORCE_BOX" : "") << ", every " << every
                      << " iterations -> " << csv_path << "\n";
        }

        if (count < 1.0)
        {
            throw std::runtime_error("WallForce - no boundary face matches CBS3D_FORCE_BC/CBS3D_FORCE_BOX");
        }
    }

    // ================================
    // INTEGRATE THE TRACTION OVER THE SELECTED FACES
    // ================================
    void WallForce::sample(const CBSStateSI& s, const Int iteration)
    {
        if (!enabled || iteration % every != 0)
        {
            return;
        }

        // F(0:2), Fp(3:5), AREA(6)
        Real sum[7] = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0};

        for (const Int ib : faces)
        {
            const Int ie = s.iside(s.cfg.nsidpe, ib);
            const Real rho = density(s, ie);
            const Real nu = kinematic_viscosity(s, ie);

            // AREA-WEIGHTED NORMAL OUT OF THE FLUID AND FACE AREA
            Real a[3];
            Real area = 0.0;
            for (Int d = 1; d <= 3; ++d)
            {
                a[d - 1] = s.face_norm(d, ib);
                area += a[d - 1] * a[d - 1];
            }
            area = std::sqrt(area);

            // FACE-MEAN KINEMATIC PRESSURE
            const Real p = (s.pres(s.iside(1, ib)) + s.pres(s.iside(2, ib)) + s.pres(s.iside(3, ib))) / 3.0;

            // VELOCITY GRADIENT OF THE PARENT TETRAHEDRON: G(i,j) = du_i/dx_j
            Real G[3][3] = {{0.0, 0.0, 0.0}, {0.0, 0.0, 0.0}, {0.0, 0.0, 0.0}};
            for (Int node = 1; node <= s.cfg.nep; ++node)
            {
                const Int ip = s.intma(node, ie);
                for (Int i = 1; i <= 3; ++i)
                {
                    for (Int j = 1; j <= 3; ++j)
                    {
                        G[i - 1][j - 1] += s.unkno(i, ip) * shape_gradient(s, ie, j, node);
                    }
                }
            }

            for (int i = 0; i < 3; ++i)
            {
                Real viscous = 0.0;
                for (int j = 0; j < 3; ++j)
                {
                    viscous += (G[i][j] + G[j][i]) * a[j];
                }
                sum[i] += rho * (p * a[i] - nu * viscous);
                sum[3 + i] += rho * p * a[i];
            }
            sum[6] += area;
        }

        sum_over_ranks(sum, 7);

        if (s.mpi_rank == 0)
        {
            std::ofstream out(csv_path, std::ios::app);
            out << iteration << ',' << std::setprecision(12) << s.cfg.rtime;
            for (const Real value : sum)
            {
                out << ',' << value;
            }
            out << '\n';
        }
    }
}
