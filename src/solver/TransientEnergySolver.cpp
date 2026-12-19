// ================================
// CBS3D
//
// FILE      : TransientEnergySolver.cpp
// PURPOSE   : IMPLICIT TRANSIENT CONJUGATE ENERGY ON A FROZEN FLOW (SEE THE
//             HEADER).
// ================================

#include "cbs/solver/TransientEnergySolver.hpp"

#include <stdexcept>

#if defined(CBS3D_USE_MPI) && defined(CBS3D_USE_PETSC)

#include "cbs/assembly/EnergyAssembly.hpp"
#include "cbs/parallel/HaloExchange.hpp"
#include "cbs/turbulence/CHTWallModelCoupling.hpp"

#include <mpi.h>
#include "cbs/linalg/PetscHeaders.hpp"

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <limits>
#include <string>
#include <vector>

namespace cbs
{
    namespace
    {
        void check_mpi(const int error_code, const char* operation)
        {
            if (error_code != MPI_SUCCESS)
            {
                throw std::runtime_error(
                    std::string("TransientEnergySolver MPI failure in ") + operation);
            }
        }

        void check_petsc(const PetscErrorCode error_code, const char* operation)
        {
            if (error_code != 0)
            {
                throw std::runtime_error(
                    std::string("TransientEnergySolver PETSc failure in ") + operation +
                    ", ierr=" + std::to_string(static_cast<int>(error_code)));
            }
        }

        Real global_sum(const Real local)
        {
            Real global = 0.0;
            check_mpi(MPI_Allreduce(&local, &global, 1, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD),
                      "Allreduce sum");
            return global;
        }

        Real global_max(const Real local)
        {
            Real global = 0.0;
            check_mpi(MPI_Allreduce(&local, &global, 1, MPI_DOUBLE, MPI_MAX, MPI_COMM_WORLD),
                      "Allreduce max");
            return global;
        }

        Real global_min(const Real local)
        {
            Real global = 0.0;
            check_mpi(MPI_Allreduce(&local, &global, 1, MPI_DOUBLE, MPI_MIN, MPI_COMM_WORLD),
                      "Allreduce min");
            return global;
        }

        // ================================
        // STEP-4 RESIDUAL AT T = 0 FOR ONE MATERIAL FILTER (0 ALL, 1 FLUID,
        // 2 SOLID), BC 532 SUPPRESSED, COMPLETED ON THE OWNERS.
        // ================================
        Array1D<Real> constant_residual(CBSStateSI& s, const int filter, const Real scale)
        {
            const Array1D<Real> saved_t = s.temperature;
            const Array1D<Real> saved_t1 = s.temperature1;
            const Real saved_flux = s.cfg.heat_flux_bc;
            const Real saved_scale = s.heat_source_scale;

            s.temperature.fill(0.0);
            s.temperature1.fill(0.0);
            s.cfg.heat_flux_bc = 0.0;
            s.heat_source_scale = scale;
            EnergyAssembly::setMaterialFilter(filter);

            try
            {
                EnergyAssembly::assembleStep4Rhs(s);
            }
            catch (...)
            {
                EnergyAssembly::setMaterialFilter(0);
                s.temperature = saved_t;
                s.temperature1 = saved_t1;
                s.cfg.heat_flux_bc = saved_flux;
                s.heat_source_scale = saved_scale;
                throw;
            }

            EnergyAssembly::setMaterialFilter(0);
            s.temperature = saved_t;
            s.temperature1 = saved_t1;
            s.cfg.heat_flux_bc = saved_flux;
            s.heat_source_scale = saved_scale;

            Array1D<Real> out = s.rhs1;
            HaloExchange::sumGhostContributionsToOwners(out, s.partition_metadata, MPI_COMM_WORLD);
            return out;
        }
    }

    // ================================
    // STATE
    // ================================
    struct TransientEnergySolver::Impl
    {
        CBSStateSI& s;
        const Array1D<Int>& fixed;
        const Array1D<Real>& value;
        const Array1D<Real>& heat_flux_load;
        bool split = false;

        Array1D<Real> interface_flag;
        Array1D<Real> inlet_flag;
        Array1D<Int> dof_t;        // GLOBAL ROW OF T AT EVERY LOCAL NODE
        Array1D<Int> dof_f;        // GLOBAL ROW OF T_f (-1 IF NOT AN INTERFACE NODE)

        PetscInt local_rows = 0;
        PetscInt global_rows = 0;
        PetscInt first_row = 0;

        // OWNED-ROW VECTORS (INDEX = ROW - first_row)
        std::vector<Real> capacity;
        std::vector<char> dirichlet;
        std::vector<Real> dirichlet_value;
        std::vector<Real> r_base;
        std::vector<Real> r_heat;
        std::vector<Real> u;       // CURRENT SOLUTION
        std::vector<char> is_fluid_row;   // T_f ROWS, OR T ROWS OF NODES TOUCHING ONLY FLUID

        Real heat_full = 0.0;

        Mat jacobian = nullptr;    // J ON FREE ROWS, ZERO ROWS AT DIRICHLET
        Mat a_step = nullptr;
        KSP ksp_step = nullptr;
        Real step_dt = -1.0;
        Real step_theta = -1.0;

        Impl(CBSStateSI& state, const Array1D<Int>& fixed_in, const Array1D<Real>& value_in,
             const Array1D<Real>& load_in)
            : s(state), fixed(fixed_in), value(value_in), heat_flux_load(load_in)
        {
        }

        ~Impl()
        {
            if (ksp_step != nullptr)
            {
                KSPDestroy(&ksp_step);
            }
            if (a_step != nullptr)
            {
                MatDestroy(&a_step);
            }
            if (jacobian != nullptr)
            {
                MatDestroy(&jacobian);
            }
        }

        Int node_row(const Int ip, const bool fluid_side) const
        {
            if (fluid_side && split && interface_flag(ip) > 0.0)
            {
                return dof_f(ip);
            }
            return dof_t(ip);
        }

        void configure_ksp(KSP ksp, Mat a)
        {
            check_petsc(KSPSetOptionsPrefix(ksp, "tenergy_"), "KSPSetOptionsPrefix");
            check_petsc(KSPSetOperators(ksp, a, a), "KSPSetOperators");
            check_petsc(KSPSetType(ksp, KSPGMRES), "KSPSetType");
            check_petsc(KSPGMRESSetRestart(ksp, 200), "KSPGMRESSetRestart");
            check_petsc(KSPSetTolerances(ksp, 1.0e-12, 0.0, PETSC_DEFAULT, 5000), "KSPSetTolerances");
            check_petsc(KSPSetInitialGuessNonzero(ksp, PETSC_TRUE), "KSPSetInitialGuessNonzero");
            PC pc = nullptr;
            check_petsc(KSPGetPC(ksp, &pc), "KSPGetPC");
            check_petsc(PCSetType(pc, PCASM), "PCSetType(PCASM)");
            check_petsc(PCASMSetOverlap(pc, 1), "PCASMSetOverlap");
            PetscBool given = PETSC_FALSE;
            check_petsc(PetscOptionsHasName(nullptr, nullptr, "-tenergy_sub_pc_type", &given),
                        "PetscOptionsHasName");
            if (!given)
            {
                check_petsc(PetscOptionsSetValue(nullptr, "-tenergy_sub_pc_type", "ilu"),
                            "PetscOptionsSetValue");
                check_petsc(PetscOptionsSetValue(nullptr, "-tenergy_sub_pc_factor_levels", "1"),
                            "PetscOptionsSetValue");
            }
            check_petsc(KSPSetFromOptions(ksp), "KSPSetFromOptions");
        }

        // A = diag(d_free) - theta J, IDENTITY ON DIRICHLET ROWS
        Mat build_operator(const Real inverse_dt, const Real theta)
        {
            Mat a = nullptr;
            check_petsc(MatDuplicate(jacobian, MAT_COPY_VALUES, &a), "MatDuplicate");
            check_petsc(MatScale(a, -theta), "MatScale");
            Vec d = nullptr;
            check_petsc(MatCreateVecs(a, &d, nullptr), "MatCreateVecs");
            for (PetscInt k = 0; k < local_rows; ++k)
            {
                const Real diag = dirichlet[static_cast<std::size_t>(k)] != 0
                    ? 1.0
                    : capacity[static_cast<std::size_t>(k)] * inverse_dt;
                check_petsc(VecSetValue(d, first_row + k, diag, INSERT_VALUES), "VecSetValue(diag)");
            }
            check_petsc(VecAssemblyBegin(d), "VecAssemblyBegin");
            check_petsc(VecAssemblyEnd(d), "VecAssemblyEnd");
            check_petsc(MatDiagonalSet(a, d, ADD_VALUES), "MatDiagonalSet");
            check_petsc(VecDestroy(&d), "VecDestroy");
            return a;
        }

        void set_vec(Vec v, const std::vector<Real>& values)
        {
            PetscScalar* xa = nullptr;
            check_petsc(VecGetArray(v, &xa), "VecGetArray");
            for (PetscInt k = 0; k < local_rows; ++k)
            {
                xa[k] = values[static_cast<std::size_t>(k)];
            }
            check_petsc(VecRestoreArray(v, &xa), "VecRestoreArray");
        }

        void get_vec(std::vector<Real>& values, Vec v)
        {
            const PetscScalar* xa = nullptr;
            check_petsc(VecGetArrayRead(v, &xa), "VecGetArrayRead");
            for (PetscInt k = 0; k < local_rows; ++k)
            {
                values[static_cast<std::size_t>(k)] = static_cast<Real>(xa[k]);
            }
            check_petsc(VecRestoreArrayRead(v, &xa), "VecRestoreArrayRead");
        }

        StepReport report(const std::vector<Real>& previous, const Real inverse_dt,
                          const Real f_new, const Int iterations, const bool converged)
        {
            StepReport r;
            r.krylov_iterations = iterations;
            r.converged = converged;
            Real stored = 0.0;
            Real lo = std::numeric_limits<Real>::max();
            Real hi = -std::numeric_limits<Real>::max();
            Real fluid_hi = -std::numeric_limits<Real>::max();
            for (PetscInt k = 0; k < local_rows; ++k)
            {
                const std::size_t i = static_cast<std::size_t>(k);
                if (dirichlet[i] == 0 && inverse_dt > 0.0)
                {
                    stored += capacity[i] * (u[i] - previous[i]) * inverse_dt;
                }
                lo = std::min(lo, u[i]);
                hi = std::max(hi, u[i]);
                if (is_fluid_row[i] != 0)
                {
                    fluid_hi = std::max(fluid_hi, u[i]);
                }
            }
            r.stored_power = global_sum(stored);
            r.heat_input = f_new * heat_full;
            r.t_min = global_min(lo);
            r.t_max = global_max(hi);
            r.tf_max = global_max(fluid_hi);
            return r;
        }
    };

    // ================================
    // CONSTRUCTION: DOFS, CAPACITIES, CONSTANT VECTORS, JACOBIAN
    // ================================
    TransientEnergySolver::TransientEnergySolver(
        CBSStateSI& s,
        const Array1D<Int>& fixed,
        const Array1D<Real>& value,
        const Array1D<Real>& heat_flux_load)
        : impl_(std::make_unique<Impl>(s, fixed, value, heat_flux_load))
    {
        Impl& m = *impl_;

        if (!s.mpi_enabled || s.cfg.nep != 4 || s.cfg.ndim != 3)
        {
            throw std::runtime_error(
                "TransientEnergySolver needs an MPI run on four-node tetrahedra");
        }
        if (s.cfg.temp_calc < 1)
        {
            throw std::runtime_error("TransientEnergySolver needs the energy equation (temp_calc = 1)");
        }

        // CHT WALL TREATMENT: ONLY THE SPLIT INTERFACE IS SUPPORTED (THE
        // SHARED-NODE VARIANT LETS THE SLIPPING WALL NODE CARRY THE SOLID
        // TEMPERATURE INTO THE COOLANT).
        if (turbulence::CHTWallModelCoupling::enabled(s) &&
            !turbulence::CHTWallModelCoupling::splitEnabled(s))
        {
            throw std::runtime_error(
                "TransientEnergySolver with CBS3D_CHT_WALL_TREATMENT needs the split interface "
                "temperature (leave CBS3D_CHT_WALL_SPLIT unset or 1)");
        }
        m.split = turbulence::CHTWallModelCoupling::splitEnabled(s);

        const Int n = s.cfg.npoin;
        turbulence::CHTSplitWallSystem wall;
        if (m.split)
        {
            wall = turbulence::CHTWallModelCoupling::splitWallSystem(s);
            m.interface_flag = wall.interface_flag;
            m.inlet_flag = wall.inlet_flag;
        }
        else
        {
            m.interface_flag.resize(n);
            m.interface_flag.fill(0.0);
            m.inlet_flag.resize(n);
            m.inlet_flag.fill(0.0);
        }

        // BULK CONDUCTIVITY k_eff = k + rho cp nu_t / Pr_t IN THE FLUID: THE
        // EXPLICIT STABILITY INFLATION OF THE CHT WALL TREATMENT IS REMOVED.
        for (Int ie = 1; ie <= s.cfg.nelem; ++ie)
        {
            s.k_eff_e(ie) = s.k_e(ie);
            if (s.mat_elem(ie) == 0 && s.cfg.turbulence_on > 0 &&
                s.cfg.turbulent_thermal_diffusivity_on > 0)
            {
                const Real nu_t = s.nu_t_e(ie);
                if (!(nu_t >= 0.0) || !std::isfinite(nu_t))
                {
                    throw std::runtime_error("TransientEnergySolver - invalid eddy viscosity");
                }
                s.k_eff_e(ie) += s.rho_cp_e(ie) * nu_t / s.cfg.sa_prandtl_t;
            }
        }

        // ================================
        // 1. ROWS: OWNED T, THEN OWNED T_f
        // ================================
        long long local_count = 0;
        for (const Int ip : s.owned_nodes)
        {
            local_count += 1;
            if (m.split && m.interface_flag(ip) > 0.0)
            {
                local_count += 1;
            }
        }
        long long global_count = 0;
        long long offset = 0;
        check_mpi(MPI_Allreduce(&local_count, &global_count, 1, MPI_LONG_LONG, MPI_SUM,
                                MPI_COMM_WORLD), "row count");
        check_mpi(MPI_Exscan(&local_count, &offset, 1, MPI_LONG_LONG, MPI_SUM,
                             MPI_COMM_WORLD), "row offset");
        if (s.mpi_rank == 0)
        {
            offset = 0;
        }
        m.local_rows = static_cast<PetscInt>(local_count);
        m.global_rows = static_cast<PetscInt>(global_count);
        m.first_row = static_cast<PetscInt>(offset);

        m.dof_t.resize(n);
        m.dof_f.resize(n);
        m.dof_t.fill(-1);
        m.dof_f.fill(-1);
        {
            long long k = offset;
            for (const Int ip : s.owned_nodes)
            {
                m.dof_t(ip) = static_cast<Int>(k++);
            }
            for (const Int ip : s.owned_nodes)
            {
                if (m.split && m.interface_flag(ip) > 0.0)
                {
                    m.dof_f(ip) = static_cast<Int>(k++);
                }
            }
        }
        HaloExchange::broadcastOwnedToGhosts(m.dof_t, s.partition_metadata, MPI_COMM_WORLD);
        HaloExchange::broadcastOwnedToGhosts(m.dof_f, s.partition_metadata, MPI_COMM_WORLD);
        for (Int ip = 1; ip <= n; ++ip)
        {
            if (m.dof_t(ip) < 0 || (m.split && m.interface_flag(ip) > 0.0 && m.dof_f(ip) < 0))
            {
                throw std::runtime_error("TransientEnergySolver - node without a row");
            }
        }

        const std::size_t rows = static_cast<std::size_t>(m.local_rows);
        m.capacity.assign(rows, 0.0);
        m.dirichlet.assign(rows, 0);
        m.dirichlet_value.assign(rows, 0.0);
        m.r_base.assign(rows, 0.0);
        m.r_heat.assign(rows, 0.0);
        m.u.assign(rows, 0.0);
        m.is_fluid_row.assign(rows, 0);

        auto local_index = [&](const Int row) -> std::size_t
        {
            return static_cast<std::size_t>(row - m.first_row);
        };

        // ================================
        // 2. LUMPED CAPACITIES rho cp V/4 (NODE SUMS, OWNER-COMPLETED)
        // ================================
        Array1D<Real> cap_t(n);
        Array1D<Real> cap_f(n);
        Array1D<Real> fluid_touch(n);
        Array1D<Real> solid_touch(n);
        cap_t.fill(0.0);
        cap_f.fill(0.0);
        fluid_touch.fill(0.0);
        solid_touch.fill(0.0);
        for (Int ie = 1; ie <= s.cfg.nelem; ++ie)
        {
            const Real mass = s.rho_cp_e(ie) * s.detJ(ie) * s.cfg.mass_factor;
            const bool fluid = s.mat_elem(ie) == 0;
            for (Int a = 1; a <= 4; ++a)
            {
                const Int ip = s.intma(a, ie);
                if (fluid && m.split && m.interface_flag(ip) > 0.0)
                {
                    cap_f(ip) += mass;
                }
                else
                {
                    cap_t(ip) += mass;
                }
                (fluid ? fluid_touch : solid_touch)(ip) = 1.0;
            }
        }
        HaloExchange::sumGhostContributionsToOwners(cap_t, s.partition_metadata, MPI_COMM_WORLD);
        HaloExchange::sumGhostContributionsToOwners(cap_f, s.partition_metadata, MPI_COMM_WORLD);
        HaloExchange::sumGhostContributionsToOwners(fluid_touch, s.partition_metadata, MPI_COMM_WORLD);
        HaloExchange::sumGhostContributionsToOwners(solid_touch, s.partition_metadata, MPI_COMM_WORLD);

        // ================================
        // 3. CONSTANT VECTORS: SOURCES OFF (r_base) AND FULL POWER - OFF
        //    PLUS THE BC 532 LOAD (r_heat).  SPLIT: FLUID PART OF AN
        //    INTERFACE NODE TO ITS T_f ROW.
        // ================================
        const int fluid_filter = m.split ? 1 : 0;
        const Array1D<Real> base_fluid = constant_residual(s, fluid_filter, 0.0);
        const Array1D<Real> full_fluid = constant_residual(s, fluid_filter, 1.0);
        Array1D<Real> base_solid(n);
        Array1D<Real> full_solid(n);
        base_solid.fill(0.0);
        full_solid.fill(0.0);
        if (m.split)
        {
            base_solid = constant_residual(s, 2, 0.0);
            full_solid = constant_residual(s, 2, 1.0);
        }

        Real heat_local = 0.0;
        for (const Int ip : s.owned_nodes)
        {
            const std::size_t kt = local_index(m.dof_t(ip));
            m.capacity[kt] = cap_t(ip);
            m.is_fluid_row[kt] = (fluid_touch(ip) > 0.0 && solid_touch(ip) <= 0.0) ? 1 : 0;

            Real base_t = base_solid(ip);
            Real heat_t = full_solid(ip) - base_solid(ip) + heat_flux_load(ip);
            if (m.split && m.interface_flag(ip) > 0.0)
            {
                const std::size_t kf = local_index(m.dof_f(ip));
                m.capacity[kf] = cap_f(ip);
                m.is_fluid_row[kf] = 1;
                m.r_base[kf] = base_fluid(ip);
                m.r_heat[kf] = full_fluid(ip) - base_fluid(ip);
                if (m.inlet_flag(ip) > 0.0)
                {
                    m.dirichlet[kf] = 1;
                    m.dirichlet_value[kf] = s.cfg.inlet_temperature;
                }
                else
                {
                    heat_local += m.r_heat[kf];
                }
            }
            else
            {
                base_t += base_fluid(ip);
                heat_t += full_fluid(ip) - base_fluid(ip);
            }
            m.r_base[kt] = base_t;
            m.r_heat[kt] = heat_t;
            if (fixed(ip) != 0)
            {
                m.dirichlet[kt] = 1;
                m.dirichlet_value[kt] = value(ip);
            }
            else
            {
                heat_local += heat_t;
            }
        }
        m.heat_full = global_sum(heat_local);

        for (std::size_t k = 0; k < rows; ++k)
        {
            if (m.dirichlet[k] == 0 && !(m.capacity[k] > 0.0))
            {
                throw std::runtime_error("TransientEnergySolver - free row with zero capacity");
            }
        }

        // ================================
        // 4. JACOBIAN J (FREE ROWS ONLY)
        // ================================
        check_petsc(MatCreateAIJ(MPI_COMM_WORLD, m.local_rows, m.local_rows,
                                 m.global_rows, m.global_rows, 48, nullptr, 48, nullptr,
                                 &m.jacobian), "MatCreateAIJ");
        check_petsc(MatSetOption(m.jacobian, MAT_NEW_NONZERO_ALLOCATION_ERR, PETSC_FALSE),
                    "MatSetOption");

        // DIRICHLET FLAG PER LOCAL NODE AND SIDE (HALO-CONSISTENT)
        Array1D<Real> fixed_t(n);
        Array1D<Real> fixed_f(n);
        for (Int ip = 1; ip <= n; ++ip)
        {
            fixed_t(ip) = fixed(ip) != 0 ? 1.0 : 0.0;
            fixed_f(ip) = m.inlet_flag(ip) > 0.0 ? 1.0 : 0.0;
        }

        auto add = [&](const Int row, const Int col, const Real v)
        {
            if (!std::isfinite(v))
            {
                throw std::runtime_error("TransientEnergySolver - non-finite operator entry");
            }
            check_petsc(MatSetValue(m.jacobian, static_cast<PetscInt>(row),
                                    static_cast<PetscInt>(col), v, ADD_VALUES), "MatSetValue");
        };

        // OPTIONAL DISCRETE UPWINDING (HEADER: DISCRETE MAXIMUM PRINCIPLE)
        const char* low_order_text = std::getenv("CBS3D_TRANSIENT_ENERGY_LOW_ORDER");
        const bool low_order = low_order_text != nullptr && std::string(low_order_text) == "1";
        if (low_order_text != nullptr && !low_order && std::string(low_order_text) != "0")
        {
            throw std::runtime_error("CBS3D_TRANSIENT_ENERGY_LOW_ORDER must be 0 or 1");
        }

        for (Int ie = 1; ie <= s.cfg.nelem; ++ie)
        {
            Real mm[5][5];
            EnergyAssembly::elementOperator(s, ie, mm);
            const bool fluid = s.mat_elem(ie) == 0;
            if (low_order)
            {
                for (Int a = 1; a <= 4; ++a)
                {
                    for (Int b = a + 1; b <= 4; ++b)
                    {
                        const Real d = std::max({0.0, -mm[a][b], -mm[b][a]});
                        mm[a][b] += d;
                        mm[b][a] += d;
                        mm[a][a] -= d;
                        mm[b][b] -= d;
                    }
                }
            }

            PetscInt cols[4];
            for (Int b = 1; b <= 4; ++b)
            {
                cols[b - 1] = static_cast<PetscInt>(m.node_row(s.intma(b, ie), fluid));
            }
            for (Int a = 1; a <= 4; ++a)
            {
                const Int ip = s.intma(a, ie);
                const bool f_side = fluid && m.split && m.interface_flag(ip) > 0.0;
                if ((f_side ? fixed_f(ip) : fixed_t(ip)) > 0.0)
                {
                    continue;
                }
                const PetscInt row = static_cast<PetscInt>(m.node_row(ip, fluid));
                PetscScalar vals[4];
                for (Int b = 1; b <= 4; ++b)
                {
                    vals[b - 1] = mm[a][b];
                    if (!std::isfinite(mm[a][b]))
                    {
                        throw std::runtime_error(
                            "TransientEnergySolver - non-finite element operator at element "
                            + std::to_string(ie));
                    }
                }
                check_petsc(MatSetValues(m.jacobian, 1, &row, 4, cols, vals, ADD_VALUES),
                            "MatSetValues(element)");
            }
        }

        if (m.split)
        {
            for (const turbulence::CHTSplitWallFace& face : wall.faces)
            {
                const Int p = face.sample_node;
                const Int col_p = m.interface_flag(p) > 0.0 ? m.dof_f(p) : m.dof_t(p);
                for (const Int ip : face.nodes)
                {
                    // KADER FLUX Q = c (T_s,a - T_P): T ROW -Q, T_f ROW +Q
                    const Real c = face.conductance;
                    if (c > 0.0)
                    {
                        if (fixed_t(ip) <= 0.0)
                        {
                            add(m.dof_t(ip), m.dof_t(ip), -c);
                            add(m.dof_t(ip), col_p, c);
                        }
                        if (fixed_f(ip) <= 0.0)
                        {
                            add(m.dof_f(ip), m.dof_t(ip), c);
                            add(m.dof_f(ip), col_p, -c);
                        }
                    }
                    // LOG-LAYER LINK g (T_P - T_f,a): T_f ROW +, SAMPLE T ROW -
                    if (m.inlet_flag(ip) <= 0.0)
                    {
                        const Real g = face.link;
                        if (g > 0.0)
                        {
                            add(m.dof_f(ip), col_p, g);
                            add(m.dof_f(ip), m.dof_f(ip), -g);
                            if (fixed_t(p) <= 0.0)
                            {
                                add(m.dof_t(p), col_p, -g);
                                add(m.dof_t(p), m.dof_f(ip), g);
                            }
                        }
                    }
                }
            }
        }

        check_petsc(MatAssemblyBegin(m.jacobian, MAT_FINAL_ASSEMBLY), "MatAssemblyBegin");
        check_petsc(MatAssemblyEnd(m.jacobian, MAT_FINAL_ASSEMBLY), "MatAssemblyEnd");

        // ================================
        // 5. M-MATRIX CHECK OF J (NEGATIVE OFF-DIAGONAL ENTRIES ON FREE ROWS)
        // ================================
        {
            long long counts[3] = {0, 0, 0};
            Real worst = 0.0;
            for (PetscInt row = m.first_row; row < m.first_row + m.local_rows; ++row)
            {
                const std::size_t k = local_index(static_cast<Int>(row));
                if (m.dirichlet[k] != 0)
                {
                    continue;
                }
                counts[0] += 1;
                PetscInt ncols = 0;
                const PetscInt* cols = nullptr;
                const PetscScalar* vals = nullptr;
                check_petsc(MatGetRow(m.jacobian, row, &ncols, &cols, &vals), "MatGetRow");
                Real diag = 0.0;
                Real most_negative = 0.0;
                for (PetscInt j = 0; j < ncols; ++j)
                {
                    const Real v = static_cast<Real>(PetscRealPart(vals[j]));
                    if (cols[j] == row)
                    {
                        diag = v;
                    }
                    else
                    {
                        most_negative = std::min(most_negative, v);
                    }
                }
                check_petsc(MatRestoreRow(m.jacobian, row, &ncols, &cols, &vals), "MatRestoreRow");
                const Real scale = std::abs(diag) > 0.0 ? std::abs(diag) : 1.0;
                if (most_negative < -1.0e-12 * scale)
                {
                    counts[1] += 1;
                    counts[2] += m.is_fluid_row[k] != 0 ? 1 : 0;
                    worst = std::max(worst, -most_negative / scale);
                }
            }
            long long global_counts[3] = {0, 0, 0};
            Real global_worst = 0.0;
            check_mpi(MPI_Allreduce(counts, global_counts, 3, MPI_LONG_LONG, MPI_SUM, MPI_COMM_WORLD),
                      "monotonicity counts");
            check_mpi(MPI_Allreduce(&worst, &global_worst, 1, MPI_DOUBLE, MPI_MAX, MPI_COMM_WORLD),
                      "monotonicity worst");
            monotonicity_.free_rows = global_counts[0];
            monotonicity_.rows_with_negative_offdiagonal = global_counts[1];
            monotonicity_.fluid_rows_with_negative_offdiagonal = global_counts[2];
            monotonicity_.worst_ratio = global_worst;
            monotonicity_.low_order = low_order;
        }

        loadFromState();
    }

    const TransientEnergySolver::MonotonicityReport& TransientEnergySolver::monotonicity() const
    {
        return monotonicity_;
    }

    TransientEnergySolver::~TransientEnergySolver() = default;

    bool TransientEnergySolver::split() const
    {
        return impl_->split;
    }

    Real TransientEnergySolver::lastFluidTemperatureChange() const
    {
        return last_tf_change_;
    }

    Real TransientEnergySolver::heatInputAtFullPower() const
    {
        return impl_->heat_full;
    }

    void TransientEnergySolver::loadFromState()
    {
        Impl& m = *impl_;
        for (const Int ip : m.s.owned_nodes)
        {
            const std::size_t kt = static_cast<std::size_t>(m.dof_t(ip) - m.first_row);
            m.u[kt] = m.dirichlet[kt] != 0 ? m.dirichlet_value[kt] : m.s.temperature(ip);
            if (m.split && m.interface_flag(ip) > 0.0)
            {
                const std::size_t kf = static_cast<std::size_t>(m.dof_f(ip) - m.first_row);
                m.u[kf] = m.dirichlet[kf] != 0 ? m.dirichlet_value[kf] : m.s.temperature(ip);
            }
        }
    }

    void TransientEnergySolver::storeToState()
    {
        Impl& m = *impl_;
        CBSStateSI& s = m.s;
        Array1D<Real> tf(s.cfg.npoin);
        tf.fill(0.0);
        for (const Int ip : s.owned_nodes)
        {
            s.temperature(ip) = m.u[static_cast<std::size_t>(m.dof_t(ip) - m.first_row)];
            if (m.split && m.interface_flag(ip) > 0.0)
            {
                tf(ip) = m.u[static_cast<std::size_t>(m.dof_f(ip) - m.first_row)];
            }
        }
        HaloExchange::broadcastOwnedToGhosts(s.temperature, s.partition_metadata, MPI_COMM_WORLD);
        s.temperature1 = s.temperature;
        if (m.split)
        {
            HaloExchange::broadcastOwnedToGhosts(tf, s.partition_metadata, MPI_COMM_WORLD);
            turbulence::CHTWallModelCoupling::setFluidTemperature(s, tf);
        }
    }

    // ================================
    // STEADY STATE: -J U = r_base + f r_heat
    // ================================
    TransientEnergySolver::StepReport TransientEnergySolver::solveSteady(const Real f)
    {
        Impl& m = *impl_;
        Mat a = m.build_operator(0.0, 1.0);
        KSP ksp = nullptr;
        check_petsc(KSPCreate(MPI_COMM_WORLD, &ksp), "KSPCreate");
        m.configure_ksp(ksp, a);

        Vec x = nullptr;
        Vec b = nullptr;
        check_petsc(MatCreateVecs(a, &x, &b), "MatCreateVecs");
        std::vector<Real> rhs(m.u.size(), 0.0);
        for (std::size_t k = 0; k < rhs.size(); ++k)
        {
            rhs[k] = m.dirichlet[k] != 0 ? m.dirichlet_value[k] : m.r_base[k] + f * m.r_heat[k];
        }
        m.set_vec(b, rhs);
        m.set_vec(x, m.u);
        check_petsc(KSPSolve(ksp, b, x), "KSPSolve(steady)");
        KSPConvergedReason reason;
        PetscInt its = 0;
        check_petsc(KSPGetConvergedReason(ksp, &reason), "KSPGetConvergedReason");
        check_petsc(KSPGetIterationNumber(ksp, &its), "KSPGetIterationNumber");
        const std::vector<Real> previous = m.u;
        m.get_vec(m.u, x);

        check_petsc(VecDestroy(&x), "VecDestroy");
        check_petsc(VecDestroy(&b), "VecDestroy");
        check_petsc(KSPDestroy(&ksp), "KSPDestroy");
        check_petsc(MatDestroy(&a), "MatDestroy");
        return m.report(previous, 0.0, f, static_cast<Int>(its), reason > 0);
    }

    // ================================
    // THETA STEP
    // ================================
    TransientEnergySolver::StepReport TransientEnergySolver::step(
        const Real dt, const Real theta, const Real f_old, const Real f_new)
    {
        Impl& m = *impl_;
        if (!(dt > 0.0) || !(theta >= 0.5 && theta <= 1.0))
        {
            throw std::runtime_error("TransientEnergySolver - dt > 0 and 0.5 <= theta <= 1 required");
        }

        if (m.ksp_step == nullptr || dt != m.step_dt || theta != m.step_theta)
        {
            if (m.ksp_step != nullptr)
            {
                check_petsc(KSPDestroy(&m.ksp_step), "KSPDestroy");
                check_petsc(MatDestroy(&m.a_step), "MatDestroy");
            }
            m.a_step = m.build_operator(1.0 / dt, theta);
            check_petsc(KSPCreate(MPI_COMM_WORLD, &m.ksp_step), "KSPCreate");
            m.configure_ksp(m.ksp_step, m.a_step);
            m.step_dt = dt;
            m.step_theta = theta;
        }

        Vec x = nullptr;
        Vec b = nullptr;
        Vec ju = nullptr;
        check_petsc(MatCreateVecs(m.a_step, &x, &b), "MatCreateVecs");
        check_petsc(VecDuplicate(b, &ju), "VecDuplicate");

        std::vector<Real> jun(m.u.size(), 0.0);
        if (theta < 1.0)
        {
            m.set_vec(x, m.u);
            check_petsc(MatMult(m.jacobian, x, ju), "MatMult");
            m.get_vec(jun, ju);
        }

        std::vector<Real> rhs(m.u.size(), 0.0);
        for (std::size_t k = 0; k < rhs.size(); ++k)
        {
            if (m.dirichlet[k] != 0)
            {
                rhs[k] = m.dirichlet_value[k];
                continue;
            }
            rhs[k] = m.capacity[k] / dt * m.u[k] +
                     (1.0 - theta) * jun[k] +
                     theta * (m.r_base[k] + f_new * m.r_heat[k]) +
                     (1.0 - theta) * (m.r_base[k] + f_old * m.r_heat[k]);
        }
        m.set_vec(b, rhs);
        m.set_vec(x, m.u);
        check_petsc(KSPSolve(m.ksp_step, b, x), "KSPSolve(step)");
        KSPConvergedReason reason;
        PetscInt its = 0;
        check_petsc(KSPGetConvergedReason(m.ksp_step, &reason), "KSPGetConvergedReason");
        check_petsc(KSPGetIterationNumber(m.ksp_step, &its), "KSPGetIterationNumber");

        const std::vector<Real> previous = m.u;
        m.get_vec(m.u, x);

        check_petsc(VecDestroy(&x), "VecDestroy");
        check_petsc(VecDestroy(&b), "VecDestroy");
        check_petsc(VecDestroy(&ju), "VecDestroy");
        return m.report(previous, 1.0 / dt, f_new, static_cast<Int>(its), reason > 0);
    }

    // ================================
    // MATRIX CHECK: EXPLICIT STEP-4 (OR SPLIT) RESIDUAL AT THE CURRENT U
    // ================================
    Real TransientEnergySolver::explicitResidualCheck(const Real f)
    {
        Impl& m = *impl_;
        CBSStateSI& s = m.s;
        storeToState();
        const Real saved_scale = s.heat_source_scale;
        const Real saved_flux = s.cfg.heat_flux_bc;
        s.heat_source_scale = f;
        s.cfg.heat_flux_bc = 0.0;
        s.temperature1 = s.temperature;

        // SPLIT: ONE PASS OF THE PRODUCTION SPLIT ASSEMBLY.  AT A STEADY STATE
        // OF THE SAME DISCRETE SYSTEM THE T RESIDUAL VANISHES AND THE EXPLICIT
        // T_f UPDATE LEAVES T_f UNCHANGED.
        Real tf_change = 0.0;
        try
        {
            if (m.split)
            {
                turbulence::CHTWallModelCoupling::assembleSplitEnergy(s);
                for (const Int ip : s.owned_nodes)
                {
                    if (m.interface_flag(ip) > 0.0)
                    {
                        const std::size_t kf = static_cast<std::size_t>(m.dof_f(ip) - m.first_row);
                        tf_change = std::max(tf_change, std::abs(
                            turbulence::CHTWallModelCoupling::fluidTemperature(s, ip) - m.u[kf]));
                    }
                }
            }
            else
            {
                EnergyAssembly::assembleStep4Rhs(s);
            }
        }
        catch (...)
        {
            s.heat_source_scale = saved_scale;
            s.cfg.heat_flux_bc = saved_flux;
            throw;
        }
        s.heat_source_scale = saved_scale;
        s.cfg.heat_flux_bc = saved_flux;
        HaloExchange::sumGhostContributionsToOwners(s.rhs1, s.partition_metadata, MPI_COMM_WORLD);
        tf_change = global_max(tf_change);

        Real res = 0.0;
        Real scale = 0.0;
        for (const Int ip : s.owned_nodes)
        {
            const std::size_t k = static_cast<std::size_t>(m.dof_t(ip) - m.first_row);
            if (m.dirichlet[k] != 0)
            {
                continue;
            }
            res = std::max(res, std::abs(s.rhs1(ip) + f * m.heat_flux_load(ip)));
            scale = std::max(scale, std::abs(m.r_base[k] + f * m.r_heat[k]));
        }
        res = global_max(res);
        scale = global_max(scale);
        last_tf_change_ = tf_change;
        storeToState();
        return scale > 0.0 ? res / scale : res;
    }
}

#else

namespace cbs
{
    struct TransientEnergySolver::Impl
    {
    };

    TransientEnergySolver::TransientEnergySolver(
        CBSStateSI&, const Array1D<Int>&, const Array1D<Real>&, const Array1D<Real>&)
    {
        throw std::runtime_error("TransientEnergySolver needs MPI and PETSc");
    }

    TransientEnergySolver::~TransientEnergySolver() = default;
    TransientEnergySolver::StepReport TransientEnergySolver::solveSteady(Real) { return {}; }
    void TransientEnergySolver::loadFromState() {}
    TransientEnergySolver::StepReport TransientEnergySolver::step(Real, Real, Real, Real) { return {}; }
    void TransientEnergySolver::storeToState() {}
    Real TransientEnergySolver::explicitResidualCheck(Real) { return -1.0; }
    Real TransientEnergySolver::lastFluidTemperatureChange() const { return 0.0; }
    bool TransientEnergySolver::split() const { return false; }
    const TransientEnergySolver::MonotonicityReport& TransientEnergySolver::monotonicity() const
    {
        return monotonicity_;
    }
    Real TransientEnergySolver::heatInputAtFullPower() const { return 0.0; }
}

#endif
