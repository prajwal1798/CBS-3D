#include "cbs/boundary/TurbulenceBoundary.hpp"

#include "cbs/parallel/HaloExchange.hpp"

#include <algorithm>
#include <vector>

namespace cbs
{
    namespace
    {

        bool is_wall_bc(const CBSStateSI& s, Int bc)
        {
            return bc == s.cfg.bc_noslip_adiabatic_wall
                || bc == s.cfg.bc_noslip_heatflux_wall
                || bc == s.cfg.bc_cht_interface;
        }

        // ================================
        // SA INLETS: EVERY PRESCRIBED-VELOCITY INFLOW FACE. BC 507 (THE LEGACY
        // BACKWARD-FACING-STEP PROFILE, AS IN CBS2D++_SI) IS AN INLET TOO;
        // WITHOUT IT nu_tilde THERE WOULD BE LEFT TO THE TRANSPORT UPDATE.
        // ================================
        bool is_inlet_bc(const CBSStateSI& s, Int bc)
        {
            return bc == s.cfg.bc_velocity_temperature_inlet
                || bc == s.cfg.bc_massflow_temperature_inlet
                || bc == s.cfg.bc_bfs_parabolic_inlet;
        }

        // ================================
        // RETURNS AN AVERAGED MOLECULAR KINEMATIC VISCOSITY AT ONE NODE.
        //
        // THE SA INLET VALUE IS PRESCRIBED AS
        //
        //     nu_tilde_inlet = sa_inlet_ratio * nu
        //
        // WHERE nu IS THE MOLECULAR KINEMATIC VISCOSITY.  MATERIAL DATA ARE
        // STORED PER ELEMENT, WHILE THE SA WORKING VARIABLE IS NODAL.  THEREFORE
        // THE NODAL MOLECULAR VISCOSITY IS OBTAINED BY AVERAGING ALL FLUID
        // ELEMENTS TOUCHING THE NODE.
        //
        // THIS IS A SIMPLE SERIAL IMPLEMENTATION.  IT IS ACCEPTABLE FOR THE
        // INITIAL TURBULENCE SCAFFOLD AND WILL BE REPLACED BY A PRECOMPUTED NODAL
        // MATERIAL FIELD WHEN THE FULL SA EQUATION IS COUPLED TO THE SOLVER.
        // ================================
        Real nodal_molecular_nu(
            const CBSStateSI& s,
            Int ip,
            const std::vector<Int>& fluid_touch_count)
        {
            Real sum = 0.0;

            for (Int ie = 1; ie <= s.cfg.nelem; ++ie)
            {
                if (!is_fluid_element(s, ie))
                {
                    continue;
                }

                bool element_touches_node = false;

                for (Int in = 1; in <= s.cfg.nep; ++in)
                {
                    if (s.intma(in, ie) == ip)
                    {
                        element_touches_node = true;
                    }
                }

                if (element_touches_node && s.rho_e(ie) > 0.0)
                {
                    sum += s.mu_e(ie) / s.rho_e(ie);
                }
            }

            const Int count = fluid_touch_count[static_cast<std::size_t>(ip)];

            if (count > 0)
            {
                return sum / static_cast<Real>(count);
            }

            return 0.0;
        }
    }

    // ================================
    // CLASSIFIES NODES FOR THE SPALART-ALLMARAS BOUNDARY TREATMENT.
    //
    // A NODE IS SA-ACTIVE WHEN IT BELONGS TO AT LEAST ONE FLUID ELEMENT.  THE SA
    // EQUATION IS NOT SOLVED IN PURE SOLID REGIONS.
    //
    // WALL NODES ARE NODES ON NO-SLIP PHYSICAL WALLS AND ON THE CONFORMAL CHT
    // INTERFACE.  THESE NODES RECEIVE
    //
    //     nu_tilde = 0
    //
    // BECAUSE THE SA WORKING VARIABLE VANISHES AT NO-SLIP WALLS.
    //
    // INLET NODES RECEIVE A PRESCRIBED FULLY TURBULENT INLET VALUE.  PARTITION
    // INTERFACES ARE NOT PHYSICAL BOUNDARIES AND ARE NOT CLASSIFIED HERE.
    // ================================
    void TurbulenceBoundary::classifyNodes(CBSStateSI& s)
    {
        s.sa_active_node.fill(0);
        s.sa_wall_node.fill(0);
        s.sa_inlet_node.fill(0);

        for (Int ie = 1; ie <= s.cfg.nelem; ++ie)
        {
            if (!is_fluid_element(s, ie))
            {
                continue;
            }

            for (Int in = 1; in <= s.cfg.nep; ++in)
            {
                const Int ip = s.intma(in, ie);
                s.sa_active_node(ip) = 1;
            }
        }

        for (Int ib = 1; ib <= s.cfg.nboun; ++ib)
        {
            const Int bc = s.iside(s.cfg.bsid, ib);

            if (!is_wall_bc(s, bc) && !is_inlet_bc(s, bc))
            {
                continue;
            }

            for (Int i = 1; i <= s.cfg.nsidp; ++i)
            {
                const Int ip = s.iside(i, ib);

                if (is_wall_bc(s, bc))
                {
                    s.sa_wall_node(ip) = 1;
                }

                if (is_inlet_bc(s, bc))
                {
                    s.sa_inlet_node(ip) = 1;
                }
            }
        }
    }

    // ================================
    // REDUCES THE THREE SA NODE FLAGS OVER EVERY COPY OF A SHARED NODE.
    //
    // EACH FLAG IS WRITTEN INTO A REAL BUFFER, SUMMED ONTO THE OWNING RANK AND
    // BROADCAST BACK TO THE GHOST COPIES.  A NON-ZERO TOTAL MEANS AT LEAST ONE
    // RANK CLASSIFIED THE NODE, SO THE REDUCTION IS A LOGICAL OR.  SUMMING AND
    // THEN THRESHOLDING IS USED BECAUSE THE HALO EXCHANGE IS DEFINED FOR REAL
    // ARRAYS, AND AN OR IS WHAT IS WANTED HERE RATHER THAN A sum.
    // ================================
    void TurbulenceBoundary::synchroniseClassification(CBSStateSI& s)
    {
#ifdef CBS3D_USE_MPI
        if (!s.mpi_enabled || s.mpi_size <= 1)
        {
            return;
        }

        Array1D<Int>* flags[3] =
        {
            &s.sa_active_node,
            &s.sa_wall_node,
            &s.sa_inlet_node
        };

        Array1D<Real> buffer(s.cfg.npoin);

        for (Int f = 0; f < 3; ++f)
        {
            Array1D<Int>& flag = *flags[f];

            for (Int ip = 1; ip <= s.cfg.npoin; ++ip)
            {
                buffer(ip) = flag(ip) != 0 ? 1.0 : 0.0;
            }

            HaloExchange::sumGhostContributionsToOwners(
                buffer,
                s.partition_metadata,
                MPI_COMM_WORLD);

            HaloExchange::broadcastOwnedToGhosts(
                buffer,
                s.partition_metadata,
                MPI_COMM_WORLD);

            for (Int ip = 1; ip <= s.cfg.npoin; ++ip)
            {
                flag(ip) = buffer(ip) > 0.5 ? 1 : 0;
            }
        }
#else
        (void)s;
#endif
    }


    // ================================
    // INITIALISES THE TRANSPORTED SA WORKING VARIABLE.
    //
    // THE FIRST VALUE IS DELIBERATELY SIMPLE:
    //
    //     nu_tilde = sa_inlet_ratio * nu
    //
    // FOR ACTIVE NON-WALL FLUID NODES.  WALL AND SOLID-ONLY NODES ARE KEPT AT
    // ZERO.  INLET NODES ARE THEN OVERWRITTEN BY THE SAME PRESCRIBED INLET RULE
    // TO MAKE THE BOUNDARY CONDITION EXPLICIT.
    // ================================
    void TurbulenceBoundary::initialiseNuTilde(CBSStateSI& s)
    {
        classifyNodes(s);

        s.nu_tilde.fill(0.0);
        s.nu_tilde1.fill(0.0);
        s.nu_t.fill(0.0);
        s.mu_t.fill(0.0);

        if (s.cfg.turbulence_on < 1)
        {
            return;
        }

        std::vector<Int> fluid_touch_count(
            static_cast<std::size_t>(s.cfg.npoin + 1),
            0);

        for (Int ie = 1; ie <= s.cfg.nelem; ++ie)
        {
            if (!is_fluid_element(s, ie))
            {
                continue;
            }

            for (Int in = 1; in <= s.cfg.nep; ++in)
            {
                const Int ip = s.intma(in, ie);
                ++fluid_touch_count[static_cast<std::size_t>(ip)];
            }
        }

        for (Int ip = 1; ip <= s.cfg.npoin; ++ip)
        {
            if (s.sa_active_node(ip) == 0 || s.sa_wall_node(ip) != 0)
            {
                continue;
            }

            const Real nu = nodal_molecular_nu(s, ip, fluid_touch_count);
            s.nu_tilde(ip) = std::max(0.0, s.cfg.sa_inlet_ratio * nu);
            s.nu_tilde1(ip) = s.nu_tilde(ip);
        }

        applyWallValues(s);
        applyInletValues(s);
    }

    // ================================
    // APPLIES THE WALL CONDITION FOR THE SA WORKING VARIABLE.
    //
    // AT ALL NO-SLIP TURBULENCE WALLS:
    //
    //     nu_tilde = 0
    //     nu_t     = 0
    //     mu_t     = 0
    //
    // THE CHT INTERFACE IS INCLUDED HERE FOR TURBULENCE BECAUSE THE FLUID SEES A
    // NO-SLIP SOLID WALL.  THIS DOES NOT ALTER THE THERMAL CONTINUITY TREATMENT.
    // ================================
    void TurbulenceBoundary::applyWallValues(CBSStateSI& s)
    {
        for (Int ip = 1; ip <= s.cfg.npoin; ++ip)
        {
            if (s.sa_wall_node(ip) != 0)
            {
                s.nu_tilde(ip) = 0.0;
                s.nu_tilde1(ip) = 0.0;
                s.nu_t(ip) = 0.0;
                s.mu_t(ip) = 0.0;

                // THIS IS A STRONG DIRICHLET DEGREE OF FREEDOM, NOT AN SA
                // TRANSPORT UNKNOWN.  ANY UNCONSTRAINED UPDATE ASSEMBLED BEFORE
                // THE BOUNDARY PACKAGE MUST NOT CONTAMINATE THE CONVERGENCE NORM.
                s.sa_residual(ip) = 0.0;
            }
        }
    }

    // ================================
    // APPLIES THE INLET CONDITION FOR THE SA WORKING VARIABLE.
    //
    // THE PRESCRIBED VALUE IS
    //
    //     nu_tilde_inlet = sa_inlet_ratio * nu
    //
    // WALL NODES ARE NOT OVERWRITTEN BY THE INLET RULE.  IF A NODE IS BOTH AN
    // INLET NODE AND A WALL NODE DUE TO BOUNDARY-FACE ADJACENCY, THE WALL VALUE
    // REMAINS DOMINANT.
    // ================================
    void TurbulenceBoundary::applyInletValues(CBSStateSI& s)
    {
        if (s.cfg.turbulence_on < 1)
        {
            return;
        }

        std::vector<Int> fluid_touch_count(
            static_cast<std::size_t>(s.cfg.npoin + 1),
            0);

        for (Int ie = 1; ie <= s.cfg.nelem; ++ie)
        {
            if (!is_fluid_element(s, ie))
            {
                continue;
            }

            for (Int in = 1; in <= s.cfg.nep; ++in)
            {
                const Int ip = s.intma(in, ie);
                ++fluid_touch_count[static_cast<std::size_t>(ip)];
            }
        }

        for (Int ip = 1; ip <= s.cfg.npoin; ++ip)
        {
            if (s.sa_inlet_node(ip) != 0 && s.sa_wall_node(ip) == 0)
            {
                const Real nu = nodal_molecular_nu(s, ip, fluid_touch_count);
                s.nu_tilde(ip) = std::max(0.0, s.cfg.sa_inlet_ratio * nu);
                s.nu_tilde1(ip) = s.nu_tilde(ip);

                // THE INLET VALUE IS PRESCRIBED STRONGLY.  THE TRANSPORT
                // EQUATION IS NOT A CONVERGENCE EQUATION AT THIS DEGREE OF
                // FREEDOM, SO DISCARD THE PROVISIONAL UNCONSTRAINED UPDATE.
                s.sa_residual(ip) = 0.0;
            }
        }
    }
}
