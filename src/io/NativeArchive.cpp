// ================================
// CBS3D
//
// FILE      : NativeArchive.cpp
// PURPOSE   : LOSSLESS NATIVE FEM HDF5 ARCHIVE (SEE THE HEADER FOR THE SCHEMA).
//             COMPILED ONLY WITH CBS3D_ENABLE_HDF5=ON.
// ================================

#include "cbs/io/NativeArchive.hpp"
#include "cbs/turbulence/CHTWallModelCoupling.hpp"

#include <hdf5.h>
#include <mpi.h>

#include <algorithm>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <filesystem>
#include <limits>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <vector>

#ifndef CBS3D_GIT_COMMIT
#define CBS3D_GIT_COMMIT "unknown"
#endif

namespace cbs::native_archive
{
    namespace
    {
        using I = long long;
        constexpr int SCHEMA_VERSION = 2;

        void require(const bool ok, const std::string& message)
        {
            if (!ok)
            {
                throw std::runtime_error("NativeArchive: " + message);
            }
        }

        void ck(const herr_t code, const char* what)
        {
            require(code >= 0, std::string("HDF5 call failed: ") + what);
        }

        void mpi(const int code, const char* what)
        {
            require(code == MPI_SUCCESS, std::string("MPI call failed: ") + what);
        }

        // RAII FOR HDF5 IDENTIFIERS
        class Handle
        {
        public:
            Handle(const hid_t id, herr_t (*close)(hid_t)) : id_(id), close_(close)
            {
                require(id_ >= 0, "HDF5 object creation/open failed");
            }
            ~Handle()
            {
                close_(id_);
            }
            Handle(const Handle&) = delete;
            Handle& operator=(const Handle&) = delete;
            operator hid_t() const
            {
                return id_;
            }

        private:
            hid_t id_;
            herr_t (*close_)(hid_t);
        };

        bool flag(const char* name)
        {
            const char* value = std::getenv(name);
            return value != nullptr && std::string(value) == "1";
        }

        // ================================
        // GATHER TO RANK 0 (COUNTS CHECKED AGAINST THE int LIMIT OF Gatherv)
        // ================================
        template <class T>
        std::vector<T> gather(const std::vector<T>& local, const MPI_Datatype type, const int rank,
                              const int size)
        {
            require(local.size() <= static_cast<std::size_t>(std::numeric_limits<int>::max()),
                    "local gather count overflow");
            const int n = static_cast<int>(local.size());
            std::vector<int> counts(static_cast<std::size_t>(size), 0);
            std::vector<int> offsets(static_cast<std::size_t>(size), 0);
            mpi(MPI_Gather(&n, 1, MPI_INT, counts.data(), 1, MPI_INT, 0, MPI_COMM_WORLD), "gather counts");
            std::vector<T> all;
            if (rank == 0)
            {
                I total = 0;
                for (int r = 0; r < size; ++r)
                {
                    offsets[static_cast<std::size_t>(r)] = static_cast<int>(total);
                    total += counts[static_cast<std::size_t>(r)];
                    require(total <= std::numeric_limits<int>::max(), "global gather count overflow");
                }
                all.resize(static_cast<std::size_t>(total));
            }
            mpi(MPI_Gatherv(local.data(), n, type, all.data(), counts.data(), offsets.data(), type, 0,
                            MPI_COMM_WORLD), "gatherv");
            return all;
        }

        // PERMUTATION FROM ONE-BASED CONTIGUOUS IDS TO GATHERED POSITIONS
        std::vector<std::size_t> order(const std::vector<I>& ids)
        {
            std::vector<std::size_t> perm(ids.size(), ids.size());
            for (std::size_t i = 0; i < ids.size(); ++i)
            {
                require(ids[i] > 0 && static_cast<std::size_t>(ids[i]) <= ids.size(), "non-contiguous global IDs");
                const auto j = static_cast<std::size_t>(ids[i] - 1);
                require(perm[j] == ids.size(), "duplicate global ID");
                perm[j] = i;
            }
            return perm;
        }

        template <class T>
        std::vector<T> reorder(const std::vector<T>& v, const std::vector<std::size_t>& perm, const std::size_t c)
        {
            require(v.size() == perm.size() * c, "reorder shape mismatch");
            std::vector<T> out(v.size());
            for (std::size_t i = 0; i < perm.size(); ++i)
            {
                std::copy_n(v.data() + perm[i] * c, c, out.data() + i * c);
            }
            return out;
        }

        // ================================
        // DATASETS AND ATTRIBUTES
        // ================================
        template <class T>
        void dataset(const hid_t file, const std::string& path, const std::vector<T>& data, const hsize_t rows,
                     const hsize_t cols, const hid_t disk, const hid_t memory)
        {
            require(data.size() == rows * cols, "dataset shape mismatch at " + path);
            const hsize_t dims[2] = {rows, cols};
            const int rank = cols == 1 ? 1 : 2;
            Handle space(H5Screate_simple(rank, dims, nullptr), H5Sclose);
            Handle props(H5Pcreate(H5P_DATASET_CREATE), H5Pclose);
            if (rows > 0)
            {
                const hsize_t chunk[2] = {std::min<hsize_t>(rows, 65536), cols};
                ck(H5Pset_chunk(props, rank, chunk), "H5Pset_chunk");
                ck(H5Pset_shuffle(props), "H5Pset_shuffle");
                ck(H5Pset_deflate(props, 1), "H5Pset_deflate");
                ck(H5Pset_fletcher32(props), "H5Pset_fletcher32");
            }
            Handle ds(H5Dcreate2(file, path.c_str(), disk, space, H5P_DEFAULT, props, H5P_DEFAULT), H5Dclose);
            if (rows > 0)
            {
                ck(H5Dwrite(ds, memory, H5S_ALL, H5S_ALL, H5P_DEFAULT, data.data()), "H5Dwrite");
                if (flag("CBS3D_H5_VERIFY"))
                {
                    std::vector<T> restored(data.size());
                    ck(H5Dread(ds, memory, H5S_ALL, H5S_ALL, H5P_DEFAULT, restored.data()), "H5Dread");
                    require(std::memcmp(restored.data(), data.data(), data.size() * sizeof(T)) == 0,
                            "bitwise round-trip failure at " + path);
                }
            }
        }

        void ints(const hid_t f, const std::string& p, const std::vector<I>& v, const hsize_t n, const hsize_t c = 1)
        {
            dataset(f, p, v, n, c, H5T_STD_I64LE, H5T_NATIVE_LLONG);
        }

        void reals(const hid_t f, const std::string& p, const std::vector<double>& v, const hsize_t n,
                   const hsize_t c = 1)
        {
            dataset(f, p, v, n, c, H5T_IEEE_F64LE, H5T_NATIVE_DOUBLE);
        }

        void group(const hid_t f, const std::string& p)
        {
            Handle g(H5Gcreate2(f, p.c_str(), H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT), H5Gclose);
        }

        void text_attribute(const hid_t object, const char* name, const std::string& value)
        {
            Handle type(H5Tcopy(H5T_C_S1), H5Tclose);
            ck(H5Tset_size(type, std::max<std::size_t>(value.size(), 1)), "H5Tset_size");
            ck(H5Tset_strpad(type, H5T_STR_NULLTERM), "H5Tset_strpad");
            Handle space(H5Screate(H5S_SCALAR), H5Sclose);
            Handle a(H5Acreate2(object, name, type, space, H5P_DEFAULT, H5P_DEFAULT), H5Aclose);
            const std::string padded = value.empty() ? std::string(" ") : value;
            ck(H5Awrite(a, type, padded.c_str()), "H5Awrite text");
        }

        void number_attribute(const hid_t object, const char* name, const double value)
        {
            Handle space(H5Screate(H5S_SCALAR), H5Sclose);
            Handle a(H5Acreate2(object, name, H5T_IEEE_F64LE, space, H5P_DEFAULT, H5P_DEFAULT), H5Aclose);
            ck(H5Awrite(a, H5T_NATIVE_DOUBLE, &value), "H5Awrite number");
        }

        // ================================
        // STATE KEPT BETWEEN CALLS (FIXED MESH AND OWNERSHIP FOR ONE RUN)
        // ================================
        struct Layout
        {
            bool initialised = false;
            bool frozen_written = false;
            bool interface_defined = false;
            std::vector<std::size_t> node_order;       // RANK 0
            std::vector<std::size_t> element_order;    // RANK 0
            std::vector<std::size_t> interface_order;  // RANK 0
            std::size_t nodes = 0;
            std::size_t elements = 0;
            std::size_t interface_nodes = 0;
        };

        Layout& layout()
        {
            static Layout l;
            return l;
        }

        std::string archive_path(const std::string& directory)
        {
            return (std::filesystem::path(directory) / "fields.h5").string();
        }

        bool rsm_active(const CBSStateSI& s)
        {
            return s.cfg.turbulence_on > 0 && s.cfg.turbulence_model == 2;
        }

        bool sa_active(const CBSStateSI& s)
        {
            return s.cfg.turbulence_on > 0 && s.cfg.turbulence_model == 1;
        }

        bool split_active(const CBSStateSI& s)
        {
            return s.cfg.temp_calc > 0 && turbulence::CHTWallModelCoupling::splitEnabled(s);
        }

        bool owned(const CBSStateSI& s, const Int ip)
        {
            return s.node_owner_rank.at(static_cast<std::size_t>(ip)) == s.mpi_rank;
        }

        // OWNED NODAL VALUES IN OWNED-NODE LOOP ORDER, c COMPONENTS
        template <class F>
        std::vector<double> owned_nodal(const CBSStateSI& s, const std::size_t c, F value)
        {
            std::vector<double> out;
            for (Int ip = 1; ip <= s.cfg.npoin; ++ip)
            {
                if (!owned(s, ip))
                {
                    continue;
                }
                for (std::size_t a = 0; a < c; ++a)
                {
                    out.push_back(static_cast<double>(value(ip, a)));
                }
            }
            return out;
        }

        std::vector<double> owned_interface_fluid_temperature(const CBSStateSI& s)
        {
            std::vector<double> out;
            for (Int ip = 1; ip <= s.cfg.npoin; ++ip)
            {
                if (owned(s, ip) && turbulence::CHTWallModelCoupling::isSplitInterfaceNode(s, ip))
                {
                    out.push_back(static_cast<double>(turbulence::CHTWallModelCoupling::fluidTemperature(s, ip)));
                }
            }
            return out;
        }

        // GATHER A NODAL FIELD; RANK 0 GETS IT IN GLOBAL ORDER (COLLECTIVE)
        std::vector<double> gather_nodal(const CBSStateSI& s, const std::vector<double>& local, const std::size_t c)
        {
            const std::vector<double> all = gather(local, MPI_DOUBLE, s.mpi_rank, s.mpi_size);
            if (s.mpi_rank != 0)
            {
                return {};
            }
            return reorder(all, layout().node_order, c);
        }

        // ================================
        // MESH AND METADATA (ONCE)
        // ================================
        void initialise(const CBSStateSI& s, const std::string& directory, const Mode mode)
        {
            static_assert(std::is_same_v<Real, double>, "the archive requires Float64 solver Real");
            Layout& l = layout();
            const int rank = s.mpi_rank;
            const int size = s.mpi_size;
            const std::string path = archive_path(directory);

            std::vector<I> ids;
            std::vector<I> flags;
            std::vector<double> xyz;
            for (Int ip = 1; ip <= s.cfg.npoin; ++ip)
            {
                if (!owned(s, ip))
                {
                    continue;
                }
                ids.push_back(static_cast<I>(s.local_to_global_node.at(static_cast<std::size_t>(ip))));
                for (Int a = 1; a <= 3; ++a)
                {
                    xyz.push_back(static_cast<double>(s.coord(a, ip)));
                }
                flags.insert(flags.end(), {static_cast<I>(s.node_material_mask(ip)),
                                           static_cast<I>(s.node_velocity_bc_type(ip)),
                                           static_cast<I>(s.node_pressure_fixed(ip)), static_cast<I>(rank)});
            }
            std::vector<I> cells;
            for (Int e = 1; e <= s.cfg.nelem; ++e)
            {
                cells.push_back(static_cast<I>(s.local_to_global_element.at(static_cast<std::size_t>(e))));
                for (Int a = 1; a <= 4; ++a)
                {
                    cells.push_back(static_cast<I>(
                        s.local_to_global_node.at(static_cast<std::size_t>(s.intma(a, e)))) - 1);
                }
                cells.push_back(static_cast<I>(s.mat_elem(e)));
            }
            std::vector<I> bound;
            for (Int b = 1; b <= s.cfg.nboun; ++b)
            {
                for (Int a = 1; a <= 3; ++a)
                {
                    bound.push_back(static_cast<I>(
                        s.local_to_global_node.at(static_cast<std::size_t>(s.iside(a, b)))) - 1);
                }
                bound.push_back(static_cast<I>(s.iside(s.cfg.bsid, b)));
                bound.push_back(static_cast<I>(
                    s.local_to_global_element.at(static_cast<std::size_t>(s.iside(s.cfg.nsidpe, b)))));
            }

            const auto gids = gather(ids, MPI_LONG_LONG_INT, rank, size);
            const auto coords = gather(xyz, MPI_DOUBLE, rank, size);
            const auto nf = gather(flags, MPI_LONG_LONG_INT, rank, size);
            auto ce = gather(cells, MPI_LONG_LONG_INT, rank, size);
            const auto bo = gather(bound, MPI_LONG_LONG_INT, rank, size);

            int failed = 0;
            std::string reason;
            if (rank == 0)
            {
                try
                {
                    require(gids.size() == static_cast<std::size_t>(s.partition_metadata.global_npoin),
                            "missing or duplicated global nodes");
                    require(ce.size() % 6 == 0 && bo.size() % 5 == 0, "invalid mesh records");
                    require(ce.size() / 6 == static_cast<std::size_t>(s.partition_metadata.global_nelem),
                            "missing or duplicated global elements");
                    require(bo.size() / 5 == static_cast<std::size_t>(s.partition_metadata.global_nboun),
                            "missing or duplicated boundary triangles");
                    require(!std::filesystem::exists(path), "refusing to overwrite " + path);

                    l.nodes = gids.size();
                    l.node_order = order(gids);
                    std::vector<I> eids;
                    for (std::size_t i = 0; i < ce.size(); i += 6)
                    {
                        eids.push_back(ce[i]);
                    }
                    l.elements = eids.size();
                    l.element_order = order(eids);
                    ce = reorder(ce, l.element_order, 6);

                    std::vector<I> tet;
                    std::vector<I> mat;
                    std::vector<I> btri;
                    std::vector<I> bc;
                    std::vector<I> parent;
                    for (std::size_t i = 0; i < ce.size(); i += 6)
                    {
                        tet.insert(tet.end(), ce.begin() + static_cast<std::ptrdiff_t>(i + 1),
                                   ce.begin() + static_cast<std::ptrdiff_t>(i + 5));
                        mat.push_back(ce[i + 5]);
                    }
                    for (std::size_t i = 0; i < bo.size(); i += 5)
                    {
                        btri.insert(btri.end(), bo.begin() + static_cast<std::ptrdiff_t>(i),
                                    bo.begin() + static_cast<std::ptrdiff_t>(i + 3));
                        bc.push_back(bo[i + 3]);
                        parent.push_back(bo[i + 4]);
                    }
                    for (const I x : tet)
                    {
                        require(x >= 0 && static_cast<std::size_t>(x) < l.nodes, "tetrahedron node out of range");
                    }
                    for (const I x : btri)
                    {
                        require(x >= 0 && static_cast<std::size_t>(x) < l.nodes, "boundary node out of range");
                    }

                    Handle f(H5Fcreate(path.c_str(), H5F_ACC_EXCL, H5P_DEFAULT, H5P_DEFAULT), H5Fclose);
                    group(f, "/metadata");
                    group(f, "/mesh");
                    group(f, "/steps");
                    {
                        Handle m(H5Gopen2(f, "/metadata", H5P_DEFAULT), H5Gclose);
                        number_attribute(m, "schema_version", SCHEMA_VERSION);
                        text_attribute(m, "mode", mode == Mode::FrozenFlow ? "frozen_flow" : "coupled");
                        text_attribute(m, "source_commit", CBS3D_GIT_COMMIT);
                        text_attribute(m, "units", "SI; temperature K; pressure kinematic p/rho gauge m2/s2");
                        text_attribute(m, "axes", "x y z as in the mesh file");
                        number_attribute(m, "transient_on", static_cast<double>(s.cfg.transient_on));
                        number_attribute(m, "turbulence_on", static_cast<double>(s.cfg.turbulence_on));
                        number_attribute(m, "turbulence_model", static_cast<double>(s.cfg.turbulence_model));
                        number_attribute(m, "rsm_wall_treatment", static_cast<double>(s.cfg.rsm_wall_treatment));
                        number_attribute(m, "turbulent_prandtl", static_cast<double>(s.cfg.sa_prandtl_t));
                        number_attribute(m, "rsm_heat_flux_model", static_cast<double>(s.cfg.rsm_heat_flux_model));
                        number_attribute(m, "rsm_heat_flux_c_theta", static_cast<double>(s.cfg.rsm_heat_flux_c_theta));
                        number_attribute(m, "cht_wall_treatment",
                                         turbulence::CHTWallModelCoupling::enabled(s) ? 1.0 : 0.0);
                        number_attribute(m, "cht_wall_split", split_active(s) ? 1.0 : 0.0);
                        number_attribute(m, "inlet_temperature", static_cast<double>(s.cfg.inlet_temperature));
                        number_attribute(m, "mpi_ranks", static_cast<double>(size));
                        text_attribute(m, "reynolds_stress_order", "R11 R22 R33 R12 R13 R23; R_ij = +<u_i' u_j'>");
                        text_attribute(m, "index_convention",
                                       "connectivity and interface_node zero-based rows; global ids one-based");
                        text_attribute(m, "filters", "shuffle + deflate 1 + fletcher32, chunk 65536 rows");
                        text_attribute(m, "time", "/steps/<n>/time is the solver physical time [s] (0 in a steady pseudo-time "
                                       "run, transient_on = 0); <n> is the global iteration (coupled) or the "
                                       "transient energy step (frozen_flow)");
                    }
                    reals(f, "/mesh/coordinates", reorder(coords, l.node_order, 3), l.nodes, 3);
                    ints(f, "/mesh/global_node_id", reorder(gids, l.node_order, 1), l.nodes);
                    const auto sorted_flags = reorder(nf, l.node_order, 4);
                    const char* names[] = {"node_domain_kind", "velocity_bc_type", "pressure_fixed", "owner_rank"};
                    for (std::size_t a = 0; a < 4; ++a)
                    {
                        std::vector<I> field(l.nodes);
                        for (std::size_t i = 0; i < l.nodes; ++i)
                        {
                            field[i] = sorted_flags[4 * i + a];
                        }
                        ints(f, std::string("/mesh/") + names[a], field, l.nodes);
                    }
                    ints(f, "/mesh/tetrahedra", tet, l.elements, 4);
                    ints(f, "/mesh/global_element_id", reorder(eids, l.element_order, 1), l.elements);
                    ints(f, "/mesh/material_id", mat, l.elements);
                    ints(f, "/mesh/boundary_triangles", btri, bc.size(), 3);
                    ints(f, "/mesh/boundary_bc_id", bc, bc.size());
                    ints(f, "/mesh/boundary_parent_element", parent, bc.size());
                    ck(H5Fflush(f, H5F_SCOPE_GLOBAL), "H5Fflush");
                }
                catch (const std::exception& e)
                {
                    failed = 1;
                    reason = e.what();
                }
            }
            mpi(MPI_Bcast(&failed, 1, MPI_INT, 0, MPI_COMM_WORLD), "broadcast failure");
            require(failed == 0, reason.empty() ? "archive initialisation failed on rank 0" : reason);
            l.initialised = true;
        }

        std::vector<double> stress_local(const CBSStateSI& s)
        {
            return owned_nodal(s, 6, [&](const Int ip, const std::size_t a)
                               { return s.rsm(static_cast<Int>(a) + 1, ip); });
        }

        // RUNS fn ON RANK 0 INSIDE THE OPEN FILE (AFTER ALL GATHERS); A
        // FAILURE ON RANK 0 IS BROADCAST SO EVERY RANK THROWS
        template <class F>
        void rank0_write(const CBSStateSI& s, const std::string& directory, F fn)
        {
            int failed = 0;
            std::string reason;
            if (s.mpi_rank == 0)
            {
                try
                {
                    Handle f(H5Fopen(archive_path(directory).c_str(), H5F_ACC_RDWR, H5P_DEFAULT), H5Fclose);
                    fn(static_cast<hid_t>(f));
                    ck(H5Fflush(f, H5F_SCOPE_GLOBAL), "H5Fflush");
                }
                catch (const std::exception& e)
                {
                    failed = 1;
                    reason = e.what();
                }
            }
            mpi(MPI_Bcast(&failed, 1, MPI_INT, 0, MPI_COMM_WORLD), "broadcast failure");
            require(failed == 0, reason.empty() ? "archive write failed on rank 0" : reason);
        }

        // ================================
        // SPLIT INTERFACE NODE SET: DEFINED AT THE FIRST STEP WHERE THE SPLIT
        // IS READY (BEFORE THAT T_f = T, AS THE SOLVER INITIALISES IT) AND
        // FIXED AFTERWARDS. COLLECTIVE. RETURNS TRUE WHEN DEFINED.
        // ================================
        bool define_interface(const CBSStateSI& s, const std::string& directory)
        {
            Layout& l = layout();
            if (l.interface_defined)
            {
                return true;
            }
            std::vector<I> ids;
            for (Int ip = 1; ip <= s.cfg.npoin; ++ip)
            {
                if (owned(s, ip) && turbulence::CHTWallModelCoupling::isSplitInterfaceNode(s, ip))
                {
                    ids.push_back(static_cast<I>(s.local_to_global_node.at(static_cast<std::size_t>(ip))));
                }
            }
            long long local_count = static_cast<long long>(ids.size());
            long long global_count = 0;
            mpi(MPI_Allreduce(&local_count, &global_count, 1, MPI_LONG_LONG, MPI_SUM, MPI_COMM_WORLD),
                "interface count");
            if (global_count == 0)
            {
                return false;
            }
            const auto all = gather(ids, MPI_LONG_LONG_INT, s.mpi_rank, s.mpi_size);
            std::vector<I> rows;
            if (s.mpi_rank == 0)
            {
                std::vector<std::pair<I, std::size_t>> sorted;
                for (std::size_t i = 0; i < all.size(); ++i)
                {
                    sorted.emplace_back(all[i], i);
                }
                std::sort(sorted.begin(), sorted.end());
                l.interface_order.clear();
                for (std::size_t i = 0; i < sorted.size(); ++i)
                {
                    rows.push_back(sorted[i].first - 1);
                    l.interface_order.push_back(sorted[i].second);
                }
            }
            rank0_write(s, directory, [&](const hid_t f)
            {
                for (std::size_t i = 1; i < rows.size(); ++i)
                {
                    require(rows[i] != rows[i - 1], "duplicate interface node");
                }
                ints(f, "/mesh/interface_node", rows, rows.size());
            });
            l.interface_nodes = static_cast<std::size_t>(global_count);
            l.interface_defined = true;
            return true;
        }
    }

    bool enabled()
    {
        return flag("CBS3D_H5_OUTPUT");
    }

    void writeFrozen(const CBSStateSI& s, const std::string& directory, const Int source_iteration)
    {
        Layout& l = layout();
        require(!l.initialised, "writeFrozen must come before the first step");
        initialise(s, directory, Mode::FrozenFlow);

        // ALL GATHERS (COLLECTIVE) BEFORE RANK 0 OPENS THE FILE
        const bool rsm = rsm_active(s);
        const bool sa = sa_active(s);
        const auto velocity = gather_nodal(s, owned_nodal(s, 3, [&](const Int ip, const std::size_t a)
                                           { return s.unkno(static_cast<Int>(a) + 1, ip); }), 3);
        const auto pressure = gather_nodal(s, owned_nodal(s, 1, [&](const Int ip, std::size_t)
                                           { return s.pres(ip); }), 1);
        std::vector<double> nu_t_local;
        for (Int e = 1; e <= s.cfg.nelem; ++e)
        {
            nu_t_local.push_back(static_cast<double>(s.nu_t_e(e)));
        }
        const auto nu_t_all = gather(nu_t_local, MPI_DOUBLE, s.mpi_rank, s.mpi_size);
        const auto stress = rsm ? gather_nodal(s, stress_local(s), 6) : std::vector<double>();
        const auto omega = rsm ? gather_nodal(s, owned_nodal(s, 1, [&](const Int ip, std::size_t)
                                              { return s.rsm_omega(ip); }), 1)
                               : std::vector<double>();
        const auto nu_tilde = sa ? gather_nodal(s, owned_nodal(s, 1, [&](const Int ip, std::size_t)
                                                { return s.nu_tilde(ip); }), 1)
                                 : std::vector<double>();

        rank0_write(s, directory, [&](const hid_t f)
        {
            group(f, "/frozen");
            {
                Handle g(H5Gopen2(f, "/frozen", H5P_DEFAULT), H5Gclose);
                number_attribute(g, "source_iteration", static_cast<double>(source_iteration));
                text_attribute(g, "meaning",
                               "flow state held fixed during the implicit energy transient (one-way coupling)");
            }
            reals(f, "/frozen/velocity", velocity, l.nodes, 3);
            reals(f, "/frozen/pressure", pressure, l.nodes);
            if (rsm)
            {
                reals(f, "/frozen/reynolds_stress", stress, l.nodes, 6);
                reals(f, "/frozen/rsm_omega", omega, l.nodes);
            }
            if (sa)
            {
                reals(f, "/frozen/nu_tilde", nu_tilde, l.nodes);
            }
            reals(f, "/frozen/nu_t_e", reorder(nu_t_all, l.element_order, 1), l.elements);
        });
        l.frozen_written = true;
    }

    void writeStep(const CBSStateSI& s, const std::string& directory, const Int iteration, const Mode mode,
                   const Real power_factor)
    {
        Layout& l = layout();
        if (!l.initialised)
        {
            require(mode == Mode::Coupled, "frozen-flow archive needs writeFrozen first");
            initialise(s, directory, mode);
        }
        require(mode == Mode::Coupled || l.frozen_written, "frozen-flow archive needs writeFrozen first");

        const bool energy = s.cfg.temp_calc > 0;
        const bool split = split_active(s) && define_interface(s, directory);
        const bool coupled = mode == Mode::Coupled;
        const bool rsm = coupled && rsm_active(s);
        const bool sa = coupled && sa_active(s);

        // ALL GATHERS (COLLECTIVE) BEFORE RANK 0 OPENS THE FILE
        const auto temperature = energy
            ? gather_nodal(s, owned_nodal(s, 1, [&](const Int ip, std::size_t) { return s.temperature(ip); }), 1)
            : std::vector<double>();
        const auto fluid = split ? gather(owned_interface_fluid_temperature(s), MPI_DOUBLE, s.mpi_rank, s.mpi_size)
                                 : std::vector<double>();
        const auto velocity = coupled
            ? gather_nodal(s, owned_nodal(s, 3, [&](const Int ip, const std::size_t a)
                                          { return s.unkno(static_cast<Int>(a) + 1, ip); }), 3)
            : std::vector<double>();
        const auto pressure = coupled
            ? gather_nodal(s, owned_nodal(s, 1, [&](const Int ip, std::size_t) { return s.pres(ip); }), 1)
            : std::vector<double>();
        const auto stress = rsm ? gather_nodal(s, stress_local(s), 6) : std::vector<double>();
        const auto omega = rsm ? gather_nodal(s, owned_nodal(s, 1, [&](const Int ip, std::size_t)
                                              { return s.rsm_omega(ip); }), 1)
                               : std::vector<double>();
        const auto nu_tilde = sa ? gather_nodal(s, owned_nodal(s, 1, [&](const Int ip, std::size_t)
                                                { return s.nu_tilde(ip); }), 1)
                                 : std::vector<double>();

        const std::string step = "/steps/" + std::to_string(iteration);
        rank0_write(s, directory, [&](const hid_t f)
        {
            group(f, step);
            if (energy)
            {
                reals(f, step + "/temperature", temperature, l.nodes);
            }
            if (split)
            {
                require(fluid.size() == l.interface_nodes, "interface node count changed");
                reals(f, step + "/fluid_temperature", reorder(fluid, l.interface_order, 1), l.interface_nodes);
            }
            if (coupled)
            {
                reals(f, step + "/velocity", velocity, l.nodes, 3);
                reals(f, step + "/pressure", pressure, l.nodes);
            }
            if (rsm)
            {
                reals(f, step + "/reynolds_stress", stress, l.nodes, 6);
                reals(f, step + "/rsm_omega", omega, l.nodes);
            }
            if (sa)
            {
                reals(f, step + "/nu_tilde", nu_tilde, l.nodes);
            }
            reals(f, step + "/time", {static_cast<double>(s.cfg.rtime)}, 1);
            reals(f, step + "/power_factor", {static_cast<double>(power_factor)}, 1);
            ck(H5Fflush(f, H5F_SCOPE_GLOBAL), "H5Fflush");
            // COMMIT MARKER ONLY AFTER EVERY ARRAY OF THE STEP IS FLUSHED
            ints(f, step + "/complete", {1}, 1);
        });
    }
}
