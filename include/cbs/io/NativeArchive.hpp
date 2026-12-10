#pragma once
// Opt-in native FEM archive. MPI gathers owned data; rank zero uses serial
// HDF5, avoiding a dependency on parallel-HDF5 filter support.
#include <hdf5.h>
#include <mpi.h>
#include <algorithm>
#include <array>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <limits>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <vector>

namespace cbs::native_archive {
using I = long long;
inline void require(bool ok, const char* msg) {
    if (!ok) throw std::runtime_error(msg);
}
inline bool enabled() {
    const char* p = std::getenv("CBS3D_H5_OUTPUT");
    return p && std::string(p) == "1";
}
struct Handle {
    hid_t id;
    herr_t (*close)(hid_t);
    Handle(hid_t x, herr_t (*f)(hid_t)): id(x), close(f) {
        require(id >= 0, "HDF5 object creation/open failed");
    }
    ~Handle() { close(id); }
    Handle(const Handle&) = delete;
    operator hid_t() const { return id; }
};
inline void ck(herr_t x) { require(x >= 0, "HDF5 operation failed"); }
inline void mpi(int x) { require(x == MPI_SUCCESS, "archive MPI failure"); }

template<class T>
std::vector<T> gather(const std::vector<T>& local, MPI_Datatype type, int rank, int size) {
    require(local.size() <= static_cast<std::size_t>(std::numeric_limits<int>::max()), "archive local count overflow");
    int n = static_cast<int>(local.size());
    std::vector<int> counts(size), offsets(size);
    mpi(MPI_Gather(&n,1,MPI_INT,counts.data(),1,MPI_INT,0,MPI_COMM_WORLD));
    std::vector<T> all;
    if (rank == 0) {
        I total = 0;
        for (int r=0; r<size; ++r) {
            require(total + counts[r] <= std::numeric_limits<int>::max(), "archive global count overflow");
            offsets[r] = static_cast<int>(total); total += counts[r];
        }
        all.resize(static_cast<std::size_t>(total));
    }
    mpi(MPI_Gatherv(local.data(),n,type,all.data(),counts.data(),offsets.data(),type,0,MPI_COMM_WORLD));
    return all;
}
template<class T>
void dataset(hid_t file, const std::string& path, const std::vector<T>& data,
             hsize_t rows, hsize_t cols, hid_t disk, hid_t mem) {
    require(data.size() == rows*cols, "archive dataset shape mismatch");
    hsize_t dims[2] = {rows,cols};
    int nd = cols == 1 ? 1 : 2;
    Handle space(H5Screate_simple(nd,dims,nullptr),H5Sclose);
    Handle props(H5Pcreate(H5P_DATASET_CREATE),H5Pclose);
    if (rows) {
        hsize_t chunk[2] = {std::min<hsize_t>(rows,65536),cols};
        ck(H5Pset_chunk(props,nd,chunk));
        ck(H5Pset_shuffle(props));
        ck(H5Pset_deflate(props,1));
        ck(H5Pset_fletcher32(props));
    }
    Handle ds(H5Dcreate2(file,path.c_str(),disk,space,H5P_DEFAULT,props,H5P_DEFAULT),H5Dclose);
    if (rows) {
        ck(H5Dwrite(ds,mem,H5S_ALL,H5S_ALL,H5P_DEFAULT,data.data()));
        const char* verify=std::getenv("CBS3D_H5_VERIFY");
        if (verify && std::string(verify)=="1") {
            std::vector<T> restored(data.size());
            ck(H5Dread(ds,mem,H5S_ALL,H5S_ALL,H5P_DEFAULT,restored.data()));
            require(std::memcmp(restored.data(),data.data(),data.size()*sizeof(T))==0,
                    "archive bitwise round-trip failure");
        }
    }
}
inline void ints(hid_t f,const std::string& p,const std::vector<I>& v,hsize_t n,hsize_t c=1) {
    dataset(f,p,v,n,c,H5T_STD_I64LE,H5T_NATIVE_LLONG);
}
inline void reals(hid_t f,const std::string& p,const std::vector<double>& v,hsize_t n,hsize_t c=1) {
    dataset(f,p,v,n,c,H5T_IEEE_F64LE,H5T_NATIVE_DOUBLE);
}
inline void group(hid_t f,const std::string& p) {
    Handle g(H5Gcreate2(f,p.c_str(),H5P_DEFAULT,H5P_DEFAULT,H5P_DEFAULT),H5Gclose);
}
inline std::vector<std::size_t> order(const std::vector<I>& ids) {
    std::vector<std::size_t> perm(ids.size(),ids.size());
    for (std::size_t i=0;i<ids.size();++i) {
        require(ids[i]>0 && static_cast<std::size_t>(ids[i])<=ids.size(),"non-contiguous global IDs");
        auto j=static_cast<std::size_t>(ids[i]-1);
        require(perm[j]==ids.size(),"duplicate owner/global ID");
        perm[j]=i;
    }
    return perm;
}
template<class T>
std::vector<T> reorder(const std::vector<T>& v,const std::vector<std::size_t>& p,std::size_t c) {
    require(v.size()==p.size()*c,"archive reorder shape mismatch");
    std::vector<T> out(v.size());
    for(std::size_t i=0;i<p.size();++i)
        std::copy_n(v.data()+p[i]*c,c,out.data()+i*c);
    return out;
}
inline void write(const CBSStateSI& s,const std::string& directory,Int iteration) {
    static_assert(std::is_same_v<Real,double>,"archive requires Float64 solver Real");
    static std::vector<std::size_t> node_order;
    static bool initialized=false;
    const int rank=s.mpi_rank, size=s.mpi_size;
    const auto base=std::filesystem::path(directory);
    const auto path=(base/"fields.h5").string();
    std::vector<I> ids, flags;
    std::vector<double> xyz, local;
    for(Int i=1;i<=s.cfg.npoin;++i) {
        if(s.node_owner_rank.at(i)!=rank) continue;
        if(!initialized) {
            ids.push_back(s.local_to_global_node.at(i));
            for(Int a=1;a<=3;++a) xyz.push_back(s.coord(a,i));
            flags.insert(flags.end(),{I(s.node_material_mask(i)),I(s.node_velocity_bc_type(i)),I(s.node_pressure_fixed(i)),I(rank)});
        }
        // Store the actual solver values, not the lossy VTU safe_value projection.
        local.insert(local.end(),{double(s.temperature(i)),double(s.unkno(1,i)),double(s.unkno(2,i)),double(s.unkno(3,i)),double(s.pres(i))});
    }
    if(!initialized) {
        auto gids=gather(ids,MPI_LONG_LONG_INT,rank,size);
        auto coords=gather(xyz,MPI_DOUBLE,rank,size);
        auto nf=gather(flags,MPI_LONG_LONG_INT,rank,size);
        std::vector<I> cells,bound;
        for(Int e=1;e<=s.cfg.nelem;++e) {
            cells.push_back(s.local_to_global_element.at(e));
            for(Int a=1;a<=4;++a) cells.push_back(s.local_to_global_node.at(s.intma(a,e))-1);
            cells.push_back(s.mat_elem(e));
        }
        for(Int b=1;b<=s.cfg.nboun;++b) {
            for(Int a=1;a<=3;++a) bound.push_back(s.local_to_global_node.at(s.iside(a,b))-1);
            bound.push_back(s.iside(s.cfg.bsid,b));
            bound.push_back(s.local_to_global_element.at(s.iside(s.cfg.nsidpe,b)));
        }
        auto ce=gather(cells,MPI_LONG_LONG_INT,rank,size);
        auto bo=gather(bound,MPI_LONG_LONG_INT,rank,size);
        if(rank==0) {
            require(gids.size()==static_cast<std::size_t>(s.partition_metadata.global_npoin),"missing global nodes");
            require(ce.size()/6==static_cast<std::size_t>(s.partition_metadata.global_nelem),"missing global elements");
            require(bo.size()/5==static_cast<std::size_t>(s.partition_metadata.global_nboun),"missing boundary triangles");
            node_order=order(gids);
            require(ce.size()%6==0 && bo.size()%5==0,"invalid mesh records");
            std::vector<I> eids;
            for(std::size_t i=0;i<ce.size();i+=6) eids.push_back(ce[i]);
            auto ep=order(eids);
            ce=reorder(ce,ep,6);
            std::vector<I> tet,mat,btri,bc,parent;
            for(std::size_t i=0;i<ce.size();i+=6) {
                tet.insert(tet.end(),ce.begin()+i+1,ce.begin()+i+5); mat.push_back(ce[i+5]);
            }
            for(std::size_t i=0;i<bo.size();i+=5) {
                btri.insert(btri.end(),bo.begin()+i,bo.begin()+i+3); bc.push_back(bo[i+3]); parent.push_back(bo[i+4]);
            }
            for(auto x:tet) require(x>=0 && std::size_t(x)<gids.size(),"tetra node out of range");
            for(auto x:btri) require(x>=0 && std::size_t(x)<gids.size(),"boundary node out of range");
            require(!std::filesystem::exists(path),"refusing to overwrite fields.h5");
            Handle f(H5Fcreate(path.c_str(),H5F_ACC_EXCL,H5P_DEFAULT,H5P_DEFAULT),H5Fclose);
            group(f,"/mesh"); group(f,"/steps");
            reals(f,"/mesh/coordinates",reorder(coords,node_order,3),gids.size(),3);
            ints(f,"/mesh/global_node_id",reorder(gids,node_order,1),gids.size());
            auto sorted_flags=reorder(nf,node_order,4);
            const char* names[]={"node_domain_kind","velocity_bc_type","pressure_fixed","owner_rank"};
            for(std::size_t a=0;a<4;++a) {
                std::vector<I> field(gids.size());
                for(std::size_t i=0;i<gids.size();++i) field[i]=sorted_flags[4*i+a];
                ints(f,std::string("/mesh/")+names[a],field,gids.size());
            }
            ints(f,"/mesh/tetrahedra",tet,eids.size(),4);
            ints(f,"/mesh/global_element_id",reorder(eids,ep,1),eids.size());
            ints(f,"/mesh/material_id",mat,eids.size());
            ints(f,"/mesh/boundary_triangles",btri,bc.size(),3);
            ints(f,"/mesh/boundary_bc_id",bc,bc.size());
            ints(f,"/mesh/boundary_parent_element",parent,bc.size());
            ck(H5Fflush(f,H5F_SCOPE_GLOBAL));
        }
        initialized=true;
    }
    auto values=gather(local,MPI_DOUBLE,rank,size);
    if(rank==0) {
        auto sorted=reorder(values,node_order,5);
        const auto n=node_order.size();
        std::vector<double> t(n),p(n),u(3*n);
        for(std::size_t i=0;i<n;++i) {
            t[i]=sorted[5*i]; p[i]=sorted[5*i+4];
            std::copy_n(sorted.data()+5*i+1,3,u.data()+3*i);
        }
        const std::string step="/steps/"+std::to_string(iteration);
        Handle f(H5Fopen(path.c_str(),H5F_ACC_RDWR,H5P_DEFAULT),H5Fclose);
        group(f,step);
        reals(f,step+"/temperature",t,n);
        reals(f,step+"/velocity",u,n,3);
        reals(f,step+"/pressure",p,n);
        reals(f,step+"/time",{double(s.cfg.rtime)},1);
        ck(H5Fflush(f,H5F_SCOPE_GLOBAL));
        // Commit marker is created only after all arrays have been flushed.
        ints(f,step+"/complete",{1},1);
        ck(H5Fflush(f,H5F_SCOPE_GLOBAL));
    }
    mpi(MPI_Barrier(MPI_COMM_WORLD));
}
} // namespace cbs::native_archive
