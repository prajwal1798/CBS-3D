#!/usr/bin/env python3
"""Validate committed native archive steps and create ParaView XDMF."""
import argparse
from pathlib import Path
import xml.etree.ElementTree as E
import h5py
import numpy as np

def main():
    p=argparse.ArgumentParser()
    p.add_argument("archive",type=Path)
    p.add_argument("--nodes",type=int,default=823234)
    p.add_argument("--elements",type=int,default=4890411)
    p.add_argument("--boundaries",type=int,default=61874)
    a=p.parse_args()
    dst=a.archive.with_suffix(".xdmf")
    root=E.Element("Xdmf",Version="3.0")
    domain=E.SubElement(root,"Domain")
    series=E.SubElement(domain,"Grid",Name="blanket",GridType="Collection",CollectionType="Temporal")
    def item(parent,path,shape,kind="Float"):
        q=E.SubElement(parent,"DataItem",Dimensions=" ".join(map(str,shape)),NumberType=kind,Precision="8",Format="HDF")
        q.text=f"{a.archive.name}:{path}"
    def attr(grid,name,path,shape,center="Node",kind="Float",vector=False):
        item(E.SubElement(grid,"Attribute",Name=name,Center=center,AttributeType="Vector" if vector else "Scalar"),path,shape,kind)
    with h5py.File(a.archive,"r") as h:
        m=h["mesh"]; n=a.nodes; e=a.elements; b=a.boundaries
        assert m["coordinates"].shape==(n,3)
        assert m["tetrahedra"].shape==(e,4)
        assert m["boundary_triangles"].shape==(b,3)
        assert np.array_equal(m["global_node_id"][:],np.arange(1,n+1))
        assert np.array_equal(m["global_element_id"][:],np.arange(1,e+1))
        for name,k in [("tetrahedra",e),("boundary_triangles",b)]:
            d=m[name]
            for j in range(0,k,65536):
                x=d[j:j+65536]; assert x.min()>=0 and x.max()<n
        previous=-np.inf
        count=0
        for key in sorted(h["steps"],key=int):
            s=h["steps"][key]
            if "complete" not in s:
                raise ValueError(f"Uncommitted step {key}")
            assert s["complete"][0]==1
            t=float(s["time"][0]); assert np.isfinite(t) and t>previous
            previous=t; count+=1
            for name,shape in [("temperature",(n,)),("pressure",(n,)),("velocity",(n,3))]:
                assert s[name].shape==shape and s[name].dtype==np.dtype("<f8")
                assert s[name].compression=="gzip" and s[name].shuffle and s[name].fletcher32
                for j in range(0,n,65536):
                    assert np.isfinite(s[name][j:j+65536]).all()
            grid=E.SubElement(series,"Grid",Name=key,GridType="Collection",CollectionType="Spatial")
            E.SubElement(grid,"Time",Value=repr(t))
            for name,typ,k,conn in [("volume","Tetrahedron",e,"tetrahedra"),("boundary","Triangle",b,"boundary_triangles")]:
                g=E.SubElement(grid,"Grid",Name=name,GridType="Uniform")
                item(E.SubElement(g,"Topology",TopologyType=typ,NumberOfElements=str(k)),f"/mesh/{conn}",(k,4 if name=="volume" else 3),"Int")
                item(E.SubElement(g,"Geometry",GeometryType="XYZ"),"/mesh/coordinates",(n,3))
                for flag in ("global_node_id","node_domain_kind","velocity_bc_type","pressure_fixed","owner_rank"):
                    attr(g,flag,f"/mesh/{flag}",(n,),kind="Int")
                for field in ("temperature","pressure","velocity"):
                    attr(g,field,f"/steps/{key}/{field}",(n,3) if field=="velocity" else (n,),vector=field=="velocity")
                if name=="volume":
                    attr(g,"material_id","/mesh/material_id",(e,),"Cell","Int")
                    attr(g,"global_element_id","/mesh/global_element_id",(e,),"Cell","Int")
                else:
                    attr(g,"bc_id","/mesh/boundary_bc_id",(b,),"Cell","Int")
                    attr(g,"parent_global_element","/mesh/boundary_parent_element",(b,),"Cell","Int")
        assert count>0
    E.indent(root)
    E.ElementTree(root).write(dst,encoding="utf-8",xml_declaration=True)
    print(f"PASS {count} snapshots; last time {previous:.17g} s; {dst}")
if __name__=="__main__":
    main()
