# Copyright (c) 2026 Timothy Charles Holborn
# CC BY-NC-ND 4.0 https://creativecommons.org/licenses/by-nc-nd/4.0/
"""Measure native skin contours and limit positive-cell picks to real target geometry."""
import json
from collections import deque
from math import dist
import os
import sys

import author as m
import native_cap_audit as audit

old=m.load("skin_cross_section_math",m.PROD/"anatomy-wave79/limb-hand-joints-bilateral-r4/physical.py")
area,inside,centre=old.area,old.inside,old.centre
LOCAL=m.HERE/os.environ.get("W82_P3_LOCAL_NATIVE",m.RUN.name)


def source_run(scope):
    return m.RUN if scope in ("whole","axilla-junction") else LOCAL


def source(scope):
    d=source_run(scope)/("field-"+scope)/"export"
    leaf=d/(m.stem(scope)+".10d")
    return leaf,leaf.with_suffix(".sdfb"),d/"sections"/(scope+".json")


def descriptor(scope):
    leaf,field,path=source(scope)
    data=json.loads(path.read_bytes())
    assert data["source_sha256"]==m.A.sha(leaf) and m.A.section_bytes(leaf,24)==field.read_bytes()
    return data


def axes(plane):
    axis=max(range(3),key=lambda i:abs(plane[i]))
    return axis,[i for i in range(3) if i!=axis]


def from_plane(point,plane):
    axis,coords=axes(plane)
    q=[0.,0.,0.]
    q[axis]=-plane[3]/plane[axis]
    for k,p in zip(coords,point):
        q[k]=p*1e-8
    return tuple(q)


def nearest(loop,others):
    return min(others,key=lambda poly:dist(centre(poly),centre(loop))+400*abs(area(poly)-area(loop)))


def measure(scope,primary):
    site,kind,*rest=scope.split("-")
    leaf,field,_=source(scope)
    csv=descriptor(scope)
    plane=csv["plane_abcd"]
    loops=sorted(audit.mesh_planes(leaf,plane),key=area,reverse=True)
    assert len(loops)==(3 if kind=="follicle" else 2),(scope,[area(p) for p in loops])
    outer,inner,*retained=loops
    assert all(inside(q,outer) for q in inner)
    full=audit.mesh_planes(primary,plane)
    primary_inner=nearest(inner,full)
    axis,coords=axes(plane)
    all_centroids,components=audit.section_caps(field,plane)
    points=[tuple(point[k]*1e8 for k in coords) for point in all_centroids]
    physical_inside=[p for p in points if inside(p,inner)]
    retained_count=sum(any(inside(q,block) for block in retained) for q in physical_inside)
    center=centre(inner)
    if retained:
        flank=max(inner,key=lambda p:p[0])
        center=tuple(a+(b-a)*.53 for a,b in zip(center,flank))
    seed=from_plane(center,plane)
    proof=audit.inspect_routes(field,{"sample":seed})["anchors"]["sample"]
    signed_details={"positiveGraphNodeCount":proof["positiveGraphNodes"],"signedCentreM":proof["signedDistance"],
                    "positivePathReachedFieldBoundary":proof.get("exterior",False),"sampledWorldM":proof["sampledWorld"]}
    if retained:
        assert all(inside(q,inner) for p in retained for q in p)
        signed_details["centralHairShadowKept"]=True
    result={**m.A.RIGHTS_JSON,"target":m.CAVITIES[m.TARGETS[scope]],"scope":scope,"planeAbcd":plane,
        "source":m.A.pin(leaf),"field":m.A.pin(field),"primary":m.A.pin(primary),
        "rawCapTriangles":csv["lumen_triangles"],"wallTriangles":csv["cut_wall_triangles"],
        "genuine":len(physical_inside)-retained_count,"excludedBoundaryTriangles":len(points)-len(physical_inside),
        "excludedActualHairShaftTriangles":retained_count,"componentCount":components,
        "interiorContourAreaMm2":area(inner),"intactPrimaryEquivalentAreaMm2":area(primary_inner),
        "intactPrimaryCentreDifferenceMm":dist(centre(inner),centre(primary_inner))*1e-5,
        "primaryAreaRelativeDifference":abs(area(inner)-area(primary_inner))/area(inner),"signedSectionGraph":signed_details}
    if kind!="pacinian":
        return result
    intact=site+"-pacinian-intact"
    donor=site+"-pacinian-contents"
    donor_leaf,donor_field,_=source(donor)
    intact_leaf,intact_field,_=source(intact)
    preserved=descriptor(donor)
    material=audit.mesh_planes(donor_leaf,plane)
    assert len(material)>=9 and all(inside(q,inner) for p in material for q in p),(scope,len(material))
    intact_loops=audit.mesh_planes(intact_leaf,plane)
    differences=[]
    for polygon in material:
        paired=nearest(polygon,intact_loops)
        actual=nearest(polygon,full)
        differences.append({"nativeAreaMm2":area(polygon),"pairedIntactAreaMm2":area(paired),
                            "primaryAreaMm2":area(actual),"primaryCentreDifferenceMm":dist(centre(polygon),centre(actual))*1e-5})
    occupied=sum(sum(inside(q,p) for p in material)%2==1 for q in physical_inside)
    bounds=old.radial_bounds(material,inner)
    grid,sgn,native_idx,world,_,_=audit.renderer_field(intact_field)
    cross_index=native_idx(seed)[axis]
    actual_tissue=0
    actual_interspace=0
    for i in range(grid["dim"][coords[0]]):
        for j in range(grid["dim"][coords[1]]):
            cell=[0,0,0]
            cell[axis]=cross_index
            cell[coords[0]]=i
            cell[coords[1]]=j
            cell=tuple(cell)
            w=world(cell)
            p=tuple(w[k]*1e8 for k in coords)
            if not inside(p,inner):
                continue
            material_sign=sum(inside(p,poly) for poly in material)%2
            actual_tissue+=bool(material_sign and sgn(cell)<0)
            actual_interspace+=bool(not material_sign and sgn(cell)>0)
    result.update({"genuine":occupied,"excludedResidualMatrixAndFluidTriangles":len(physical_inside)-occupied,
        "intactTissueTriangles":preserved["cut_wall_triangles"],"intactTissueSource":m.A.pin(donor_leaf),
        "intactTissueField":m.A.pin(donor_field),"intactCapsuleSource":m.A.pin(intact_leaf),"intactCapsuleField":m.A.pin(intact_field),
        "compartmentOccupancy":"tissue-occupied-dissection-interface","intactLamellaeAndAxonContours":differences,
        "radialDepth":bounds["radialDepth"],"matchedIntactTissueLatticeNodes":actual_tissue,
        "residualPositiveInterlamellarLatticeNodes":actual_interspace,
        "basis":"Only centroids on the side of the lamellar dissection formerly occupied by exact preserved profiles qualify. The intact source retains capsule, concentric lamellae, core, axon and interlamellar aqueous/matrix intervals."})
    return result


def pierced_segments(leaf,points):
    vertices,faces,_,_=audit.geometry(leaf)
    triangles=[tuple(vertices[i] for i in face) for face in faces]
    boxes=[tuple((min(w[k] for w in tri),max(w[k] for w in tri)) for k in range(3)) for tri in triangles]
    hits=[]
    for n,(p,q) in enumerate(zip(points,points[1:])):
        ray=m.support.sub(q,p)
        dot=lambda a,b:sum(x*y for x,y in zip(a,b))
        for i,((a,b,c),box) in enumerate(zip(triangles,boxes)):
            if any(max(p[k],q[k])<lo or min(p[k],q[k])>hi for k,(lo,hi) in enumerate(box)):
                continue
            e,f=m.support.sub(b,a),m.support.sub(c,a)
            h=m.support.cross(ray,f)
            determinant=dot(e,h)
            if abs(determinant)<1e-16:
                continue
            s=m.support.sub(p,a)
            j=m.support.cross(s,e)
            u,v,t=dot(s,h)/determinant,dot(ray,j)/determinant,dot(f,j)/determinant
            if u>=-1e-7 and v>=-1e-7 and u+v<=1+1e-7 and 1e-7<t<1-1e-7:
                hits.append((n,i))
    return hits


def junction_route(primary):
    leaf,field,descriptor_path=source("axilla-junction")
    _,signed,nearest,world,inside_field,_=audit.renderer_field(field)
    start=nearest((.0547,.0045,-.0184))
    goal=nearest((.04585,.01228,-.02515))
    assert signed(start)>0 and signed(goal)>0,(world(start),signed(start),world(goal),signed(goal))
    def in_port(node):
        x,y,z=world(node)
        return .038<x<.059 and .002<y<.0147 and -.031<z<-.010
    forbidden=set()
    rejected=[]
    for _ in range(9):
        previous={start:None}
        queue=deque([start])
        while queue and goal not in previous:
            current=queue.popleft()
            for d in audit.TET_EDGES:
                nex=tuple(x+y for x,y in zip(current,d))
                if nex in previous or frozenset((current,nex)) in forbidden:
                    continue
                if inside_field(nex) and in_port(nex) and signed(nex)>0:
                    previous[nex]=current
                    queue.append(nex)
        assert goal in previous,(start,goal,len(previous))
        furthest=goal
        nodes=[]
        while furthest is not None:
            nodes.append(furthest)
            furthest=previous[furthest]
        nodes.reverse()
        points=[world(n) for n in nodes]
        overlaps=pierced_segments(leaf,points)+pierced_segments(primary,points)
        if not overlaps:
            return {**m.A.RIGHTS_JSON,"source":m.A.pin(leaf),"field":m.A.pin(field),"descriptor":m.A.pin(descriptor_path),
                "sameCoordinatePrimary":m.A.pin(primary),"apocrineDuctToFollicularInfundibulumPathM":points,
                "minimumPositiveDistanceM":min(signed(n) for n in nodes),"nodeCount":len(nodes),"physicalWallCrossings":0,
                "rejectedLatticeShortcuts":rejected,"domainM":{"x":[.038,.059],"y":[.002,.0147],"z":[-.031,-.010]}}
        for step,face in overlaps:
            forbidden.add(frozenset((nodes[step],nodes[step+1])))
            rejected.append({"segment":[points[step],points[step+1]],"face":face})
    raise ValueError(f"No wall-clear signed axillary route after veto of {len(forbidden)} lattice edges")


if __name__=="__main__":
    primary=m.RUN/"geometry/export/whole.10d"
    for key in sys.argv[1:] or m.TARGETS:
        try:
            report=measure(key,primary)
            m.A.write_json(m.RUN/"measurements"/(key+".json"),report)
            print({k:report[k] for k in ("scope","genuine","rawCapTriangles","wallTriangles","componentCount","intactPrimaryCentreDifferenceMm")},flush=True)
        except (AssertionError,FileNotFoundError,ValueError) as error:
            print(key,type(error).__name__,str(error),flush=True)
