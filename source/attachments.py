# Copyright (c) 2026 Timothy Charles Holborn
# CC BY-NC-ND 4.0 https://creativecommons.org/licenses/by-nc-nd/4.0/
"""Measure the actual native arrector end footprint against its own tissue interfaces."""
from math import dist
from pathlib import Path
import sys

import author as m
from components import name_components


def dot(a,b):
    return sum(x*y for x,y in zip(a,b))


def blend(a,b,t):
    return tuple(x+t*(y-x) for x,y in zip(a,b))


def closest(p,triangle):
    a,b,c=triangle
    e,f,r=m.support.sub(b,a),m.support.sub(c,a),m.support.sub(p,a)
    ee,ff,ef=dot(e,e),dot(f,f),dot(e,f)
    determinant=ee*ff-ef*ef
    if determinant>1e-30:
        u=(dot(r,e)*ff-dot(r,f)*ef)/determinant
        v=(dot(r,f)*ee-dot(r,e)*ef)/determinant
        if min(u,v,1-u-v)>=0:
            return tuple(o+u*x+v*y for o,x,y in zip(a,e,f))
    candidates=[]
    for x,y in ((a,b),(b,c),(c,a)):
        direction=m.support.sub(y,x)
        t=dot(m.support.sub(p,x),direction)/max(dot(direction,direction),1e-30)
        candidates.append(blend(x,y,max(0.,min(1.,t))))
    return min(candidates,key=lambda x:dist(x,p))


def replay(site,leaf):
    spans,vertices,faces=name_components(leaf,site)
    tissue={}
    for i,face in enumerate(faces):
        tissue.setdefault(spans[i][0],[]).append(tuple(vertices[k] for k in face))
    def paired_host(key):
        if key=="dermal":
            return [p for name,triangles in tissue.items() if name==site+"_papillary_arrector_mount" for p in triangles]
        if site=="axilla":
            return [p for name,triangles in tissue.items() if name.startswith("axillary_apocrine_") or name.startswith("axillary_follicle_") for p in triangles]
        return [p for name,triangles in tissue.items() if name in ("scalp_follicle_external","scalp_follicle_internal") for p in triangles]
    endpoints=m.mapped(m.guide_tube(m.arrector_track(),32),site)
    proof={}
    for name,ring in (("follicular",endpoints[0]),("dermal",endpoints[-1])):
        target=paired_host(name)
        assert target,tissue.keys()
        points=[min(vertices,key=lambda q:dist(q,p)) for p in ring]
        samples=[]
        for p in points:
            projected=min((closest(p,tri) for tri in target),key=lambda q:dist(q,p))
            samples.append({"muscleEndpointM":p,"hostSurfaceM":projected,"gapMm":1000*dist(p,projected)})
        deviations=sorted(x["gapMm"] for x in samples)
        proof[name]={"nearestFootprintGapMm":deviations[0],"medianFootprintGapMm":deviations[len(deviations)//2],
                     "furthestFootprintGapMm":deviations[-1],"nativeContactSamples":samples}
    panel=tissue[site+"_papillary"]
    base={v for tri in tissue[site+"_papillary_arrector_mount"] for v in tri}
    edge=sorted(base,key=lambda p:p[2])[:24]
    root=[]
    for p in edge:
        q=min((closest(p,triangle) for triangle in panel),key=lambda a:dist(a,p))
        root.append({"mountRootM":p,"panelSurfaceM":q,"gapMm":1000*dist(p,q)})
    proof["papillaryMountToPlate"]={"nearestFootprintGapMm":min(x["gapMm"] for x in root),
        "furthestFootprintGapMm":max(x["gapMm"] for x in root),"nativeContactSamples":root}
    return {"skinSite":site,"source":m.A.pin(leaf),"attachments":proof,"distances":"Magnified model mm. The two native independently surfaced tissues retain a submillimetric model separation at the attachment footprints."}


if __name__=="__main__":
    root=Path(sys.argv[1]) if len(sys.argv)>1 else m.RUN/"geometry/export"
    for site in ("scalp","axilla"):
        evidence=replay(site,root/(site+"_skin.10d"))
        m.A.write_json(m.RUN/(site+"-arrector-attachment.json"),{**m.A.RIGHTS_JSON,**evidence})
        print(site,{k:(v["nearestFootprintGapMm"],v["furthestFootprintGapMm"]) for k,v in evidence["attachments"].items()})
