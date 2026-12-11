# Copyright (c) 2026 Timothy Charles Holborn
# CC BY-NC-ND 4.0 https://creativecommons.org/licenses/by-nc-nd/4.0/
"""Freeze selected native evidence for the four comparative skin specimens."""
import json
from math import dist
from pathlib import Path
from struct import unpack_from

import author as m
import attachments
import complete as package
import native_cap_audit as audit
import physical as g
import semantics as semantic

A=m.A
C=m.CANON
def read(path):
    return json.loads(Path(path).read_bytes())


def member(scope):
    return "outputs/sections/"+scope+".json"


def qhash(iri):
    value=0xcbf29ce484222325
    for b in iri.encode():
        value=((value^b)*0x100000001b3)&0xffffffffffffffff
    return value&0x0fffffffffffffff


def shape_proof():
    v,_,_,digest=audit.geometry(package.LEAF)
    topology_path=m.RUN/"whole-geometric-screen.json"
    topology=read(topology_path) if topology_path.exists() else {}
    if topology.get("meshSHA256")!=digest:
        topology=audit.screen(package.LEAF)
        A.write_json(topology_path,{**A.RIGHTS_JSON,**topology})
    assert topology["triangles"]>=6000 and topology["properCrossings"]==topology["unbalancedEdges"]==0,topology
    assert set(map(int,topology["edgeMultiplicity"]))=={2},topology
    joints,anchors=m.primary_rig()
    data=A.section_bytes(package.LEAF,16)
    names=A.section_bytes(package.LEAF,8)
    assert data[:4]==b"SKL2" and names[:4]==b"CBLD"
    assert unpack_from("<HH",data,8)==(len(joints),len(anchors))
    for i,(label,parent,_) in enumerate(joints):
        iri=label if label.startswith("urn:") else m.ASSET+"#"+label
        assert unpack_from("<QH",data,32+i*64)==(qhash(iri),65535 if parent is None else parent)
        assert iri.encode() in names
    attachment=[]
    for i,(label,idx,point) in enumerate(anchors):
        off=32+64*(len(joints)+i)
        hid,parent,child=unpack_from("<QHH",data,off)
        a,b=unpack_from("<3f",data,off+16),unpack_from("<3f",data,off+28)
        assert a==b and dist(a,point)<2e-8 and (hid,parent,child)==(qhash(m.ASSET+"#"+label),0,idx)
        gap=min(dist(a,p) for p in v)
        assert gap<.0001,(label,gap)
        attachment.append({"name":label,"nativeEndpointM":a,"nativeEndpointDistanceM":gap})
    samples=[]
    for site,(_,_,thick,_) in m.SITES.items():
        sample_info=[]
        for feature,y0,y1 in m.layer_limits(site):
            top=m.mapped([m.surface_ring(site,feature,y1,1.)],site)[0]
            base=m.mapped([m.surface_ring(site,feature,y0,0.)],site)[0]
            actual_top=[min(v,key=lambda p:dist(p,q)) for q in top[::3]]
            actual_base=[min(v,key=lambda p:dist(p,q)) for q in base[::3]]
            sampled=1000*max(dist(p,q) for us,vs in ((top[::3],actual_top),(base[::3],actual_base)) for p,q in zip(us,vs))
            assert sampled<.1
            thickness=[1000*(a[1]-b[1]) for a,b in zip(actual_top,actual_base)]
            relief=1000*(max(p[1] for p in actual_top)-min(p[1] for p in actual_top))
            sample_info.append({"layer":feature,"thicknessRangeNativeMm":[min(thickness),max(thickness)],
                                "sampledSurfaceReliefMm":relief,"maximumReadbackDistanceMm":sampled})
        samples.append({"site":site,"glabrous":thick,"layers":sample_info})
    evidence=C/"geometry-qualification.json"
    attachment_receipts={}
    for site in ("scalp","axilla"):
        site_leaf=package.X/"regions"/(site+"_skin.10d")
        result=attachments.replay(site,site_leaf)
        assert all(0<item["nearestFootprintGapMm"]<.16 for item in result["attachments"].values()),result
        receipt=C/"review"/(site+"-arrector-native-attachment.json")
        A.write_json(receipt,{**A.RIGHTS_JSON,**result})
        attachment_receipts[site]=A.pin(receipt)
    A.write_json(evidence,{**A.RIGHTS_JSON,"primary":A.pin(package.LEAF),"topology":topology,"registeredLayers":samples,"anchors":attachment,
                  "arrectorAttachmentEvidence":attachment_receipts,
                  "interpretation":"All model distances are in a shared magnified registration chart. The exposed faces intentionally show specimen anatomy in sectional lanes."},overwrite=True)
    return evidence,topology,topology_path


def qualify(scope):
    path=C/"review"/(scope+"-boundary.json")
    if path.exists():
        data=read(path)
        source,field,_=g.source(scope)
        assert data["primary"]==A.pin(package.LEAF) and data["source"]==A.pin(source) and data["field"]==A.pin(field)
        if m.TARGETS[scope]==2:
            site=scope.split("-")[0]
            donor,donor_field,_=g.source(site+"-pacinian-contents")
            intact,intact_field,_=g.source(site+"-pacinian-intact")
            assert [data[k] for k in ("intactTissueSource","intactTissueField","intactCapsuleSource","intactCapsuleField")]==list(map(A.pin,(donor,donor_field,intact,intact_field)))
    else:
        data=g.measure(scope,package.LEAF)
    native=g.descriptor(scope)
    assert data["genuine"]>=350 and data["wallTriangles"]>=200 and len(data["componentCount"])==1,data
    assert data["intactPrimaryCentreDifferenceMm"]<.08 and data["primaryAreaRelativeDifference"]<.03,data
    occupied=m.TARGETS[scope]==2
    A.write_json(path,data)
    proof=A.pin(path)
    res={"site":scope.split("-")[0],"member":member(scope),"sourceSha256":data["source"]["sha256"],
         "mode":"occupied-interface" if occupied else "enclosed","genuineLumenTriangles":data["genuine"],
         "excludedBoundaryTriangles":native["lumen_triangles"]-data["genuine"],"offTargetComponents":0,
         "boundaryComparison":proof,"artifacts":[proof,*map(A.pin,g.source(scope))]}
    if occupied:
        site=scope.split("-")[0]
        assert data["intactTissueTriangles"]>=200 and data["matchedIntactTissueLatticeNodes"]>0
        assert all(z["primaryCentreDifferenceMm"]<.08 for z in data["intactLamellaeAndAxonContours"])
        res.update({"intactPrimarySha256":data["primary"]["sha256"],"intactTissueSection":member(site+"-pacinian-contents"),
            "intactTissueIri":m.CONTENTS,"intactTissueSourceSha256":data["intactTissueSource"]["sha256"],
            "qualifiedIntactTissueTriangles":data["intactTissueTriangles"],"radialDepth":data["radialDepth"],
            "cutawayReceipt":proof,"intactRegistrationEvidence":proof,
            "sameCoordinateInterfaceProof":"Centroids are accepted only in an odd parity of the exact removed lamellar-material loops. The intact specimen and populated local section retain the same contours and an independent signed negative tissue lattice."})
        res["artifacts"].extend(A.pin(file) for mode in ("intact","contents") for file in g.source(site+"-pacinian-"+mode))
    return res


def freeze():
    geometry,top,top_path=shape_proof()
    assert A.sha(package.PRIMARY)==A.sha(package.STRICT)
    assert read(C/"verify-native.json")["overall_technical_status"]=="pass"
    model=read(C/"model-validation.json")["response"]["result"]
    assert (model.get("structuredContent") or json.loads(model["content"][0]["text"]))["status"]=="pass"
    cases={i:[] for i in range(3)}
    for scope,i in m.TARGETS.items():
        cases[i].append(qualify(scope))
    junction_path=C/"review/axillary-apocrine-follicular-outlet.json"
    if junction_path.exists():
        junction_result=read(junction_path)
        assert junction_result["sameCoordinatePrimary"]==A.pin(package.LEAF)
        assert [junction_result[k] for k in ("source","field","descriptor")]==list(map(A.pin,g.source("axilla-junction")))
        assert junction_result["physicalWallCrossings"]==0 and junction_result["minimumPositiveDistanceM"]>0
    else:
        junction_result=g.junction_route(package.LEAF)
    A.write_json(junction_path,junction_result)
    cases[1][-1]["nativeApocrineOutlet"]=A.pin(junction_path)
    cases[1][-1]["artifacts"].extend((A.pin(junction_path),*map(A.pin,g.source("axilla-junction"))))
    targets={iri:{**cases[i][0],"counterparts":cases[i][1:]} for i,iri in enumerate(m.CAVITIES)}
    planes={key:{"member":member(key),"reason":"Exact named whole-specimen comparison. Distinct registered regional sources carry the individually qualified anatomical targets."}
            for key,_ in m.PLANES}
    sections={}
    for path in (package.X/"sections").glob("*.json"):
        key=path.stem
        leaf=package.LEAF if key in planes else package.X/(m.stem(key)+".10d")
        data=read(path)
        assert A.sha(leaf)==data["source_sha256"]
        if key in planes:
            assert data["cut_wall_triangles"]>=200,(key,data)
        sections[key]={"member":member(key),"sourceMember":"outputs/"+leaf.name,"sourceSha256":A.sha(leaf),
         "plane":data["plane_abcd"],"wallTriangles":data["cut_wall_triangles"],"lumenTriangles":data["lumen_triangles"],"pickGroups":data["pick_groups"]}
    report=C/"target-and-plane-qualification.json"
    A.write_json(report,{**A.RIGHTS_JSON,"targetReviews":targets,"planeReviews":planes,"nativeSections":sections})
    files={"leaf":A.pin(package.LEAF),"field":A.pin(package.FIELD),"bundle":A.pin(package.PRIMARY),
         "structureVault":A.pin(C/(m.SLUG+".q42")),"elementVault":A.pin(C/"element.q42")}
    views={key:A.pin(package.PREVIEW/(label+"-view-assumed.png")) for key,label in (
         ("front","front"),("side","side"),("threeQuarter","three-quarter"))}
    receipts=[A.pin(path) for path in (geometry,report,C/"model-validation.json",C/"parameter-ledger.json",
        C/"semantic-parity.json",C/"source-register.json",C/"hmc-member-evidence.json",C/"verify-native.json",
        package.PREVIEW/"review-receipt.json",*sorted((C/"review").glob("*.json")))]
    row={"job":m.JOB,"assetId":m.ASSET,"producer":m.PRODUCER,"scope":semantic.SCOPE,"openScope":semantic.OPEN,
            "mode":"repaired","packageRoot":str(m.HERE),"files":files,"strictHmc":A.pin(package.STRICT),
            "threeViews":views,"reviewEvidence":receipts}
    selection=m.HERE/"selection.json"
    A.write_json(selection,{**A.RIGHTS_JSON,"schema":"qualia.anatomy.wave82.selection/v1","rows":[row]},overwrite=True)
    refs=[A.pin(selection),row["strictHmc"],*files.values(),*views.values(),*receipts]
    for siblings in cases.values():
        for entry in siblings:
            refs.extend(entry["artifacts"])
    for path in (Path(__file__),C/"source.vibe",C/"repack.vibe",top_path,
                 m.RUN/"geometry/export/whole.10d",*package.X.rglob("*"),*(C/"supplementary").rglob("*")):
        if path.is_file():
            refs.append(A.pin(path))
    result={**A.RIGHTS_JSON,"schema":"qualia.anatomy.producer-handoff/v1","job":m.JOB,"assetId":m.ASSET,"producer":m.PRODUCER,
        "candidateRun":"canonical","geometryAttempt":m.RUN.name,"hmc":str(package.PRIMARY),"candidateMember":"outputs/"+package.LEAF.name,
        "fieldMember":"outputs/"+package.FIELD.name,"meshTriangleCount":top["triangles"],"reopenMatch":True,
        "scope":semantic.SCOPE,"openScope":semantic.OPEN,"targetReviews":targets,"planeReviews":planes,"sections":sections,
        "artifacts":list({ref["path"]:ref for ref in refs}.values())}
    print(A.write_json(m.HERE/"producer-handoff.json",result),flush=True)


if __name__=="__main__":
    freeze()
