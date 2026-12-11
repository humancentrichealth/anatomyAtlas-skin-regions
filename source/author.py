# Copyright (c) 2026 Timothy Charles Holborn
# CC BY-NC-ND 4.0 https://creativecommons.org/licenses/by-nc-nd/4.0/
"""Native registered skin microanatomy. Geometry uses model millimetres."""
from concurrent.futures import ThreadPoolExecutor
from importlib.util import spec_from_file_location,module_from_spec
from math import copysign,cos,exp,pi,sin,sqrt
import os
from pathlib import Path
import sys

HERE=Path(__file__).resolve().parent
PROD=HERE.parent.parent
GOLD=PROD/"anatomy-wave59/dig-enteric-wall-r2/author.py"
HIST=PROD/"anatomy-wave64/skin-five-layer-r2"
def load(name,path):
    spec=spec_from_file_location(name,path)
    obj=module_from_spec(spec)
    sys.path.insert(0,str(path.parent))
    try:
        spec.loader.exec_module(obj)
    finally:
        sys.path.pop(0)
    return obj


historical=load("gold_skin",HIST/"author.py")
support=load("w80_tissue_support",PROD/"anatomy-wave80/musc-head-neck-complete-r3/author.py")
A=support.A
W=support.W
W.HERE=HERE
ASSET="urn:qualia:anatomy:medical-atlas:integument:adult-reference:adult-comparative-glabrous-palmar-plantar-and-hirsute-scalp-trunk-five-layer-integument-pilosebaceous-eccrine-apocrine-and-mechanoreceptor-corpuscles-skl2:r3"
SLUG=ASSET.split(":")[-2]
JOB="SKIN-REGIONS"
PRODUCER="w82-p3-skin-glabrous-hirsute-regions"
RUN=HERE/os.environ.get("W82_P3_NATIVE","native-a")
CANON=HERE/"canonical"
CAVITIES=tuple(ASSET+"#"+x for x in ("pilosebaceous-follicular-infundibular-canal-lumen",
 "eccrine-apocrine-coiled-sudoriferous-duct-lumen","pacinian-lamellar-perineurial-capsule-cleft"))
WALL=ASSET+"#skin-and-appendage-tissues"
CONTENTS=ASSET+"#intact-pacinian-lamellae-intermediate-layer-axon"
NEUTRAL=ASSET+"#unassigned-multiple-compartments"
SITES={"palm":(-43.,34.,True,23.5),"sole":(43.,34.,True,27.2),
       "scalp":(-43.,-38.,False,15.0),"axilla":(43.,-38.,False,15.5)}
PLANES=(("sagittal-glabrous-versus-hirsute-strata",(1,0,0,.043)),
        ("coronal-pilosebaceous-arrector-eccrine-unit",(0,0,1,.0232)),
        ("axial-papillary-dermal-ridges-meissner-pacinian",(0,1,0,-.00775)))
TARGETS={"scalp-follicle":0,"axilla-follicle":0,
         "palm-eccrine":1,"sole-eccrine":1,"scalp-eccrine":1,"axilla-eccrine":1,"axilla-apocrine":1,
         "palm-pacinian-interface":2,"sole-pacinian-interface":2}


def draft():
    return support.draft()


def xyz(coords):
    return "["+",".join(A.fmt(x) for x in coords)+"]"


def mapped(rings,site):
    x,z,_,_=SITES[site]
    return [[(.001*(a+x),.001*b,.001*(c+z)) for a,b,c in ring] for ring in rings]


def loft(rows,key,rings,site,caps=True):
    return support.loft(rows,key,mapped(rings,site),caps)


def merge(rows,key,children):
    return support.merge(rows,key,children)


def nested_parts(rows,key,site,outer,inner):
    outside=loft(rows,key+"_external",outer,site)
    inside=loft(rows,key+"_internal",[r[::-1] for r in inner],site)
    return outside,inside


def nested(rows,key,site,outer,inner):
    return merge(rows,key,nested_parts(rows,key,site,outer,inner))


def sleeve_parts(rows,key,site,outside,inside):
    outer=loft(rows,key+"_outer",outside,site,False)
    inner=loft(rows,key+"_inner",[r[::-1] for r in inside],site,False)
    start=loft(rows,key+"_start_rim",[inside[0],outside[0]],site,False)
    end=loft(rows,key+"_end_rim",[outside[-1],inside[-1]],site,False)
    return outer,inner,start,end


def sleeve(rows,key,site,outside,inside):
    return merge(rows,key,sleeve_parts(rows,key,site,outside,inside))


def planar_ring(y,x,z,rx,rz,n=48):
    return [(x+rx*cos(2*pi*i/n),y,z+rz*sin(2*pi*i/n)) for i in range(n)]


def rounded_body(x,y,z,rx,ry,rz,n=48,levels=18,relief=0.):
    rings=[]
    for i in range(levels):
        u=-.997+1.994*i/(levels-1)
        r=sqrt(1-u*u)
        rings.append([(x+rx*r*cos(2*pi*j/n)*(1+relief*cos(6*pi*j/n)*r),
                        y+ry*u,z+rz*r*sin(2*pi*j/n)) for j in range(n)])
    return rings


def layer_limits(site):
    _,_,thick,height=SITES[site]
    if thick:
        return (("hypodermis",-38.,-19.),("reticular",-18.84,2.8),("papillary",2.94,10.7),
                ("viable-epidermis",10.84,16.25),("lucidum",16.39,17.24),("corneum",17.38,height))
    return (("hypodermis",-38.,-18.),("reticular",-17.86,4.0),("papillary",4.14,10.7),
            ("viable-epidermis",10.84,height-1.02),("corneum",height-.88,height))


def surface_ring(site,label,y,f):
    thick=SITES[site][2]
    ring=[]
    for t in (2*pi*i/36 for i in range(36)):
        u,v=cos(t),sin(t)
        x=(28.4-1.0*cos(pi*f)**2)*copysign(abs(u)**.39,u)
        z=-8.9+(10.6-.48*cos(pi*f)**2)*copysign(abs(v)**.43,v)
        w=.82*cos(.48*x+.074*z+.23*sin(.25*z))+.24*cos(.96*x-.19*z)
        bump=(2.9 if thick else .78)*w
        if label=="papillary":
            terrain=bump*f
        elif label=="viable-epidermis":
            terrain=bump*(1-f)
        elif label=="corneum":
            terrain=(1.05 if thick else .19)*w*f
        else:
            terrain=0.
        ring.append((x,y+terrain,z))
    return ring


def layers(rows,site):
    output=[]
    for label,base,top in layer_limits(site):
        native=label.replace("-","_")
        rings=[surface_ring(site,label,base+(top-base)*f,f) for f in (0,.32,.67,1)]
        output.append(loft(rows,site+"_"+native,rings,site))
    return output


def guide_tube(stations,n=32,add=0.):
    rings=[]
    u=None
    for i,(*point,r) in enumerate(stations):
        a=stations[max(0,i-1)][:3]
        b=stations[min(len(stations)-1,i+1)][:3]
        t=support.normal(support.sub(b,a))
        if u is None:
            direction=(0,0,1) if abs(t[2])<.90 else (0,1,0)
            u=support.normal(support.cross(t,direction))
        else:
            dot=sum(x*y for x,y in zip(t,u))
            u=support.normal(tuple(a-dot*b for a,b in zip(u,t)))
        v=support.cross(u,t)
        rings.append([tuple(x+(r+add)*(a*cos(2*pi*j/n)+b*sin(2*pi*j/n)) for x,a,b in zip(point,u,v)) for j in range(n)])
    return rings


def coil_path(site,apocrine=False):
    top=SITES[site][3]
    origin_x=27.0 if apocrine else (14 if SITES[site][2] else 15.)
    origin_z=26.3 if apocrine else 13.0
    low=-24.1 if apocrine else -21.8
    nturn=2.05 if apocrine else 2.45
    pitch=6.7 if apocrine else 5.5
    radius=5.1 if apocrine else 6.4
    inner=1.65 if apocrine else 1.15
    stations=[]
    for j in range(28):
        f=j/27
        theta=2*pi*nturn*f
        rho=radius*(1-.34*max(0,(f-.70)/.30)**2)
        stations.append((origin_x+rho*cos(theta),low+pitch*nturn*f,origin_z+rho*sin(theta),inner*(1+.11*sin(theta*.53))))
    start=stations[-1]
    previous=stations[-2]
    velocity=support.normal(support.sub(start[:3],previous[:3]))
    lead=tuple(a+4.6*b for a,b in zip(start,velocity))
    def extend(destination,approach):
        for i in range(1,9):
            t=i/8
            s=1-t
            point=tuple(s**3*a+3*t*s*s*b+3*t*t*s*c+t**3*d for a,b,c,d in zip(start,lead,approach,destination))
            stations.append((*point,start[3]+(destination[3]-start[3])*t))
    if apocrine:
        extend((21.5,-4.0,29.4,1.42),(24.5,-6.43,30.1))
        stations.extend(((16.6,-1.0,26.5,1.36),(12.9,2.0,23.5,1.28),(11.7,4.5,19.6,1.20),
                         (12.4,6.6,16.2,1.16),(11.5,8.2,13.8,1.14),(9.7,9.0,12.9,1.13),(7.3,9.05,12.9,1.13)))
    else:
        x=origin_x+(5.3 if site=="axilla" else 0.)
        extend((x-.2,.30,9.6,1.13),(x-1.1,-3.6,7.9))
        stations.extend(((x,6.3,14.7,1.08),(x+.15,14.5,14.9,.91),(x+.35,top+.4,15.1,.78)))
    return stations


def sweat(rows,site,mode,as_parts=False):
    is_apo=mode=="apocrine"
    pts=coil_path(site,is_apo)
    thickness=.94 if is_apo else .75
    n=24 if is_apo else 18
    parts=sleeve_parts(rows,site+"_"+mode,site,guide_tube(pts,n,thickness),guide_tube(pts,n))
    return parts if as_parts else merge(rows,site+"_"+mode,parts)


def follicle_profiles(site,offset=0.,depth_offset=0.):
    top=SITES[site][3]
    t=1. if site=="scalp" else .88
    return [(x+offset,y+depth_offset,12.8+z,t*r,tr) for x,y,z,r,tr in (
        (-7.5,-21.8,0.,2.1,2.05),(-7.3,-19.2,0.,4.0,3.8),(-6.7,-15.4,0.,4.65,4.4),
        (-5.1,-10.2,0.,3.65,3.45),(-3.7,-4.,0.,3.72,3.46),(-2.2,3.7,0.,3.90,3.68),
        (-.9,7.5,0.,4.15,3.85),(.05,10.5,0.,4.42,4.11),(1.2,top+.02,.17,3.7,3.6))]


def blind_sleeve(rows,key,site,outside,inside):
    def centre_ring(ring):
        return [tuple(sum(v[i] for v in ring)/len(ring) for i in range(3))]*len(ring)
    outer=loft(rows,key+"_external",outside,site,False)
    inside=[r[::-1] for r in inside]
    inner=loft(rows,key+"_internal",inside,site,False)
    tip1=collapse(rows,key+"_external_base",[centre_ring(outside[0]),outside[0]],site)
    tip2=collapse(rows,key+"_internal_base",[centre_ring(inside[0]),inside[0]],site)
    lip=loft(rows,key+"_surface_lip",[outside[-1],inside[-1][::-1]],site,False)
    rows.extend(A.as_mesh(key,(outer,inner,tip1,tip2,lip)))
    return key


def follicle(rows,site,offset=0.,tag=""):
    records=follicle_profiles(site,offset)
    base=site+"_follicle"+tag
    n=48 if site=="axilla" else 32
    exterior=[planar_ring(y,x,z,a+1.14,b+1.14,n) for x,y,z,a,b in records]
    interior=[planar_ring(y+(1.03 if i==0 else 0.),x,z,a,b,n) for i,(x,y,z,a,b) in enumerate(records)]
    wall=blind_sleeve(rows,base,site,exterior,interior)
    shaft=[]
    for i,(x,y,z,a,_) in enumerate(records):
        shaft.append((x+.1,y+1.24 if i==0 else y,z+.08,1.06 if i<6 else .96))
    x,y,z,_=shaft[-1]
    shaft.extend(((x+1.4,y+6.3,z+.8,.88),(x+3.2,y+13,z+1.9,.62),(x+4.4,y+19,z+2.8,.24)))
    hair=loft(rows,site+"_hair_shaft"+tag,guide_tube(shaft,32),site)
    return wall,hair


def matched_ring(previous,portal):
    return min((order[i:]+order[:i] for order in (portal,portal[::-1]) for i in range(len(portal))),
               key=lambda ring:sum(sum((a-b)**2 for a,b in zip(x,y)) for x,y in zip(previous,ring)))


def collapse(rows,key,rings,site):
    mesh=loft(rows,key+"_ruled",rings,site,False)
    rows.append(f'let {key}=capability.invoke("hypermedia.manifold.realize_instances",{{instances:{{prototype:{mesh},points:[[0,0,0]]}}}});')
    return key


def axillary_junction(rows):
    """Build a continuous branched follicle/duct wall with an actual side ostium."""
    site="axilla"
    profile=follicle_profiles(site)
    pieces=[]
    outlets={}
    for name,margin in (("outer",1.14),("inner",0.)):
        ring=[planar_ring(y+(1.03 if i==0 and name=="inner" else 0.),x,z,a+margin,b+margin)
              for i,(x,y,z,a,b) in enumerate(profile)]
        flip=lambda r: r if name=="outer" else r[::-1]
        yslot=6
        arcs=list(range(6,44))
        portal=[i%48 for i in range(43,55)]
        pieces.append(loft(rows,"axillary_follicle_"+name+"_below", [flip(r) for r in ring[:yslot+1]],site,False))
        a,b=[flip([r[k] for k in arcs]) for r in ring[yslot:yslot+2]]
        pieces.append(collapse(rows,"axillary_follicle_"+name+"_beside",
                  [[a[0],*a,a[-1],a[0]],[a[0],*b,a[-1],a[0]]],site))
        pieces.append(loft(rows,"axillary_follicle_"+name+"_above",[flip(r) for r in ring[yslot+1:]],site,False))
        x,y,z,_,_=profile[0]
        if name=="inner":
            y+=1.03
        pieces.append(collapse(rows,"axillary_follicle_"+name+"_blind_tip",
                  [flip([(x,y,z)]*48),flip(ring[0])],site))
        duct=guide_tube(coil_path(site,True),24,.94 if name=="outer" else 0.)
        axial=[ring[yslot][k] for k in portal]+[ring[yslot+1][k] for k in reversed(portal)]
        joined=matched_ring(duct[-1],axial)
        pieces.append(loft(rows,"axillary_apocrine_"+name+"_junction",[flip(r) for r in (*duct,joined)],site,False))
        outlets[name]=(ring[-1],duct[0])
    pieces.append(loft(rows,"axillary_surface_ostium_lip",[outlets["outer"][0],outlets["inner"][0]],site,False))
    pieces.append(loft(rows,"axillary_secretory_crop_lip",[outlets["inner"][1],outlets["outer"][1]],site,False))
    rows.extend(A.as_mesh("axillary_glandular_junction",pieces))
    return "axillary_glandular_junction"


def pilosebaceous_helpers(rows,site,offset=0.):
    parts=[]
    for i,(x,y,z) in enumerate(((-9.6,5.5,18.0),(-10.4,8.5,17.6),(-9.8,11.45,18.45),(-8.05,8.6,20.05))):
        parts.append(loft(rows,site+"_sebaceous_acinus_"+str(i),rounded_body(x+offset,y,z,1.3,1.22,1.21,18,9,.08),site))
    points=[(-8.6+offset,8.9,17.25,.43),(-8.15+offset,8.9,17.05,.39),(-7.8+offset,8.8,16.75,.34)]
    parts.append(loft(rows,site+"_sebaceous_excretory_bridge",guide_tube(points,24),site))
    p=arrector_track(offset)
    parts.append(loft(rows,site+"_arrector",guide_tube(p,32),site))
    support_patch=[(-13.75,9.75,1.52,.49,.37),(-13.15,9.78,5.0,.83,.46),(-12.70,9.8,10.5,.79,.41),
                   (-12.70,9.86,14.9,.60,.34),(-13.20,10.08,17.4,.57,.32),
                   (-13.52,10.10,18.75,.54,.32),(-13.72,10.10,19.18,.44,.23)]
    parts.append(loft(rows,site+"_papillary_arrector_mount",support.profile_rings(support_patch,24,(0,0,1)),site))
    return parts


def arrector_track(offset=0.):
    return [(-6.95+offset,-8.5,16.96,.16),(-7.5+offset,-7.6,18.38,.37),(-9.2+offset,-3.4,20.8,.91),
            (-11.7+offset,2.1,20.2,.94),(-12.95+offset,8.2,20.15,.58),
            (-13.53+offset,9.49,18.18,.22)]


def pore_host(rows,site,kind,offset=0.,tag=""):
    """Retained local layer collars around real surface ostia in the dissection lane."""
    if kind=="follicle":
        stations=follicle_profiles(site,offset)
    else:
        stations=[(x,y,z,r,r) for x,y,z,r in coil_path(site) if y>=.19]

    def ring(y,outer):
        first,second=next(((a,b) for a,b in zip(stations,stations[1:]) if a[1]<=y<=b[1]),(stations[-2],stations[-1]))
        f=max(0.,min(1.,(y-first[1])/(second[1]-first[1])))
        x,_,z,r,s=[a+f*(b-a) for a,b in zip(first,second)]
        if kind=="follicle":
            depth=1.37
            ret=2.2
        else:
            depth=1.00
            ret=2.90
        extra=depth+(ret if outer else 0.)
        return planar_ring(y,x,z,r+extra,s+extra,18)

    parts=[]
    for layer,lo,high in layer_limits(site):
        if layer in ("hypodermis","reticular","papillary"):
            continue
        if site=="axilla" and kind=="follicle" and layer=="viable-epidermis":
            lo=max(lo,11.78)
        lo=max(lo,.30 if kind=="eccrine" else 2.9)
        if high-lo<=.1:
            continue
        y=(lo,high)
        key=site+"_"+kind+"_host_"+layer.replace("-","_")+tag
        parts.extend(sleeve_parts(rows,key,site,[ring(a,True) for a in y],[ring(a,False) for a in y]))
    return parts


def pacinian(site,factor):
    y=-28. if site=="palm" else -29.
    a,b,c=(7.3,10.1,6.6) if site=="palm" else (8.05,10.3,7.25)
    return rounded_body(-14,y,13.5,a*factor,b*factor,c*factor,24,9)


def corpuscle(rows,site,mode,as_parts=False):
    stem=site+"_pacinian"
    if mode=="interface":
        return nested(rows,stem+"_dissection",site,pacinian(site,1.),pacinian(site,.91))
    contents=[piece for i,(a,b) in enumerate(((.84,.78),(.70,.64),(.57,.51),(.45,.39)))
              for piece in nested_parts(rows,stem+"_outer_lamella_"+str(i),site,pacinian(site,a),pacinian(site,b))]
    core=nested_parts(rows,stem+"_inner_core",site,pacinian(site,.32),pacinian(site,.16))
    y=-28. if site=="palm" else -29.
    axon=loft(rows,stem+"_unbranched_axon",rounded_body(-14,y,13.5,.47,1.48,.42,22,11),site)
    contents.extend((*core,axon))
    if mode=="contents":
        return merge(rows,stem+"_contents",contents)
    external=nested_parts(rows,stem+"_capsule",site,pacinian(site,1.),pacinian(site,.91))
    pieces=(*external,*contents)
    return pieces if as_parts else merge(rows,stem+"_intact",pieces)


def fat_and_septa(rows,site):
    xz=((-25,7.8),(-12,9.6),(1.8,9.),(11.5,6.5),(21.,6.3),(10.5,20.3),(25.3,20.5))
    if SITES[site][2]:
        xz=((-26,10.),(-3.5,10.),(6.2,9.),(25,8.1),(-26,20.),(-3.1,20.0),(23.0,20.8))
    parts=[]
    for i,(x,z) in enumerate(xz):
        parts.append(loft(rows,site+"_adipose_"+str(i),rounded_body(x,-33.7,z,3.3,3.9,2.55,16,8,.10),site))
    for i,(x,z) in enumerate(((-33.5,4.45),(3.1,18.1),(29,10.2))):
        parts.append(loft(rows,site+"_retinaculum_"+str(i),[planar_ring(y,x+.45*sin(y*.15),z,a,b,28)
            for y,a,b in ((-39.9,.55,3.2),(-35,.49,3.25),(-30,.59,3.2),(-24,.62,3.0),(-18.6,.38,2.5))],site))
    return parts


def meissner(rows,site):
    parts=[]
    for i,x in enumerate((-26.,-16.3,-9.0,1.5)):
        base=8.0+.9*cos(.48*x)
        rings=[]
        for j in range(14):
            f=j/13
            y=base-2.35+4.7*f
            taper=(.18+.82*sin(pi*f)**.62)
            stripe=1+.19*cos(10*pi*f)
            rings.append(planar_ring(y,x,6.65,1.90*taper*stripe,1.60*taper*stripe,16))
        parts.append(loft(rows,site+"_meissner_"+str(i),rings,site))
        outer=[planar_ring(y,x,6.65,a,b,20) for y,a,b in ((base-2.65,2.5,2.4),(base-.4,2.7,2.45),(base+1.0,2.64,2.4),(base+2.7,2.4,2.2))]
        inner=[planar_ring(y,x,6.65,a,b,20) for y,a,b in ((base-2.65,2.03,1.73),(base-.4,2.39,2.04),(base+1.0,2.32,2.01),(base+2.7,2.03,1.72))]
        parts.extend(sleeve_parts(rows,site+"_papilla_"+str(i),site,outer,inner))
    return parts


def gross(rows):
    specimens=[]
    for site in SITES:
        components=[*layers(rows,site),*fat_and_septa(rows,site),*sweat(rows,site,"eccrine",True),*pore_host(rows,site,"eccrine")]
        if SITES[site][2]:
            components.extend((*corpuscle(rows,site,"intact",True),*meissner(rows,site)))
        else:
            follicle_wall,hair=follicle(rows,site)
            components.extend((hair,*pilosebaceous_helpers(rows,site),*pore_host(rows,site,"follicle")))
            if site=="scalp":
                components.append(follicle_wall)
                components.extend(follicle(rows,site,-18.8,"_lateral"))
                components.extend(follicle(rows,site,-34.7,"_far"))
            else:
                components.append(axillary_junction(rows))
        specimens.append(merge(rows,site+"_skin",components))
    return merge(rows,"whole",specimens)


def primary_rig():
    nodes=[("cutaneous-site-chart",None,(0,0,0,0))]
    anchors=[]
    for site in SITES:
        parent=len(nodes)
        nodes.append((site,0,(0,0,0,0)))
        if SITES[site][2]:
            nodes.extend(((site+"-pacinian",parent,(.10,.10,-.04,.04)),(site+"-meissner",parent,(.12,.12,-.06,.06))))
            anchors.append((site+"-pacinian-core-end",parent+1,mapped(pacinian(site,.32),site)[0][0]))
        else:
            nodes.append((site+"-arrector",parent,(.19,.19,-.08,.08)))
            ends=mapped(guide_tube(arrector_track(),32),site)
            for i,key in ((0,"follicular"),(-1,"superficial-dermal")):
                anchors.append((site+"-arrector-"+key+"-insertion",parent+1,ends[i][0]))
    nodes.extend((iri,0,(0,0,0,0)) for iri in CAVITIES)
    return nodes,anchors


def rig(rows):
    items,anchors=primary_rig()
    joints=[]
    for label,parent,limits in items:
        uri=label if label.startswith("urn:") else ASSET+"#"+label
        link="" if parent is None else f"parent:{parent},"
        joints.append(f'{{iri:"{uri}",{link}swing_twist_rad:{xyz(limits)},solver_regime:0,epistemic_tier:6,observation_method:0,confidence_q8:158,flags:0,provenance_assertion_idx:0}}')
    closures=[]
    for label,joint,position in anchors:
        loc=xyz(position)
        closures.append(f'{{iri:"{ASSET}#{label}",joint_a:0,joint_b:{joint},closure_type:0,anchor_a_m:{loc},anchor_b_m:{loc},'
                        'stiffness_n_m:7.5,damping_n_s_m:0.34,rest_angle_rad:0.0,tolerance_m:0.0001,provenance_word:0}')
    rows.append('let rigged=capability.invoke("hypermedia.kinetics.compile_skl2_rig",{source:sealed.asset,joints:['+
                ",".join(joints)+'],loop_closures:['+",".join(closures)+']});')


def cut(scope):
    site,kind,*_=scope.split("-")
    if kind=="follicle":
        return (0,1,0,-.01228 if site=="axilla" else -.0093)
    if kind=="pacinian":
        return (0,1,0,.0282 if site=="palm" else .0292)
    if kind=="apocrine":
        return (0,1,0,-.00485)
    return (0,1,0,-.00965)


def stem(scope):
    return SLUG if scope=="whole" else scope+"-registered"


def field(scope):
    rows=draft()
    tissue=WALL
    cavity=NEUTRAL
    refinement=""
    if scope=="whole":
        mesh=gross(rows)
        planes=PLANES
    elif scope=="axilla-junction":
        _,shaft=follicle(rows,"axilla")
        mesh=merge(rows,"axilla_junction_witness",(axillary_junction(rows),shaft))
        planes=((scope,(0,1,0,-.00875)),)
        refinement=",refinement_bounds:[[0.038,0.001,-0.031],[0.059,0.017,-0.010]]"
    else:
        site,kind,*tail=scope.split("-")
        mode="".join(tail)
        if scope in TARGETS:
            cavity=CAVITIES[TARGETS[scope]]
        if kind=="follicle":
            mesh=merge(rows,site+"_pilosebaceous_local",follicle(rows,site))
        elif kind=="pacinian":
            mesh=corpuscle(rows,site,mode)
            if mode=="contents":
                tissue=CONTENTS
        else:
            mesh=sweat(rows,site,kind)
            x,z,_,_=SITES[site]
            cx=14 if SITES[site][2] else 15
            yy=9.65
            if kind=="apocrine":
                cx,yy=8.3,4.85
            box=[((x+cx-6)*.001,(yy-3)*.001,(z+8)*.001),((x+cx+6)*.001,(yy+3)*.001,(z+21)*.001)]
            refinement=",refinement_bounds:["+",".join(map(xyz,box))+"]"
        planes=((scope,cut(scope)),)
    rows.append(f'let sealed=capability.invoke("hypermedia.manifold.seal_sdf_brick_10d",{{mesh:{mesh},entity_iri:"{ASSET}",wall_iri:"{tissue}",lumen_iri:"{cavity}",resolution:{56 if scope=="whole" else 48},padding:0.003,narrow_band_voxels:4.0{refinement}}});')
    asset="sealed.asset"
    if scope=="whole":
        rig(rows)
        asset="rigged.container_10d"
    entries={stem(scope)+".10d":asset,stem(scope)+".sdfb":"sealed.field"}
    for i,(name,plane) in enumerate(planes):
        rows.append(f'let cut_{i}=capability.invoke("hypermedia.manifold.configure_interactive_cutaway",{{source:{asset},plane_abcd:{xyz(plane)}}});')
        entries["sections/"+name+".json"]=f"cut_{i}.descriptor"
    return W.produce(RUN/("field-"+scope),A.file_bank(rows,entries))


def raw():
    rows=draft()
    mesh=gross(rows)
    entries={}
    for key in ("whole",*(site+"_skin" for site in SITES)):
        rows.append(f'let {key}_asset=capability.invoke("hypermedia.manifold.compile_10d",{{mesh:{key},entity_iri:"{ASSET}#{key}"}});')
        entries[key+".10d"]=key+"_asset"
    return W.produce(RUN/"geometry",A.file_bank(rows,entries))


SCOPES=tuple(TARGETS)+("palm-pacinian-contents","palm-pacinian-intact","sole-pacinian-contents","sole-pacinian-intact","axilla-junction")

if __name__=="__main__":
    if "probe" in sys.argv:
        print(raw(),flush=True)
    if "field" in sys.argv:
        scopes=sys.argv[sys.argv.index("field")+1:] or SCOPES
        with ThreadPoolExecutor(max_workers=3) as pool:
            for result in pool.map(field,scopes):
                print(result,flush=True)
