# Copyright (c) 2026 Timothy Charles Holborn
# CC BY-NC-ND 4.0 https://creativecommons.org/licenses/by-nc-nd/4.0/
"""Live paired terminology readbacks and scoped comparative skin semantics."""
import json
from pathlib import Path
import author as m

A=m.A
C=m.CANON
NS=A.NS
PREFIX=f"""@prefix a: <{NS}> .
@prefix dct: <http://purl.org/dc/terms/> .
@prefix rdfs: <http://www.w3.org/2000/01/rdf-schema#> .
@prefix sh: <http://www.w3.org/ns/shacl#> .
"""
PRIOR="urn:qualia:anatomy:medical-atlas:integument:adult-reference:adult-five-layer-integument-epidermis-dermis-hypodermis-retinacula-cutis-and-eccrine-pilosebaceous-lumens:r2"
SCOPE="Four magnified adult regional skin preparations show glabrous palm and plantar sole, terminal-hair scalp, and apocrine-bearing axillary trunk skin. The five tissue regions, site-specific epidermal stratification, regional pilosebaceous and sweat apparatus, and superficial/deep mechanoreceptor motifs occupy shared registered section charts."
OPEN="This is a synthetic histology comparison with selectively opened exposure lanes and enlarged fine anatomy for native sectioning. Small preparation gaps remain at the measured arrector attachments and where the local papillary patches reach the reference plates. The Pacinian target is an occupied, registered lab dissection that separates lamellar tissue from actual residual fluid/matrix intervals. Quantitative histomorphometry, cellular identity, mechanotransduction calibration, secretion dynamics and clinical applicability remain pending."
LITERATURE=(
 ("https://pmc.ncbi.nlm.nih.gov/articles/PMC5738372/","Regional human skin OCT morphology and native glabrous layer contrast"),
 ("https://pubmed.ncbi.nlm.nih.gov/17535227/","Serial histology of axillary sweat units"),
 ("https://pubmed.ncbi.nlm.nih.gov/13641121/","Native human axillary apocrine fine structure"),
 ("https://pmc.ncbi.nlm.nih.gov/articles/PMC7163795/","Human digital Meissner capsule histology"),
 ("https://pmc.ncbi.nlm.nih.gov/articles/PMC2224036/","Pacinian lamellar architecture and interlamellar spaces"),
 ("https://pmc.ncbi.nlm.nih.gov/articles/PMC12092412/","Human sensory corpuscle layers and axonal relationships"))
LABELS={"palm":"Glabrous palmar skin","sole":"Glabrous plantar sole skin","scalp":"Hirsute scalp skin",
        "axilla":"Apocrine-bearing skin of the axillary fold"}
REFERENCES=(
 (("palm","sole"),"fma","67815","Glabrous skin","broader"),
 (("palm",),"uberon","0013777","skin of palm of manus","regional"),
 (("sole",),"uberon","0013778","skin of sole of pes","regional"),
 (("scalp",),"fma","24757","Skin of scalp","regional"),
 (("scalp",),"uberon","8300000","skin of scalp","regional"),
 (("axilla",),"fma","0323833","Skin of axillary fold","regional"),
 (("axilla",),"uberon","0009472","axilla","enclosing"),
 (("palm-lucidum","sole-lucidum"),"fma","70540","Stratum lucidum of epidermis","broader"),
 (("palm-lucidum","sole-lucidum"),"uberon","0002071","stratum lucidum of epidermis","broader"),
 (("scalp-follicle","axilla-follicle"),"fma","70660","Hair follicle","broader"),
 (("scalp-follicle","axilla-follicle"),"uberon","0002073","hair follicle","broader"),
 (("palm-eccrine","sole-eccrine","scalp-eccrine","axilla-eccrine"),"fma","59154","Eccrine sweat gland","broader"),
 (("palm-eccrine","sole-eccrine","scalp-eccrine","axilla-eccrine"),"uberon","0000423","eccrine sweat gland","broader"),
 (("axilla-apocrine",),"fma","59155","Apocrine sweat gland","broader"),
 (("axilla-apocrine",),"uberon","0000382","apocrine sweat gland","broader"),
 (("scalp-sebaceous","axilla-sebaceous"),"fma","59160","Sebaceous gland","broader"),
 (("scalp-sebaceous","axilla-sebaceous"),"uberon","0001821","sebaceous gland","broader"),
 (("palm-meissner","sole-meissner"),"fma","83605","Meissner's corpuscle","broader"),
 (("palm-meissner","sole-meissner"),"uberon","0012450","Meissner's corpuscle","broader"),
 (("palm-pacinian","sole-pacinian"),"fma","83604","Pacinian corpuscle","broader"),
 (("palm-pacinian","sole-pacinian"),"uberon","0003719","Pacinian corpuscle","broader"),
)


def query(vault,text):
    return json.loads(m.W.native(C,["sparql","--vault",vault,"--query",text,"--format","json","--limit",1000]).stdout)["bindings"]


def ontology():
    out=[]
    for subjects,provider,key,label,relationship in REFERENCES:
        if provider=="fma":
            urn="http://purl.org/sig/ont/fma/fma"+key
            vault=Path("C:/github/ontology/biomedical/FMA/fma.q42")
        else:
            urn="http://purl.obolibrary.org/obo/UBERON_"+key
            vault=Path("C:/github/ontology/biomedical/uberon/uberon.q42")
        names=query(vault,f"SELECT ?label WHERE {{ <{urn}> <http://www.w3.org/2000/01/rdf-schema#label> ?label }}")
        actual=[r for r in names if r["?label"].removesuffix("@en").strip('"').casefold()==label.casefold()]
        assert actual,(urn,label,names)
        for subj in subjects:
            predicate=provider+relationship.title()+"Reference"
            out.append({"subject":m.ASSET+"#"+subj,"predicate":predicate,"reference":urn,"preferredLabel":label,
                        "liveReadback":actual,"source":A.pin(vault)})
    return out


def graph(terms):
    root=m.ASSET
    rights=f'<{root}> dct:license <{A.LICENSE_IRI}> ; dct:rights "{A.RIGHTS}" .\n'
    facts=[f'<{root}> a a:HumanAnatomy ; dct:isVersionOf <{PRIOR}> ; rdfs:label "Comparative adult regional skin histology" .',
           f'<{m.WALL}> a a:StratifiedSkinTissue ; a:partOf <{root}> .',
           f'<{m.CONTENTS}> a a:RegisteredLamellaAndNeuralTissue ; a:partOf <{root}> .',
           f'<{m.NEUTRAL}> a a:NeutralReferenceSection .']
    for site,(_,_,thick,_) in m.SITES.items():
        subject=f"{root}#{site}"
        facts.append(f'<{subject}> a a:SkinSpecimen ; a:partOf <{root}> ; rdfs:label "{LABELS[site]}" ; a:pilosebaceousPattern "{("hair-bearing" if not thick else "glabrous")}" .')
        parts=["hypodermis","reticular","papillary","viable-epidermis","corneum","eccrine","retinacula-cutis","adipose-lobules"]
        parts.extend(("lucidum","meissner","pacinian","friction-ridges") if thick else ("follicle","arrector","sebaceous"))
        if site=="axilla":
            parts.append("apocrine")
        for key in parts:
            item=f"{subject}-{key}"
            facts.append(f'<{item}> a:partOf <{subject}> .')
        facts.append(f'<{subject}-eccrine> a:outletAt <{subject}-surface-sweat-pore> .')
        if thick:
            facts.append(f'<{subject}-meissner> a:containedIn <{subject}-papillary> .')
            facts.append(f'<{subject}-pacinian> a:containedIn <{subject}-hypodermis> .')
            facts.append(f'<{subject}-pacinian> a:hasAnatomicalPart <{subject}-pacinian-axon>, <{subject}-pacinian-outer-lamellae> .')
        else:
            facts.append(f'<{subject}-arrector> a:follicularAttachment <{subject}-follicle> ; a:dermalAttachment <{subject}-papillary-arrector-mount> .')
            facts.append(f'<{subject}-papillary-arrector-mount> a:partOf <{subject}-papillary> .')
            facts.append(f'<{subject}-sebaceous> a:nativeNeighbourOf <{subject}-follicle> .')
    facts.append(f'<{root}#axilla-apocrine> a:outletAt <{root}#axilla-follicle-infundibulum> .')
    for i,cavity in enumerate(m.CAVITIES):
        facts.append(f'<{cavity}> a a:NamedCavity ; a:partOf <{m.WALL}> .')
        if i==2:
            facts.append(f'<{cavity}> a:compartmentOccupancy "tissue-occupied-dissection-interface" ; a:retainedTissue <{m.CONTENTS}> .')
    for scope,i in m.TARGETS.items():
        plane=",".join(A.fmt(v) for v in m.cut(scope))
        facts.append(f'<{root}#section-{scope}> a a:NamedRegionalSection ; a:sectionLumen <{m.CAVITIES[i]}> ; a:plane "{plane}" .')
        if i==2:
            side=scope.split("-")[0]
            facts.append(f'<{root}#section-{side}-pacinian-contents> a:sectionTissue <{m.CONTENTS}> ; a:sameCoordinateSection <{root}#section-{scope}> .')
    for label,joint,point in m.primary_rig()[1]:
        values=",".join(A.fmt(v) for v in point)
        facts.append(f'<{root}#{label}> a:meshCoordinateMetres "{values}" .')
    facts.extend(f'<{x["subject"]}> a:{x["predicate"]} <{x["reference"]}> .' for x in terms)
    facts.extend(f'<{root}> dct:references <{u}> .' for u,_ in LITERATURE)
    return rights,"\n".join(facts)+"\n"


def compile():
    C.mkdir(exist_ok=True)
    terms=ontology()
    rights,facts=graph(terms)
    shape=PREFIX+"""a:NamedSkinCavity a sh:NodeShape ; sh:targetClass a:NamedCavity ; sh:property a:TissueParent .
a:TissueParent sh:path a:partOf ; sh:minCount 1 ; sh:maxCount 1 .
a:RegionalSection a sh:NodeShape ; sh:targetClass a:NamedRegionalSection ; sh:property a:NamedLumen .
a:NamedLumen sh:path a:sectionLumen ; sh:minCount 1 ; sh:maxCount 1 .
"""
    manifest=f'''schema: yaml-ld-q42/v2
id: "{m.ASSET}"
copyright: "{A.RIGHTS}"
license: "{A.LICENSE}"
license_iri: "{A.LICENSE_IRI}"
geometry: export/{m.SLUG}.10d
field: export/{m.SLUG}.sdfb
spatial_resolutions: [56,48]
multiscale_strata_l0_l6:
  L0: Measured registered skin geometry and signed section contours
  L1: Native arrector and mechanoreceptor registration
  L2: Anatomical rod and lamellar interfaces
  L3: Outside teaching scope
  L4: Epidermal and dermal tissue relationships
  L5: Outside teaching scope
  L6QuantumPhysics: Outside teaching scope
'''
    docs={"element.n3":PREFIX+rights+facts,"element.shacl.ttl":shape,"rights/authorship.n3":PREFIX+rights,
          "manifest.q42.yaml":manifest,"element.shex":f"PREFIX a: <{NS}>\n<NativeSkinCavity> {{ a:partOf IRI }}\n",
          "partonomy-rules.n3":PREFIX+"{ ?a a:partOf ?b . ?b a:partOf ?c . } => { ?a a:regionalPartOf ?c . } .\n",
          "species.md":"# Four regional adult skin preparations\n\n"+SCOPE+"\n\n"+OPEN+"\n\n"+
          "\n".join(f"- [{label}]({url})" for url,label in LITERATURE)+"\n"}
    for path,body in docs.items():
        A.write_text(C/path,A.HEADER+body)
    A.write_json(C/"source-register.json",{**A.RIGHTS_JSON,"golden":A.pin(m.GOLD),"regionalAuthoring":A.pin(m.HIST/"author.py"),
        "pastHandoff":A.pin(m.HIST/"producer-handoff.json"),"sources":[{"url":url,"label":label} for url,label in LITERATURE],
        "terminology":terms})
    receipts=[]
    for stem in ("element",m.SLUG):
        vault=C/(stem+".q42")
        if not vault.exists():
            m.W.native(C,["compile","--source",C/"element.n3","--out",vault,"--format","n3"],C/(stem+"-compile.log"))
        observed=[]
        for predicate in sorted({r["predicate"] for r in terms}):
            rows=query(vault,f"SELECT ?s ?o WHERE {{ ?s <{NS}{predicate}> ?o }}")
            values={(r["?s"].strip("<>"),r["?o"].strip("<>")) for r in rows}
            exact={(r["subject"],r["reference"]) for r in terms if r["predicate"]==predicate}
            assert values==exact
            observed.extend((s,predicate,o) for s,o in sorted(values))
        occupied=query(vault,f"SELECT ?s ?o WHERE {{ ?s <{NS}compartmentOccupancy> ?o }}")
        assert len(occupied)==1 and occupied[0]["?s"].strip("<>")==m.CAVITIES[2] and "tissue-occupied-dissection-interface" in occupied[0]["?o"]
        sites=query(vault,f"SELECT ?s WHERE {{ ?s a <{NS}SkinSpecimen> }}")
        assert {x["?s"].strip("<>") for x in sites}=={m.ASSET+"#"+site for site in m.SITES}
        receipts.append({"vault":A.pin(vault),"terminology":observed,"occupied":occupied,"sites":sites})
    assert {k:v for k,v in receipts[0].items() if k!="vault"}=={k:v for k,v in receipts[1].items() if k!="vault"}
    A.write_json(C/"semantic-parity.json",{**A.RIGHTS_JSON,"parity":True,"vaults":receipts})


if __name__=="__main__":
    compile()
