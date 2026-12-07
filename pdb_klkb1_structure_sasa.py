"""Assembly-1 heavy-atom SASA; separate ligand, target and ancillary polymer contributions."""
from collections import defaultdict
import gzip
import xml.etree.ElementTree as ET
import gemmi
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
from scipy.spatial.distance import cdist
from primary import fetch, table, ROOT
LIGANDS={"10LR":"A1C6Q","10MW":"A1C6Z","10MV":"A1C6X","10QS":"A1C7M","10KZ":"A1C6O",
 "9VWT":"peptide 070","6O1G":"7SD","6O1S":"7SD","5TJX":"GBT","2ANY":"BEN","8A3Q":"A1J3F",
 "7N7X":"0RI","4OGY":"DX-2930 Fab","9UVT":"icatibant","9UVU":"icatibant","9LFD":"A1EJK"}
POLY={"9VWT":{"2"},"4OGY":{"2","3"},"9UVT":{"4"},"9UVU":{"1"}}
RADII={"C":1.70,"N":1.55,"O":1.52,"S":1.80,"P":1.80,"F":1.47,"CL":1.75,"BR":1.85,"SE":1.90}
k=np.arange(160)
z=1-2*(k+0.5)/len(k)
theta=k*np.pi*(3-np.sqrt(5))
SPHERE=np.column_stack((np.sqrt(1-z*z)*np.cos(theta),np.sqrt(1-z*z)*np.sin(theta),z))
def structure(pid):
    p=fetch(f"https://files.rcsb.org/download/{pid}.cif.gz",f"structures/{pid}.cif.gz")
    b=gemmi.cif.read(str(p)).sole_block()
    return b,gemmi.make_structure_from_block(b)
def mappings(pid,s,ac):
    p=fetch(f"https://ftp.ebi.ac.uk/pub/databases/msd/sifts/xml/{pid.lower()}.xml.gz",f"structures/{pid}-sifts.xml.gz")
    root=ET.fromstring(gzip.decompress(p.read_bytes()))
    lookup={}
    for res in root.findall(".//{*}residue"):
        x={v.get("dbSource"):v for v in res.findall("{*}crossRefDb") if v.get("dbSource")=="PDB" or v.get("dbAccessionId")==ac}
        if "UniProt" in x and "PDB" in x:
            lookup[x["PDB"].get("dbChainId"),int(res.get("dbResNum"))]=int(x["UniProt"].get("dbResNum"))
    return {(r.entity_id,r.label_seq):lookup[c.name,r.label_seq] for c in s[0] for r in c if (c.name,r.label_seq) in lookup}
def fit(x, y):
    u, _, vt = np.linalg.svd((x - x.mean(0)).T @ (y - y.mean(0)))
    sign = np.linalg.det(u @ vt)
    rotation = u @ np.diag([1, 1, np.sign(sign)]) @ vt
    return rotation, np.sqrt(
        np.mean(np.sum(((x - x.mean(0)) @ rotation - (y - y.mean(0))) ** 2, axis=1))
    )


def atoms(res):
    # One consistent alternate per residue, prioritizing summed occupancy.
    from collections import Counter

    weights = Counter()
    for a in res:
        if a.altloc != "\x00":
            weights[a.altloc] += a.occ
    alt = sorted(weights, key=lambda k: (-weights[k], k))[0] if weights else ""
    return [a for a in res if not a.is_hydrogen() and a.occ > 0 and a.altloc in ("\x00", alt)]


def xyz(a):
    return np.array([a.pos.x, a.pos.y, a.pos.z])


def ray_directions(comp, names, points):
    b = gemmi.cif.read(
        str(fetch(f"https://files.rcsb.org/ligands/download/{comp}.cif", "structures/"+comp + ".cif"))
    ).sole_block()
    ideal = {
        r["atom_id"]: np.array([float(r["pdbx_model_Cartn_" + c + "_ideal"]) for c in "xyz"])
        for r in table(b, "_chem_comp_atom.")
    }
    graph = defaultdict(set)
    for r in table(b, "_chem_comp_bond."):
        a, h = r["atom_id_1"], r["atom_id_2"]
        graph[a].add(h)
        graph[h].add(a)
    observed = dict(zip(names, points))
    out = defaultdict(list)
    for a in names:
        # Locally align the bonded frame. For one heavy neighbor include its neighbors to resolve roll.
        neighbors = sorted(graph[a] & observed.keys())
        frame = [a] + neighbors
        if len(frame) < 3 and neighbors:
            frame += sorted((graph[neighbors[0]] & observed.keys()) - set(frame))
        if len(frame) < 3:
            continue
        rot, _ = fit(np.array([ideal[k] for k in frame]), np.array([observed[k] for k in frame]))
        for h in sorted(graph[a]):
            if h.startswith("H"):
                v = (ideal[h] - ideal[a]) @ rot
                out[a].append((h, v / np.linalg.norm(v)))
    return out


def primed_markers():
    # BPTI Lys15 is P1. Transfer the P1' and P2' side-chain environments
    # onto 2ANY through their conventional chymotrypsinogen residue identifiers.
    _,ref=structure("2PTC")
    _,target=structure("2ANY")
    mapping=mappings("2ANY",target,"P03952")
    rc,tc=ref[0]["E"],target[0]["A"]
    def positions(c):
        return {str(r.seqid):xyz(r.find_atom("CA","*")) for r in c.get_polymer() if r.find_atom("CA","*")}
    rca,tca=positions(rc),positions(tc)
    keys=sorted(rca.keys()&tca.keys())
    x,y=np.array([rca[k] for k in keys]),np.array([tca[k] for k in keys])
    rotation,_=fit(x,y)
    out=defaultdict(set)
    for i,tag in [(16,"P1prime"),(17,"P2prime")]:
        res=next(r for r in ref[0]["I"] if r.seqid.num==i)
        probe=np.array([xyz(a) for a in atoms(res) if a.name not in ["N","C","O","CA"]])
        transferred=(probe-x.mean(0))@rotation+y.mean(0)
        for r in tc.get_polymer():
            pos=mapping.get((r.entity_id,r.label_seq))
            if pos and cdist(transferred,[xyz(a) for a in atoms(r)]).min()<=5:
                out[pos].add(tag)
    return out
def analyze(pid,prime):
    b,s=structure(pid)
    assembly=next(a for a in s.assemblies if a.name=="1")
    model=gemmi.make_assembly(assembly,s[0],gemmi.HowToNameCopiedChain.AddNumber)
    target="P30411" if pid in ("9UVT","9UVU","9LFD") else "P03952"
    mapping=mappings(pid,s,target)
    lig,env=[],[]
    ca={}
    for chain in model:
        for res in chain:
            islig=res.name==LIGANDS[pid] or res.entity_id in POLY.get(pid,set())
            if not islig and res.entity_type!=gemmi.EntityType.Polymer:continue
            pos=mapping.get((res.entity_id,res.label_seq))
            for a in atoms(res):
                (lig if islig else env).append((xyz(a),a.element.name.upper(),chain.name,str(res.seqid),res.name,a.name,pos,a.occ))
                if not islig and pos and a.name=="CA":
                    ca[pos]=xyz(a)
    assert lig and ca and env
    lp=np.stack([a[0] for a in lig]); ep=np.stack([a[0] for a in env])
    lr=np.array([RADII[a[1]]+1.4 for a in lig]); er=np.array([RADII[a[1]]+1.4 for a in env])
    lt,et=cKDTree(lp),cKDTree(ep)
    dirs=ray_directions(LIGANDS[pid],[a[5] for a in lig],lp) if pid in ["10LR","10MV"] else {}
    def pocket(pos):
        if not pos:return "ancillary"
        if target=="P30411":return "B2R"
        if pos in (434,483,578):return "triad"
        if pos in (572,573,599,601,609,611):return "S1"
        if pos in (555,598,480):return "S4"
        return "+".join(sorted(prime[pos])) if pos in prime else "other"
    base=dict(pdb=pid,ligand=LIGANDS[pid],target=target)
    atomrows=[]
    residues={}
    total_free=total_bound=total_target=0.
    categories=defaultdict(float)
    clash=polar=0
    for j,atom in enumerate(lig):
        xyzj,el,ch,num,comp,name,pos,occ=atom
        shell=xyzj+SPHERE*lr[j]
        other=[k for k in lt.query_ball_point(xyzj,8) if k!=j]
        free=(cdist(shell,lp[other])>=lr[other]).all(axis=1)
        near=np.array(et.query_ball_point(xyzj,8),dtype=int)
        ds=cdist(shell,ep[near])/er[near]
        bound=free & (ds>=1).all(axis=1)
        mapped=np.array([env[k][6] is not None for k in near],dtype=bool)
        targetonly=free & (ds[:,mapped]>=1).all(axis=1)
        scale=4*np.pi*lr[j]**2/len(SPHERE)
        total_free+=free.sum()*scale
        total_bound+=bound.sum()*scale
        total_target+=targetonly.sum()*scale
        # Each occluded surface point goes to the most deeply penetrating normalized atom.
        buried=free & ~bound
        if buried.any():
            for k,n in zip(*np.unique(near[ds[buried].argmin(1)],return_counts=True)):
                categories[pocket(env[k][6])]+=n*scale
        nearest=et.query(xyzj)[0]
        row=dict(**base,chain=ch,residue=num,component=comp,atom=name,element=el,occupancy=occ,free_sasa=free.sum()*scale,bound_sasa=bound.sum()*scale,nearest_protein_A=nearest)
        atomrows.append(dict(**row,record="atom"))
        for h,v in dirs.get(name,[]) if el=="C" else []:
            clear=et.query(xyzj+np.array([1.5,3.,4.5])[:,None]*v)[0]
            atomrows.append(dict(**row,record="ray",hydrogen=h,d15=clear[0],d30=clear[1],d45=clear[2],minimum_clearance_A=min(clear),pass_clear=min(clear)>=2.2))
        for k in near:
            d=np.linalg.norm(ep[k]-xyzj)
            if d>5:continue
            _,eel,ech,enum,ec,en,up,_=env[k]
            key=ech,enum,ec,up
            if key not in residues:residues[key]=dict(**base,protein_chain=ech,author_id=enum,amino_acid=ec,uniprot_number=up,pocket=pocket(up),min_A=np.inf,polar_pairs=0,clashes=0)
            v=residues[key]
            if d<v["min_A"]:v.update(min_A=d,protein_atom=en,ligand_atom=f"{ch}/{num}/{name}")
            ispolar=bool(d<=3.5 and el in ("N","O") and eel in ("N","O"))
            polar+=ispolar; clash+=int(d<2.2)
            v["polar_pairs"]+=ispolar; v["clashes"]+=int(d<2.2)
    delta=total_free-total_bound
    assert np.isclose(delta,sum(categories.values()))
    row=dict(**base,method=b.find_value("_exptl.method").strip("'"),resolution_A=s.resolution,
        release=min(b.find_values("_pdbx_audit_revision_history.revision_date")),assembly=assembly.name,
        assignment=next(x["details"] for x in table(b,"_pdbx_struct_assembly.") if x["id"]=="1"),
        assembly_description=assembly.oligomeric_details,assembly_operators=",".join(o.name for g in assembly.generators for o in g.operators),
        ligand_atoms=len(lig),mapped_ca=len(ca),free_sasa=total_free,bound_sasa=total_bound,delta_sasa=delta,
        burial_pct=100*delta/total_free,ancillary_unique_sasa=total_target-total_bound,
        polar_pairs=polar,clash_pairs=clash,**{k+"_area":v for k,v in categories.items()})
    return row,atomrows,list(residues.values()),ca
def main():
    prime=primed_markers()
    data={pid:analyze(pid,prime) for pid in LIGANDS}
    for pid,(r,_,__,ca) in data.items():
        if r["target"]!="P03952":continue
        for ref,(other,_,__,refca) in data.items():
            if other["target"]!=r["target"]:continue
            keys=sorted(ca.keys() & refca.keys())
            _,rms=fit(np.stack([ca[k] for k in keys]),np.stack([refca[k] for k in keys]))
            r[ref+"_rmsd_A"]=rms
            r[ref+"_ca_n"]=len(keys)
    for i,name in enumerate(["sasa_summary","atom_sasa","pocket_residues"]):
        rows=[row for val in data.values() for row in ([val[i]] if i==0 else val[i])]
        pd.DataFrame(rows).to_csv(ROOT/f"klkb1_pdb_{name}.csv",index=False)
if __name__=="__main__":
    main()
