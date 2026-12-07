"""Canonical salt-free structures, ligand attachment and independent-site descriptor scenarios."""
import json
from importlib.metadata import version
import gemmi
import numpy as np
import pandas as pd
from rdkit import Chem
from rdkit.Chem import Crippen, Descriptors, Lipinski, rdMolDescriptors
from rdkit.Chem.FilterCatalog import FilterCatalog, FilterCatalogParams
from dimorphite_dl.protonate.detect import ProtonationSiteDetector
from primary import fetch, ROOT, table

CCDS={"10LR":"A1C6Q","10MW":"A1C6Z","10MV":"A1C6X","10QS":"A1C7M","10KZ":"A1C6O","9LFD":"A1EJK"}
def alerts(mol,name):
    params=FilterCatalogParams()
    params.AddCatalog(getattr(params.FilterCatalogs,name))
    return [a.GetDescription() for a in FilterCatalog(params).GetMatches(mol)]
def descriptors(name,smiles,source,**fields):
    raw=Chem.MolFromSmiles(smiles)
    assert len(Chem.GetMolFrags(raw))==1
    canon=Chem.MolToSmiles(raw)
    mol=Chem.MolFromSmiles(canon)
    # Appending hydrogens retains canonical heavy-atom ordering, including isotopic H.
    hyd=Chem.AddHs(mol)
    charge=Chem.GetFormalCharge(mol)
    seen=set(); sites=[]
    for site in ProtonationSiteDetector()._detect_all_sites_in_molecule(hyd):
        for pka in site.pkas:
            idx=site.idxs_match[pka.idx_site]
            assert idx not in seen
            seen.add(idx)
            atom=mol.GetAtomWithIdx(idx)
            basic=atom.GetSymbol()=="N" and "*" not in site.name
            fraction=1/(1+10**np.clip((7.4-pka.mean) if basic else (pka.mean-7.4),-300,300))
            charge+=(fraction if basic else -fraction)-atom.GetFormalCharge()
            sites.append(dict(atom=idx,element=atom.GetSymbol(),rule=site.name,kind="base" if basic else "acid",class_mean_pKa=pka.mean,fraction_ionized=fraction))
    centers=Chem.FindMolChiralCenters(mol,includeUnassigned=True,useLegacyImplementation=False)
    pains,brenk=[alerts(mol,k) for k in ("PAINS","BRENK")]
    return dict(compound=name,source=source,smiles=canon,MW=Descriptors.MolWt(mol),cLogP=Crippen.MolLogP(mol),
                TPSA=rdMolDescriptors.CalcTPSA(mol),HBD=Lipinski.NumHDonors(mol),HBA=Lipinski.NumHAcceptors(mol),
                rotatable_bonds=Lipinski.NumRotatableBonds(mol),fraction_sp3=rdMolDescriptors.CalcFractionCSP3(mol),
                PAINS=len(pains),Brenk=len(brenk),alert_names=" | ".join(pains+brenk),
                stereocenters=json.dumps(centers),independent_sites=json.dumps(sites),
                ionization_version=version("dimorphite-dl"),mean_charge_pH74=charge,**fields)
def template(ccd,anchor,h):
    b=gemmi.cif.read(str(fetch(f"https://files.rcsb.org/ligands/download/{ccd}.cif",f"structures/{ccd}.cif"))).sole_block()
    atoms=table(b,"_chem_comp_atom."); bonds=table(b,"_chem_comp_bond.")
    names=[a["atom_id"] for a in atoms]
    assert any({v["atom_id_1"],v["atom_id_2"]}=={anchor,h} for v in bonds)
    m=Chem.RWMol()
    conf=Chem.Conformer(len(names))
    for i,a in enumerate(atoms):
        atom=Chem.Atom(a["type_symbol"].capitalize())
        atom.SetFormalCharge(int(a["charge"]))
        atom.SetProp("ccd_atom",a["atom_id"])
        m.AddAtom(atom)
        conf.SetAtomPosition(i,[float(a["pdbx_model_Cartn_"+v+"_ideal"]) for v in "xyz"])
    for b in bonds:
        bond={"SING":Chem.BondType.SINGLE,"DOUB":Chem.BondType.DOUBLE,"TRIP":Chem.BondType.TRIPLE}[b["value_order"]]
        m.AddBond(names.index(b["atom_id_1"]),names.index(b["atom_id_2"]),bond)
    m.AddConformer(conf)
    mol=m.GetMol()
    Chem.SanitizeMol(mol)
    Chem.AssignAtomChiralTagsFromStructure(mol)
    for i,a in enumerate(atoms):
        if a["pdbx_stereo_config"] not in ("R","S"):
            mol.GetAtomWithIdx(i).SetChiralTag(Chem.ChiralType.CHI_UNSPECIFIED)
    mol=Chem.RemoveHs(mol)
    return mol,next(a.GetIdx() for a in mol.GetAtoms() if a.GetProp("ccd_atom")==anchor)
def main():
    rows=[]
    for pid,c in CCDS.items():
        url=f"https://data.rcsb.org/rest/v1/core/chemcomp/{c}"
        data=json.loads(fetch(url,"structures/"+c+".json").read_text())
        rows.append(descriptors(c,data["rcsb_chem_comp_descriptor"]["SMILES_stereo"],url,pdb=pid,category="Deposited ligand"))
    for name in ["sebetralstat","berotralstat","deucrictibant","icatibant"]:
        url=f"https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/{name}/property/SMILES/JSON"
        d=json.loads(fetch(url,"chemistry/"+name+".json").read_text())["PropertyTable"]["Properties"][0]
        rows.append(descriptors(name,d["SMILES"],f"https://pubchem.ncbi.nlm.nih.gov/compound/{d['CID']}",category="Clinical reference"))
    rays=pd.read_csv(ROOT/"klkb1_pdb_atom_sasa.csv").dropna(subset=["hydrogen"])
    host=rays.loc[rays.query('bound_sasa>0 and minimum_clearance_A>=2.2').minimum_clearance_A.idxmax()]
    parent=next(v for v in rows if v["compound"]==host.ligand)
    mol,idx=template(host.ligand,host.atom,host.hydrogen)
    assert Chem.MolToSmiles(mol)==parent["smiles"]
    assert mol.GetAtomWithIdx(idx).GetTotalNumHs()==1
    ref=next(v for v in rows if v["compound"]=="berotralstat")
    for i,frag in enumerate(["CO","OCCO","C(=O)N","C(=O)NC","S(=O)(=O)N","NC(=O)C"],1):
        sub=Chem.MolFromSmiles(frag)
        new=Chem.RWMol(Chem.CombineMols(mol,sub))
        new.AddBond(idx,mol.GetNumAtoms(),Chem.BondType.SINGLE)
        Chem.SanitizeMol(new)
        product=Chem.MolToSmiles(new)
        assert new.HasSubstructMatch(mol,useChirality=True)
        row=descriptors(f"KLKB1-OPT-{i}",product,"Single C-H substitution of "+host.ligand,pdb=host.pdb,
                        category="Computational analog",parent_atom=host.atom,parent_hydrogen=host.hydrogen,
                        parent_min_clearance_A=host.minimum_clearance_A,chiral_core_heavy_atoms=mol.GetNumHeavyAtoms())
        assert row["PAINS"]==row["Brenk"]==0 and "?" not in row["stereocenters"],(i,row)
        assert row["cLogP"]<min(ref["cLogP"],parent["cLogP"]) and row["TPSA"]>parent["TPSA"],(i,row)
        rows.append(row)
    out=pd.DataFrame(rows)
    assert out.smiles.is_unique
    out.to_csv(ROOT/"klkb1_inhibitor_candidates.csv",index=False)
if __name__=="__main__":
    main()
