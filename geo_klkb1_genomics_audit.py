"""Human HAE axis annotations and donor-level plasma exosome miRNA contrasts."""
import csv
import gzip
import io
import json
import re
import numpy as np
import pandas as pd
from scipy import stats
import gemmi
from primary import fetch, eutil, esearch, ROOT

GENES=dict(zip("SERPING1 F12 PLG ANGPT1 KNG1 KLKB1 BDKRB2".split(),
               "P05155 P00748 P00747 Q15389 P01042 P03952 P30411".split()))
IDS="3947 3946 3948 68247 68244 3953 3945 68251 68253 68254 252940 1169 1170 590291 778400 1162306".split()
# Endothelial barrier, vascular inflammation and angiogenesis hypotheses fixed before contrasts.
PANEL={"hsa-miR-"+x for x in "126-3p 155-5p 21-5p 210-3p 221-3p 222-3p 27a-3p 92a-3p".split()}
DISEASES = ["MONDO_0019623","MONDO_0012526","MONDO_0033946","MONDO_0015053","MONDO_0015054","MONDO_0100567"]
GDS = '("hereditary angioedema" OR "hereditary angioneurotic edema" OR "C1 inhibitor deficiency" OR (bradykinin AND (endothelium OR endothelial))) AND "Homo sapiens"[Organism] AND gse[Entry Type]'
def genetics():
    variants=json.loads(eutil("esummary","selected_variants.json",db="clinvar",id=",".join(IDS),retmode="json").read_text())["result"]
    rows=[]
    for gene,ac in GENES.items():
        uni=json.loads(fetch("https://rest.uniprot.org/uniprotkb/"+ac+".json",gene+".json").read_text())
        ens=next(p["value"].split(".")[0] for x in uni["uniProtKBCrossReferences"] if x["database"]=="Ensembl" for p in x["properties"] if p["key"]=="GeneId")
        query='{target(ensemblId:'+json.dumps(ens)+'){id approvedSymbol associatedDiseases(Bs:'+json.dumps(DISEASES)+',page:{size:20,index:0}){rows{disease{id name} score}}}}'
        ot=json.loads(fetch("https://api.platform.opentargets.org/api/v4/graphql","OT-"+gene+".json",{"query":query}).read_text())["data"]["target"]
        assert ot["approvedSymbol"]==gene
        hits={r["disease"]["id"]:r for r in ot["associatedDiseases"]["rows"]}
        for did in DISEASES:
            hit=hits.get(did)
            rows.append(dict(record="association",gene=gene,uniprot=ac,ensembl=ens,disease_id=did,disease=hit["disease"]["name"] if hit else "",score=hit["score"] if hit else None))
        domains=json.loads(fetch(f"https://www.ebi.ac.uk/interpro/api/entry/pfam/protein/uniprot/{ac}/",ac+"_pfam.json").read_text())["results"]
        for vid in IDS:
            v=variants[vid]
            if "("+gene+")" not in v["title"]:continue
            m=re.fullmatch(r"(NM_\d+\.\d+)\([A-Z0-9]+\):(c\.\S+) \((p\.([A-Z][a-z]{2})(\d+)([A-Z][a-z]{2}))\)",v["title"])
            tx,chg,pchg,aa,pos,alt=m.groups(); pos=int(pos)
            assert uni["sequence"]["value"][pos-1]==gemmi.find_tabulated_residue(aa.upper()).one_letter_code
            feats=[f"{f['type']} {f.get('description','')}".strip() for f in uni['features'] if f['type'] in {"Domain","Site","Region","Glycosylation","Peptide","Chain"} and f['location']['start'].get('value',10**9)<=pos<=f['location']['end'].get('value',-1)]
            for domain in domains:
                for loc in domain["proteins"][0]["entry_protein_locations"]:
                    for seg in loc["fragments"]:
                        if seg["start"]<=pos<=seg["end"]:
                            feats.append(f"{domain['metadata']['accession']} {domain['metadata']['name']} ({seg['start']}-{seg['end']})")
            cls=v["germline_classification"]
            rs=sorted({x["db_id"] for a in v["variation_set"] for x in a["variation_xrefs"] if x["db_source"]=="dbSNP"})
            assert rs
            rows.append(dict(record="variant",gene=gene,uniprot=ac,ensembl=ens,refseq=tx,hgvs_c=chg,hgvs_p=pchg,vcv=v["accession_version"],rsid="|".join("rs"+s for s in rs),uniprot_position=pos,features=" | ".join(feats),classification=cls["description"],review=cls["review_status"],conditions=" | ".join(sorted({c["trait_name"] for c in cls["trait_set"]}))))
    pd.DataFrame(rows).to_csv(ROOT/"klkb1_genetic_variants.csv",index=False)
def geo():
    ids=esearch("gds",GDS,"gdswide.json")
    series=json.loads(eutil("esummary","gds-reviewed.json",db="gds",id=",".join(ids),retmode="json").read_text())["result"]
    for i in ids: print(series[i]["accession"],series[i]["title"],series[i]["summary"])
    f=fetch("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE270nnn/GSE270837/matrix/GSE270837_series_matrix.txt.gz","geo.gz")
    text=gzip.decompress(f.read_bytes()).decode()
    head, data=text.split("!series_matrix_table_begin\n")
    mat=pd.read_csv(io.StringIO(data.split("!series_matrix_table_end")[0]),sep="\t",index_col=0)
    meta={}
    for row in csv.reader(head.splitlines(),delimiter="\t"):
        if not row:continue
        if row[0]=="!Sample_characteristics_ch1":
            key=row[1].split(": ")[0]
            meta[key]=[v.split(": ",1)[1] for v in row[1:]]
        elif row[0]=="!Sample_geo_accession": samples=row[1:]
    assert list(mat.columns)==samples and mat.index.is_unique
    case=np.array(meta["hae type"])!="not applicable"
    meta=pd.DataFrame(meta,index=samples)
    meta.index.name="gsm"
    meta.to_csv(ROOT/"geo_klkb1_samples.csv")
    print(meta.groupby(["hae type","Sex"]).size(),mat.shape)
    mat=mat[mat.index.str.startswith("hsa-")]
    assert PANEL<=set(mat.index) and mat.notna().all().all() and (mat>=0).all().all()
    x=np.log2(1+mat.to_numpy())
    a,b=x[:,case],x[:,~case]
    t=stats.ttest_ind(a,b,axis=1,equal_var=False)
    ci=t.confidence_interval()
    p=np.asarray(t.pvalue)
    out=pd.DataFrame(dict(probe=mat.index,n_case=a.shape[1],n_control=b.shape[1],hae_mean_log2=a.mean(1),control_mean_log2=b.mean(1),difference=a.mean(1)-b.mean(1),ci_low=ci.low,ci_high=ci.high,welch_p=p,rank_p=stats.mannwhitneyu(a,b,axis=1,alternative="two-sided",method="asymptotic").pvalue))
    for pcol,qcol in [("welch_p","q_full"),("rank_p","rank_q_full")]:
        ok=np.isfinite(out[pcol])
        out.loc[ok,qcol]=stats.false_discovery_control(out.loc[ok,pcol])
    med=np.median(x,axis=0)
    centered=x-med
    check=stats.ttest_ind(centered[:,case],centered[:,~case],axis=1,equal_var=False)
    out["centered_difference"]=centered[:,case].mean(1)-centered[:,~case].mean(1)
    out["centered_p"]=check.pvalue
    ok=np.isfinite(check.pvalue)
    out.loc[ok,"centered_q_full"]=stats.false_discovery_control(check.pvalue[ok])
    meta["median_log2_human"]=med
    meta.to_csv(ROOT/"geo_klkb1_samples.csv")
    panel=out.probe.isin(PANEL)
    out["panel"]=panel
    out.loc[panel,"q_panel"]=stats.false_discovery_control(out.loc[panel,"welch_p"])
    out.to_csv(ROOT/"geo_klkb1_audit_results.csv",index=False)
if __name__=="__main__":
    geo()
    genetics()
