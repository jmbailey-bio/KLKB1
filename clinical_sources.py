"""Retrieve article-level bibliographic identifiers from NCBI PubMed XML."""
import csv
import xml.etree.ElementTree as ET
from primary import ROOT, eutil
IDS="42849489 42849490 43103530 43025858 38819658 38819395 36868261 40876763 33098856 30480729 20818888 26193639 27130860 33218969 41847638 39167871 16199530 30876891 28197309 36251573 34436898 24970892 42665663 42185275".split()
def main():
    p=eutil("efetch","referenced.xml",db="pubmed",id=",".join(IDS),retmode="xml")
    rows={}
    for a in ET.parse(p).findall("PubmedArticle"):
        c=a.find("./MedlineCitation");art=c.find("Article")
        pid=c.findtext("PMID"); date=art.find("Journal/JournalIssue/PubDate")
        online=art.find("ArticleDate")
        rows[pid]=dict(pmid=pid,doi=a.findtext("./PubmedData/ArticleIdList/ArticleId[@IdType='doi']"),
                       first_author=art.findtext("AuthorList/Author/LastName")+" "+art.findtext("AuthorList/Author/Initials"),
                       title="".join(art.find("ArticleTitle").itertext()),journal=art.findtext("Journal/ISOAbbreviation"),
                       issue_date=" ".join(x.text for x in date),online_date="-".join(x.text for x in online) if online is not None else "")
    assert set(rows)==set(IDS)
    with (ROOT/"klkb1_primary_literature.csv").open("w",newline="") as f:
        w=csv.DictWriter(f,fieldnames=list(rows[IDS[0]]));w.writeheader();w.writerows(rows[i] for i in IDS)
if __name__=="__main__":main()
