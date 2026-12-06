import csv,gzip,json,urllib.request
from pathlib import Path
ROOT=Path(r"D:\study\bioinformatics\resource\PDAC_resis\data\meta_re\MR_actual_20261020")
chain=ROOT/"downloads/hg19ToHg38.over.chain.gz"
url="https://hgdownload.soe.ucsc.edu/goldenPath/hg19/liftOver/hg19ToHg38.over.chain.gz"
if not chain.exists():
    urllib.request.urlretrieve(url,chain)
blocks=[]
with gzip.open(chain,"rt") as f:
    active=False
    for line in f:
        a=line.split()
        if not a: continue
        if a[0]=="chain":
            _,score,tn,ts,tstrand,t0,tend,qn,qs,qstrand,q0,qend,cid=a
            active=tn=="chr16" and qn=="chr16"
            t=int(t0);q=int(q0);qs=int(qs)
            assert tstrand=="+"
        else:
            size=int(a[0])
            if active: blocks.append((t,t+size,q,qs,qstrand,cid))
            if len(a)==3:
                t+=size+int(a[1]);q+=size+int(a[2])
rows=list(csv.DictReader((ROOT/"regional_data/PPL_eqtlgen_full_GRCh37.csv").open()))
counts={}
for r in rows:
    p=int(r["pos37"])-1
    hits=[]
    for lo,hi,q,qs,strand,cid in blocks:
        if lo<=p<hi:
            mapped=q+p-lo
            if strand=="-": mapped=qs-1-mapped
            hits.append((mapped+1,strand))
    hits=list(set(hits))
    r["mapping_status"]="unique" if len(hits)==1 else "unmapped_or_multiple"
    r["pos38"]=hits[0][0] if len(hits)==1 else ""
    r["strand38"]=hits[0][1] if len(hits)==1 else ""
    counts[r["mapping_status"]]=counts.get(r["mapping_status"],0)+1
out=ROOT/"regional_data/PPL_eqtlgen_GRCh37_GRCh38.csv"
with out.open("w",newline="") as f:
    w=csv.DictWriter(f,fieldnames=rows[0].keys());w.writeheader();w.writerows(rows)
(ROOT/"regional_data/liftover_qc.json").write_text(json.dumps({"chain":url,"counts":counts},indent=2))
print(counts)
