"""Read public GWAS Catalog BGZF/TBI regions. Based on the HTS Tabix specification.
No p-value filtering; original header and rows retained. No authentication needed.
"""
import urllib.request,struct,gzip,pathlib,json,zlib,time,concurrent.futures
ROOT=pathlib.Path(r'D:/study/bioinformatics/resource/PDAC_resis/data/meta_re/MR_actual_20261020')
DL=ROOT/'downloads';REG=ROOT/'regional_data';REG.mkdir(exist_ok=True)
BASE='https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90018001-GCST90019000/'
def request(u,a=None,b=None):
 for k in range(4):
  try:
   req=urllib.request.Request(u,headers={'Range':f'bytes={a}-{b}'} if a is not None else {})
   with urllib.request.urlopen(req,timeout=90) as r:
    if a is not None and r.status!=206:raise RuntimeError('Server did not honor range')
    ans=r.read()
   return ans
  except Exception:
   if k==3:raise
   time.sleep(k+1)
def unpack_bgzf(b):
 out=[];i=0
 while i+18<=len(b):
  if b[i:i+2]!=b'\x1f\x8b':raise ValueError('Not a BGZF boundary')
  xl=struct.unpack_from('<H',b,i+10)[0];p=i+12;bs=None
  while p<i+12+xl:
   tag=b[p:p+2];ln=struct.unpack_from('<H',b,p+2)[0]
   if tag==b'BC':bs=struct.unpack_from('<H',b,p+4)[0]+1
   p+=4+ln
  if bs is None:raise ValueError('No BGZF BC field')
  if i+bs>len(b):break
  out.append(gzip.decompress(b[i:i+bs]));i+=bs
 return b''.join(out)
def load_tbi(data):
 data=gzip.decompress(data);p=4
 assert data[:4]==b'TBI\x01'
 nref,fmt,cseq,cbeg,cend,meta,skip,ln=struct.unpack_from('<8i',data,p);p+=32
 names=data[p:p+ln].rstrip(b'\x00').decode().split('\x00');p+=ln;refs={}
 for name in names:
  nb=struct.unpack_from('<i',data,p)[0];p+=4;bins={}
  for _ in range(nb):
   bi,nc=struct.unpack_from('<Ii',data,p);p+=8
   chunks=[struct.unpack_from('<QQ',data,p+16*j) for j in range(nc)];p+=16*nc;bins[bi]=chunks
  ni=struct.unpack_from('<i',data,p)[0];p+=4
  linear=struct.unpack_from('<'+'Q'*ni,data,p);p+=8*ni
  refs[name]=(bins,linear)
 return refs,{'format':fmt,'col_seq':cseq,'col_beg':cbeg,'col_end':cend,'meta':meta,'skip':skip}
def regbins(beg,end):
 end-=1;bs=[0]
 for off,shift in [(1,26),(9,23),(73,20),(585,17),(4681,14)]:bs.extend(range(off+(beg>>shift),off+(end>>shift)+1))
 return bs
def fetch_region(id,chrom='16',start=3800000,end=6100000):
 stem=f'{BASE}{id}/harmonised/{id}.h.tsv.gz';folder=DL/id;folder.mkdir(exist_ok=True)
 idx=folder/(id+'.h.tsv.gz.tbi')
 if not idx.exists():idx.write_bytes(request(stem+'.tbi'))
 meta=folder/'metadata.yaml'
 if not meta.exists():meta.write_bytes(request(stem+'-meta.yaml'))
 refs,cfg=load_tbi(idx.read_bytes());bins,linear=refs[chrom]
 chunks=[c for b in regbins(start-1,end) for c in bins.get(b,[])]
 minoff=linear[min((start-1)>>14,len(linear)-1)]
 chunks=[(a,b) for a,b in chunks if b>minoff]
 spans=sorted((a>>16,(b>>16)+65535) for a,b in chunks)
 merged=[]
 for a,b in spans:
  if merged and a<=merged[-1][1]+1:merged[-1][1]=max(b,merged[-1][1])
  else:merged.append([a,b])
 headfile=folder/'header.bgzf'
 if not headfile.exists():headfile.write_bytes(request(stem,0,65535))
 header=unpack_bgzf(headfile.read_bytes()).splitlines()[0].decode().strip()
 ncol=len(header.split('\t'));rows={}
 for j,(a,b) in enumerate(merged):
  path=folder/f'block_{a}_{b}.bgzf'
  if not path.exists():path.write_bytes(request(stem,a,b))
  for line in unpack_bgzf(path.read_bytes()).splitlines():
   parts=line.decode().strip().split('\t')
   if len(parts)!=ncol or parts[cfg['col_seq']-1]!=chrom:continue
   try:pos=int(parts[cfg['col_beg']-1])
   except ValueError:continue
   if start<=pos<=end:rows['\t'.join(parts)]=pos
 out=REG/f'{id}_GRCh38_16_{start}_{end}.tsv'
 out.write_text(header+'\n'+'\n'.join(sorted(rows,key=lambda x:rows[x]))+'\n',encoding='utf-8')
 info={'id':id,'url':stem,'region':[chrom,start,end],'build':'GRCh38','rows':len(rows),'index':cfg,'compressed_ranges':merged,'no_pvalue_filter':True}
 (REG/f'{id}_provenance.json').write_text(json.dumps(info,indent=2))
 print(id,len(rows),'rows',len(merged),'ranges',sum(b-a+1 for a,b in merged),'download bytes',flush=True)
if __name__=='__main__':
 with concurrent.futures.ThreadPoolExecutor(2) as ex:list(ex.map(fetch_region,['GCST90018673','GCST90018893']))
