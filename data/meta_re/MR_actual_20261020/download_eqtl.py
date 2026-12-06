import urllib.request,concurrent.futures,pathlib,json,time,threading,os,hashlib
ROOT=pathlib.Path(r'D:/study/bioinformatics/resource/PDAC_resis/data/meta_re/MR_actual_20261020')
URL='https://molgenis26.gcc.rug.nl/downloads/eqtlgen/cis-eqtl/SMR_formatted/cis-eQTL-SMR_20191212.tar.gz'
DEST=ROOT/'downloads/cis-eQTL-SMR_20191212.tar.gz'
STATE=ROOT/'downloads/eqtl_download_progress.json'
SIZE=1372512049; CHUNK=8*1024*1024
state=json.loads(STATE.read_text()) if STATE.exists() else {'url':URL,'size':SIZE,'completed':[]}
if not DEST.exists():
 with DEST.open('wb') as f:f.truncate(SIZE)
lock=threading.Lock(); done=set(state['completed']); start=time.time()
def fetch(i):
 if i in done:return
 a=i*CHUNK;b=min(SIZE,a+CHUNK)-1
 for attempt in range(4):
  try:
   req=urllib.request.Request(URL,headers={'Range':f'bytes={a}-{b}'})
   with urllib.request.urlopen(req,timeout=90) as r:
    if r.status!=206:raise RuntimeError('Range not honored')
    data=r.read()
   if len(data)!=b-a+1:raise RuntimeError('Truncated range')
   with DEST.open('r+b') as f:f.seek(a);f.write(data)
   with lock:
    done.add(i);state['completed']=sorted(done);STATE.write_text(json.dumps(state))
    if len(done)%8==0:print(f'{len(done)*CHUNK/1e6:.0f}/{SIZE/1e6:.0f} MB; elapsed {time.time()-start:.0f}s',flush=True)
   return
  except Exception:
   if attempt==3:raise
   time.sleep(2*(attempt+1))
with concurrent.futures.ThreadPoolExecutor(6) as ex:list(ex.map(fetch,range((SIZE+CHUNK-1)//CHUNK)))
h=hashlib.sha256()
with DEST.open('rb') as f:
 for b in iter(lambda:f.read(4*1024*1024),b''):h.update(b)
state['sha256']=h.hexdigest();state['complete']=True;STATE.write_text(json.dumps(state,indent=2))
print('DOWNLOAD COMPLETE',h.hexdigest(),flush=True)
