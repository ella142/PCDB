from network import *
import re,io,zipfile,sys,json,csv,concurrent.futures,random
from pathlib import Path
DB=P/'database'
SRC=Path('D:/document/aiformaterials/crystaldb/data/derived/cod_powder_supplement_20261103_v1')
HKL=Path('D:/document/aiformaterials/ai4/single_crystal_xray/cod/raw2')
C=DB/'online_cif'; H=DB/'online_hkl'
C.mkdir(exist_ok=True);H.mkdir(exist_ok=True)
def ids(file):
    return {l.split('\t')[0] for l in (DB/file).read_text().splitlines() if l}
def fetch_cifs(g):
    g=[a for a in g if not (C/(a+'.cif')).exists()]
    if not g:return
    url=BASE+'result?format=zip&id='+','.join(g)+'&include_duplicates=1&include_errors=1&include_theoretical=1'
    for i in range(4):
        try:
            with requests.get(url,timeout=(12,85)) as r:
                r.raise_for_status()
                z=zipfile.ZipFile(io.BytesIO(r.content))
                when=utc()
                files=[]
                for name in z.namelist():
                    cid=Path(name).stem
                    if cid not in g or not name.endswith('.cif'):continue
                    b=z.read(name)
                    if not re.search(rb'(?im)^data_'+cid.encode()+rb'\s',b):continue
                    p=C/(cid+'.cif')
                    p.with_suffix('.tmp').write_bytes(b)
                    p.with_suffix('.tmp').replace(p)
                    files.append(cid)
                with (DB/'batches.jsonl').open('a') as f:
                    f.write(json.dumps(dict(time=when,url=url,ids=files,bytes=len(r.content),checksum=sha(r.content)))+'\n')
                print(when,g[0],len(files),'of',len(g),len(r.content),flush=True)
                time.sleep(1.5)
                if files:break
        except Exception as e:
            print(utc(),g[0],len(g),str(e)[:140],flush=True)
            time.sleep(2+2*i)
            if i>=1 and len(g)>24:break
    extra=[a for a in g if not (C/(a+'.cif')).exists()]
    if extra and len(g)>1:
        k=(len(extra)+1)//2
        fetch_cifs(extra[:k]);fetch_cifs(extra[k:])
    elif extra: print('missing',extra,flush=True)
def collect(todo,n=85,workers=2):
    todo=[i for i in todo if not (C/(i+'.cif')).exists()]
    print(utc(),'to fetch',len(todo),flush=True)
    with concurrent.futures.ThreadPoolExecutor(workers) as ex:list(ex.map(fetch_cifs,[todo[i:i+n] for i in range(0,len(todo),n)]))
def powder():
    sizes={x['cod_id']:Path(x['local_path']).stat().st_size for x in csv.DictReader(open(SRC/'combined_inventory.csv',encoding='utf-8-sig'))}
    lst=ids('live_powder.tsv')
    a=sorted(lst-set(sizes));b=sorted(i for i in lst if sizes.get(i,0)>65000);c=sorted((lst&ids('cod_fobs.lst'))-set(a+b));d=sorted(lst-set(a+b+c))
    print('groups',*[len(x) for x in (a,b,c,d)])
    groups=[]
    for items in [a,b,c,d]:
        g=[];size=0
        for cid in items:
            g.append(cid);size+=sizes.get(cid,0)
            if len(g)>=175 or size>14000000:
                groups.append(g);g=[];size=0
        if g:groups.append(g)
    with concurrent.futures.ThreadPoolExecutor(2) as ex:list(ex.map(fetch_cifs,groups))
if __name__=='__main__':
    if sys.argv[1]=='powder':powder()
    else:collect(sorted(ids(sys.argv[1])),int(sys.argv[2]) if len(sys.argv)>2 else 80)

