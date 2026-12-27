"""Download verified CIF members from ZIP responses. Retain verified files between attempts."""
from acquire import *
import io,zipfile
lock=threading.Lock()
def members(data):
    try:
        with zipfile.ZipFile(io.BytesIO(data)) as archive:
            for item in archive.infolist():
                if item.is_dir():continue
                try:yield item.filename,archive.read(item)
                except (OSError,zipfile.BadZipFile,RuntimeError):continue
    except (OSError,zipfile.BadZipFile,EOFError):
        return
def transfer(args):
    j,g=args
    g=[i for i in g if not (C/(i+'.cif')).exists()]
    if not g:return
    url='https://qiserver.ugr.es/cod/result?format=zip&id='+','.join(g)+'&include_duplicates=1&include_errors=1&include_theoretical=1'
    data=bytearray();err=''
    try:
        with requests.get(url,stream=True,timeout=(20,60)) as r:
            r.raise_for_status()
            for buf in r.iter_content(16384):data+=buf
    except Exception as e:err=str(e)[:110]
    received=[];when=utc()
    for name,b in members(data):
        cid=Path(name).stem
        if cid not in g or not name.endswith('.cif') or not re.search(rb'(?im)^data_'+cid.encode()+rb'\s',b):continue
        p=C/(cid+'.cif')
        p.with_suffix('.part').write_bytes(b)
        p.with_suffix('.part').replace(p)
        received.append(cid)
    with lock:
        with (DB/'batches.jsonl').open('a') as f:f.write(json.dumps(dict(time=when,url=url,ids=received,bytes=len(data),checksum=sha(data),error=err))+'\n')
        print(when,j,g[0],len(received),'of',len(g),len(data),err)
    time.sleep(2)
def run():
    sizes={x['cod_id']:int(x['bytes']) for x in csv.DictReader(open(DB/'prior_powder_manifest.csv',encoding='utf-8-sig'))}
    desired=ids('live_powder.tsv')
    if (DB/'extra_cifs.lst').exists():desired.update(ids('extra_cifs.lst'))
    for step in range(9):
        todo=desired-{p.stem for p in C.glob('*.cif')}
        print(utc(),'pass',step,'pending',len(todo))
        if not todo:break
        groups=[];g=[];size=0
        for k in sorted(todo,reverse=bool(step%2)):
            g.append(k);size+=sizes.get(k,20000)
            if len(g)>=210 or size>=max(2000000,11500000-step*1500000):
                groups.append(g);g=[];size=0
        if g:groups.append(g)
        with concurrent.futures.ThreadPoolExecutor(2) as ex:list(ex.map(transfer,enumerate(groups,step*101)))
    print(utc(),'remaining',len(desired-{p.stem for p in C.glob('*.cif')}))
if __name__=='__main__':run()

