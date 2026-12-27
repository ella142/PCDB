from acquire import *
EXTRA=Path('D:/document/aiformaterials/crystaldb/data/single_crystal/cod/hkl')
def mirror(k):
    return HKL/k[0]/k[1:3]/k[3:5]/(k+'.hkl')
def hpath(k):
    for p in [H/(k+'.hkl'),DB/'rsync_hkl'/k[0]/k[1:3]/k[3:5]/(k+'.hkl'),P/'raw'/('COD_'+k)/('COD_'+k+'.hkl'),mirror(k),EXTRA/(k+'.hkl')]:
        if p.is_file():return p
def retrieve(lst):
    for retry in range(3):
        for k in lst:
            if (H/(k+'.hkl')).exists():continue
            host='https://qiserver.ugr.es/cod/' if retry!=1 else BASE
            t=time.monotonic()
            try:
                url=host+k+'.hkl'
                r=requests.get(url,timeout=(18,55))
                r.raise_for_status();b=r.content
                assert re.search(rb'(?im)^data_',b) and (k+'.hkl').encode() in b[:1800],b[:70]
                (H/(k+'.hkl.part')).write_bytes(b)
                (H/(k+'.hkl.part')).replace(H/(k+'.hkl'))
                with open(DB/'hkl_fetch.jsonl','a') as f:f.write(json.dumps(dict(cod_id=k,time=utc(),url=url,checksum=sha(b)))+'\n')
                print(utc(),k,len(b),flush=True)
            except Exception as e:print(utc(),k,str(e)[:130],flush=True)
            time.sleep(max(.5,10-(time.monotonic()-t)))
if __name__=='__main__':
    if not (H/'3000356.hkl').exists() and (DB/'3000356.hkl').exists():
        b=(DB/'3000356.hkl').read_bytes()
        (H/'3000356.hkl').write_bytes(b)
        with open(DB/'hkl_fetch.jsonl','a') as f:f.write(json.dumps(dict(cod_id='3000356',time=datetime.datetime.fromtimestamp((DB/'3000356.hkl').stat().st_mtime,datetime.timezone.utc).isoformat(),url=BASE+'3000356.hkl',checksum=sha(b)))+'\n')
    a=sorted((k for k in ids('hkl_missing.lst') if not hpath(k)),reverse=True)
    if len(sys.argv)>1:a=sorted(ids(sys.argv[1]))
    print(len(a),a[:10],flush=True);retrieve(a)

