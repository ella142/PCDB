from acquire import *
for host in ['https://crystallography.net/cod/','https://www.crystallography.net/cod/','https://qiserver.ugr.es/cod/']:
    with requests.Session() as s:
        for cid in ['3500171','3500173','3000355']:
            t=time.monotonic()
            try:
                r=s.get(host+cid+'.hkl',timeout=(14,40))
                print(utc(),host,cid,r.status_code,r.url,len(r.content),time.monotonic()-t,r.content[:24])
                if b'data_'+cid.encode() in r.content and not (H/(cid+'.hkl')).exists():
                    (H/(cid+'.hkl')).write_bytes(r.content)
                    with open(DB/'hkl_fetch.jsonl','a') as f:f.write(json.dumps(dict(cod_id=cid,time=utc(),url=r.url,checksum=sha(r.content)))+'\n')
            except Exception as e:print(utc(),host,repr(e))
            time.sleep(10)

