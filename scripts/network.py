"""COD acquisition helpers. Never append unverified response ranges."""
import pathlib, requests,time,os,datetime,hashlib,threading
P=pathlib.Path(__file__).resolve().parents[1]
BASE='https://www.crystallography.net/cod/'
ZIP='https://www.crystallography.net/archives/cod-cifs-mysql.zip'
def utc():
    return datetime.datetime.now(datetime.timezone.utc).isoformat(timespec='seconds')
def sha(b):return hashlib.sha256(b).hexdigest()
def fetch_range(path,start,end,etag='"64fb7c550-62db1bbbe7b12"'):
    n=0
    with requests.Session() as s:
        while True:
            offset=start+(path.stat().st_size if path.exists() else 0)
            if offset==end: return
            assert offset<end
            stop=min(end,offset+8*1024**2)
            try:
                with s.get(ZIP,headers={'Range':f'bytes={offset}-{stop-1}','If-Range':etag,'Accept-Encoding':'identity'},timeout=(15,45),stream=True) as r:
                    assert r.status_code==206 and r.headers['Content-Range']==f'bytes {offset}-{stop-1}/27107247440' and r.headers['ETag']==etag,(r.status_code,r.headers)
                    with path.open('ab') as f:
                        for piece in r.iter_content(65536): f.write(piece)
                print(utc(),path.name,stop,end,flush=True)
                n=0
                time.sleep(.3)
            except Exception as e:
                print(utc(),offset,str(e),flush=True)
                n+=1
                if n>=12:raise
                time.sleep(min(30,n*2))
def get(url,out,check=lambda x:len(x)>0):
    if out.exists() and check(out.read_bytes()):return
    for n in range(5):
        try:
            with requests.get(url,timeout=(15,120)) as r:
                r.raise_for_status()
                data=r.content
                assert check(data),(len(data),data[:90])
                out.write_bytes(data)
                print(utc(),url,len(data),data[:45],flush=True)
                return
        except Exception as e:
            print(utc(),url,e,flush=True)
            if n==4:raise
            time.sleep(3+n*3)
if __name__=='__main__':
    import sys
    if sys.argv[1]=='index':fetch_range(P/'database/central.bin',27053293628,27107247440)
    if sys.argv[1]=='ids':
        for filt,key in [('has_fobs=1','fobs'),('id=1000000-9999999','ids'),('vmin=0.001','volume')]:
            try:get(BASE+'result.php?format=lst&include_duplicates=1&include_errors=1&include_theoretical=1&'+filt,P/('database/cod_'+key+'.lst'),lambda b:len(b)>400000 and b[:7].isdigit())
            except Exception as e: print(e)

