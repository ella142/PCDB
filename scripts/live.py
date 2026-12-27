from network import *
import pymysql,sys,zipfile,io,re,json
def query():
    for host in ['sql.crystallography.net','www.crystallography.net','qiserver.ugr.es']*2:
        try:
            with pymysql.connect(host=host,user='cod_reader',database='cod',connect_timeout=22,read_timeout=150,charset='utf8mb4') as db:
                with db.cursor() as c:
                    for name,q in [('powder',"select file,method,svnrevision,flags,duplicateof from data where method like '%powder%' order by file"),('inventory',"select file,svnrevision,if(flags like '%has Fobs%',1,0) from data order by file")]:
                        c.execute(q)
                        rows=c.fetchall()
                        (P/f'database/live_{name}.tsv').write_text(''.join('\t'.join(str(v or '') for v in row)+'\n' for row in rows),encoding='utf8')
                        print(utc(),host,q,len(rows),flush=True)
                    return
        except Exception as e: print(utc(),host,repr(e),flush=True)
def rest():
    for url,dest in [('result?format=lst&strictmin=1&include_duplicates=1&include_errors=1&include_theoretical=1','all'),('result?format=lst&vmin=1&vmax=999999999&include_duplicates=1&include_errors=1&include_theoretical=1','vol'),('result?format=lst&minZ=1&maxZ=10000000&include_duplicates=1&include_errors=1&include_theoretical=1','z'),('result?format=zip&id=1502751,3000356&include_duplicates=1&include_errors=1&include_theoretical=1','batch.zip'),('3000356.hkl','3000356.hkl'),('result?format=lst&amin=0.001&amax=999999&include_duplicates=1&include_errors=1&include_theoretical=1','amin')]:
        try:
            r=requests.get(BASE+url,timeout=100)
            print(utc(),r.status_code,r.url,len(r.content),r.content[:45],flush=True)
            if r.ok and r.content: (P/'database'/dest).write_bytes(r.content)
        except Exception as e:print(utc(),e,flush=True)
        time.sleep(1.5)
if __name__=='__main__':globals()[sys.argv[1]]()

