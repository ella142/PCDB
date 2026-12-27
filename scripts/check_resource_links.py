"""Resolve missing HKL aliases from the public COD file and candidate inventories."""
from fetch_hkl import *
from profiles import fields,get,parse,tag,Y
import pymysql
def main():
    missing=sorted(k for k in ids('hkl_missing.lst') if not hpath(k))
    output=DB/'link_checks';output.mkdir(exist_ok=True)
    info={}
    try:
        with pymysql.connect(host='sql.crystallography.net',user='cod_reader',database='cod',connect_timeout=20,read_timeout=60,charset='utf8mb4') as db:
            with db.cursor() as cur:
                cur.execute("select file,method,flags,duplicateof,status,svnrevision from data where file in ("+','.join(['%s']*len(missing))+")",tuple(missing))
                for k,method,flags,dup,status,rev in cur.fetchall():
                    info[str(k)]=dict(method=method,flags=flags,duplicateof=dup,status=status,svnrevision=rev)
        print('verified alias inventory',len(info))
    except Exception as e:print('catalogue access',str(e))
    todo=[k for k in missing if not (C/(k+'.cif')).exists() and not (output/(k+'.cif')).exists()]
    if todo:
        for host in [BASE,'https://crystallography.net/cod/','https://qiserver.ugr.es/cod/']:
            if not todo:break
            url=host+'result?format=zip&id='+','.join(todo)+'&include_duplicates=1&include_errors=1&include_theoretical=1'
            try:
                r=requests.get(url,timeout=(15,55))
                print(utc(),url,r.status_code,len(r.content),r.content[:12])
                z=zipfile.ZipFile(io.BytesIO(r.content))
                for member in z.namelist():
                    k=Path(member).stem;b=z.read(member)
                    if k in todo and member.endswith('.cif') and re.search(rb'(?mi)^data_'+k.encode()+rb'\s',b):
                        (output/(k+'.cif')).write_bytes(b)
                        with (output/'requests.jsonl').open('a') as f:print(json.dumps(dict(cod_id=k,url=url,time=utc(),sha256=sha(b),bytes=len(b))),file=f)
                todo=[k for k in todo if not (output/(k+'.cif')).exists()]
            except Exception as e:print(str(e))
            if todo:time.sleep(10)
    results=[]
    for k in missing:
        cp=C/(k+'.cif')
        if not cp.exists():cp=output/(k+'.cif')
        d=fields(parse(cp)[0]) if cp.exists() else {}
        ref=get(d,'_cod_database_fobs_code','_cod_related_diffrn_file_code')
        found=ref and hpath(ref)
        results.append(dict(cod_id=k,**info.get(k,{}),cif_checked=bool(d),related_fobs_code=ref,linked_file_available=bool(found),powder_tags_in_linked_file=bool(found and b'_pd_' in found.read_bytes().lower()),cif_powder_tags=bool(d and b'_pd_' in cp.read_bytes().lower())))
    (P/'reports'/'hkl_link_checks.json').write_text(json.dumps(results,indent=2)+'\n','utf8')
    print('unmatched',len(todo),'linked',sum(bool(r['linked_file_available']) for r in results),'powder hits',[r['cod_id'] for r in results if r['cif_powder_tags'] or r['powder_tags_in_linked_file']])
if __name__=='__main__':main()
