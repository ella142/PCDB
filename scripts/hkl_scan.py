from acquire import *
import collections
def scan():
    files={p.stem:p for p in HKL.glob('*/*/*/*.hkl')}
    active=ids('cod_fobs.lst')|{l.split('\t')[0] for l in (DB/'live_inventory.tsv').read_text().splitlines() if l.endswith('\t1')}
    print('hkl mirror',len(files),'flag',len(active),'missing',len(active-files.keys()),sorted(active-files.keys())[:35])
    (DB/'hkl_missing.lst').write_text(''.join(i+'\n' for i in sorted(active-files.keys())))
    ck=DB/'hkl_scan.tsv'
    done=ids('hkl_scan.tsv') if ck.exists() else set()
    pd=ids('live_powder.tsv')
    files=sorted(files.values(),key=lambda p:(p.stem not in pd,p.stem))
    with ck.open('a',encoding='utf8') as out:
        for n,p in enumerate(files):
            if p.stem in done: continue
            b=p.read_bytes(); bb=b.lower()
            found=b'_pd_' in bb or b'_pd.' in bb
            tags=sorted(set(x.decode('ascii') for x in re.findall(rb'(?m)^\s*(_pd[_.][a-z0-9_.-]+)',bb))) if found else []
            rev=re.search(rb'\$Revision: (\d+)',b[:500])
            print(p.stem,len(b),sha(b),rev[1].decode() if rev else '',','.join(tags),sep='\t',file=out)
            if not n%2000:out.flush();print(utc(),n,p,flush=True)
    print(utc(),'complete')
if __name__=='__main__':scan()

