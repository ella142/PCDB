from acquire import *
import subprocess
rsync=r'D:\document\aiformaterials\ai4\tools\msys64\usr\bin\rsync.exe'
def sync(kind,keys):
    d=DB/('rsync_'+kind);d.mkdir(exist_ok=True)
    fl=DB/(kind+'_request.txt')
    fl.write_text(''.join(f'{a[0]}/{a[1:3]}/{a[3:5]}/{a}.{kind}\n' for a in sorted(keys)),encoding='ascii')
    print(utc(),kind,len(keys))
    for i in range(5):
        cmd=[rsync,'-rtz','--partial','--contimeout=30','--timeout=100','--stats','--files-from=database/'+fl.name,'rsync://www.crystallography.net/'+kind+'/','database/'+d.name+'/']
        p=subprocess.run(cmd,cwd=P,capture_output=True,creationflags=subprocess.CREATE_NO_WINDOW)
        print(utc(),p.returncode,p.stdout[-800:],p.stderr[:400],flush=True)
        if p.returncode in (0,23):break
        time.sleep(10+i*3)
if __name__=='__main__':
    if sys.argv[1]=='hkl':
        keys=(ids('live_powder.tsv')&ids('cod_fobs.lst'))|ids('hkl_missing.lst')
        keys.update(Path(x).stem for x in (SRC/'full_snapshot/hkl_pd_marker_paths.txt').read_text().splitlines())
        sync('hkl',keys)
    else:sync('cif',ids(sys.argv[1]))

