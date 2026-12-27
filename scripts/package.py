"""Create and verify a self-contained CBD release. Exclude the full acquisition cache."""
from network import *
from pathlib import Path
from zipfile import ZipFile,ZIP_DEFLATED,ZIP_STORED
import csv,json,sys,sqlite3
from manifest_rows import MANIFEST, read_rows, sample_json, radiation_evidence
def pack():
    final=P/'CBD_same_file_1405.zip'
    part=final.with_suffix('.zip.part')
    def add(z,p):
        z.write(p,p.relative_to(P).as_posix(),compress_type=ZIP_STORED if p.suffix=='.png' else ZIP_DEFLATED,compresslevel=None if p.suffix=='.png' else 3)
    if '--finish' not in sys.argv:
        with ZipFile(part,'w',allowZip64=True) as z:
            for folder in ['dataset','raw']:
                for i,p in enumerate(sorted((P/folder).glob('*/*')),1):
                    if p.is_file():add(z,p)
                    if i%1500==0:print(utc(),folder,i,flush=True)
        if '--stage' in sys.argv:return
    assert (P/'reports/source_accounting.json').exists()
    assert json.loads((P/'reports/final_validation.json').read_text('utf8'))['errors']==[]
    rows=read_rows()
    evidence=radiation_evidence()
    with ZipFile(part,'a',allowZip64=True) as z:
        for folder in ('config','examples','metadata','reports','scripts','tests'):
            for p in sorted(((P/folder).rglob('*') if folder in ('examples','reports') else (P/folder).iterdir())):
                if p.name.startswith('~$') or (folder=='metadata' and p.name in ('manifest.csv','manifest_updated.csv')):
                    continue
                if p.is_file() and p.name not in ('package_validation.json',):add(z,p)
        z.write(MANIFEST,'manifest.csv',compress_type=ZIP_DEFLATED,compresslevel=3)
        z.write(MANIFEST,'metadata/manifest.csv',compress_type=ZIP_DEFLATED,compresslevel=3)
        readme=(P/'README.md').read_text(encoding='utf8').replace('manifest_updated.csv','manifest.csv')
        z.writestr('README.md',readme,compress_type=ZIP_DEFLATED)
        for file in ('requirements.txt','database/cod_inventory.sqlite','database/prior_scan_summary.json','database/prior_resource.json','database/prior_powder_manifest.csv','database/prior_archive_inventory_summary.json','database/batches.jsonl','database/hkl_fetch.jsonl','database/hkl_scan.tsv','database/live_inventory.tsv','database/live_method.tsv','database/live_powder.tsv','database/extra_cifs.lst','database/new_ids.lst','database/hkl_missing.lst','logs/unit_tests.log','logs/central.headers','logs/sql.log','logs/hkl_scan.log','logs/fetch_hkl.log'):
            add(z,P/file)
    with ZipFile(part) as z:
        assert z.testzip() is None
        names=z.namelist()
        assert len(names)==len(set(names))
        n=len(list(csv.DictReader(open(P/'metadata/CBD_manifest.csv',encoding='utf-8-sig'))))
        for name in ('metadata.json','profile.xy','profile.png'):
            assert sum(s.startswith('dataset/') and s.endswith('/'+name) for s in names)==n
        assert z.read('metadata/CBD_manifest.csv')==(P/'metadata/CBD_manifest.csv').read_bytes()
        assert z.read('metadata/manifest.csv')==MANIFEST.read_bytes()
        assert len(rows)==n
        recorded={r['original_sample_id'] for r in csv.DictReader(z.read('metadata/original_to_same_file.csv').decode('utf-8-sig').splitlines()) if r['status']=='retained'}
        assert set(rows)==recorded
        assert set(x.split('/')[1] for x in names if x.startswith('dataset/'))==recorded
        assert all('COD_2021434.' not in x for x in names)
        assert z.read('metadata/manifest.csv')==z.read('manifest.csv')
        by_id={r['sample_id']:r for r in csv.DictReader(z.read('metadata/CBD_manifest.csv').decode('utf-8-sig').splitlines())}
        expected_files=set()
        for sid,row in rows.items():
            assert list(json.loads(z.read('dataset/'+sid+'/metadata.json')).items())==list(sample_json(row,evidence[sid]).items())
            detail=by_id[sid]
            role=row['file_roles(cif/hkl)']
            assert role==detail['source_role'] in ('cif','hkl')
            src=detail['profile_source_file']
            assert src==f"COD_{detail['cod_id']}.{role}"
            expected_files.update('dataset/'+sid+'/'+f for f in [src,'metadata.json','profile.xy','profile.png'])
        assert {s for s in names if s.startswith('dataset/')}==expected_files
        assert z.read('metadata/manifest.xlsx')==(P/'metadata/manifest.xlsx').read_bytes()
        if (P/'manifest.csv').is_file():
            assert z.read('manifest.csv')==(P/'manifest.csv').read_bytes()
        assert z.read('database/cod_inventory.sqlite')==(P/'database/cod_inventory.sqlite').read_bytes()
    part.replace(final)
    with final.open('rb') as f:digest=hashlib.file_digest(f,'sha256').hexdigest()
    final.with_suffix('.zip.sha256').write_text(digest+'  '+final.name+'\n',encoding='ascii')
    check=dict(archive=final.name,sha256=digest,bytes=final.stat().st_size,files=len(names),profile_folders=n,single_source_folders=n,crc_check='passed',manifest_and_database_match=True,completed_at_utc=utc())
    (P/'reports/package_validation.json').write_text(json.dumps(check,indent=2)+'\n','utf8')
    print(check)
if __name__=='__main__':pack()
