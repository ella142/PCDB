"""Complete per-file provenance and index the exported manifest in SQLite."""
from finalize import *
from profiles import Y
import re


def phase_count_integer(con):
    """Give reported counts integer affinity while retaining '' for unknown counts."""
    types={row[1]:row[2] for row in con.execute('PRAGMA table_info(cbd_profiles)')}
    if types['phase_count'].upper()=='INTEGER':
        return
    for (value,) in con.execute('SELECT DISTINCT phase_count FROM cbd_profiles'):
        if value != '' and not re.fullmatch('[1-9][0-9]*', str(value)):
            raise ValueError('Invalid phase count in inventory')
    con.execute('ALTER TABLE cbd_profiles RENAME COLUMN phase_count TO old_count_text')
    con.execute("""ALTER TABLE cbd_profiles ADD COLUMN phase_count INTEGER
        CHECK (phase_count = '' OR (typeof(phase_count)='integer' AND phase_count > 0))""")
    con.execute('UPDATE cbd_profiles SET phase_count=old_count_text')
    con.execute('ALTER TABLE cbd_profiles DROP COLUMN old_count_text')


def main():
    got,hgot=provenance()
    alias=json.loads((P/'reports/hkl_link_checks.json').read_text('utf8'))
    retired={r['cod_id'] for r in alias if r['status']=='retracted'}
    links={r['cod_id']:r['related_fobs_code'] for r in alias if r['linked_file_available']}
    entries=list(csv.DictReader(open(OUT/'CBD_manifest.csv',encoding='utf-8-sig')))
    named={r['cod_id'] for r in entries}
    cifrows=[]
    tagged=set()
    def read_cif(path):
        key=path.stem; info=got[key]
        b=path.read_bytes()
        if b'_pd_' in b.lower() or b'_pd.' in b.lower():tagged.add(key)
        rev=re.search(rb'(?mi)\$Revision:\s*(\d+)',b[:1500])
        return (key,'cif',info.get('download_url') or BASE+key+'.cif',info['download_time'],len(b),sha(b),'downloaded',info.get('acquisition','COD REST ZIP'),str(RAW/f'COD_{key}'/f'COD_{key}.cif' if key in named else path)), (rev[1].decode() if rev else '')
    with concurrent.futures.ThreadPoolExecutor(3) as ex:
        cifrows=list(ex.map(read_cif,sorted(C.glob('*.cif'))))
    print(utc(),'CIF sources',len(cifrows),flush=True)
    hkl_rows={};matches=set();supplemental=set();primary_ids=set()
    for line in (DB/'hkl_scan.tsv').read_text('utf8').splitlines():
        if not line:continue
        k,size,digest,rev,tags=line.split('\t')
        primary_ids.add(k)
        hkl_rows[k]=(k,int(size),digest,rev,tags,'COD HKL mirror')
        if set(tags.split(','))&Y:matches.add(k)
    for k in ids('hkl_missing.lst')|set(hgot):
        path=hpath(k)
        if not path:continue
        b=path.read_bytes()
        t=sorted(set(x.decode('ascii') for x in re.findall(rb'(?m)^\s*(_pd[_.][a-z0-9_.-]+)',b.lower())))
        if set(t)&Y:matches.add(k)
        rev=re.search(rb'\$Revision:\s*(\d+)',b[:1500])
        hkl_rows[k]=(k,len(b),sha(b),rev[1].decode() if rev else '',','.join(t),'COD online' if k in hgot else 'Additional COD mirror')
        supplemental.add(k)
    con=sqlite3.connect(DBFILE,timeout=180)
    exp={k:str(rev) for k,rev in con.execute("select cod_id,svn_revision from cod_inventory")}
    valid_live={r[0] for r,rev in cifrows if r[0] in exp}
    badrev=[(r[0],rev,exp[r[0]]) for r,rev in cifrows if rev and exp.get(r[0])!=rev]
    unmarked=[r[0] for r,rev in cifrows if not rev]
    assert not badrev
    assert not (named-set(valid_live))
    flags={k for k, in con.execute('select cod_id from cod_inventory where hkl_available=1')}
    print('potential HKL profile outside candidates',sorted(matches-set(valid_live)))
    print('missing nonretracted HKL',sorted(flags-set(hkl_rows)-set(links)-retired))
    con.execute('CREATE TABLE IF NOT EXISTS hkl_inventory (cod_id TEXT PRIMARY KEY, bytes INTEGER, sha256 TEXT, source_revision TEXT, pd_tags TEXT, acquisition TEXT)')
    con.executemany('INSERT OR REPLACE INTO hkl_inventory VALUES(?,?,?,?,?,?)',hkl_rows.values())
    con.executemany('INSERT OR REPLACE INTO downloads VALUES(?,?,?,?,?,?,?,?,?)',[r for r,rev in cifrows])
    con.executemany('UPDATE cod_inventory SET checksum=? WHERE cod_id=?',[(r[5],r[0]) for r,rev in cifrows])
    con.executemany('UPDATE cod_inventory SET hkl_scanned=1 WHERE cod_id=?',[(k,) for k in supplemental|set(links)])
    for k,h in hgot.items():
        path=hpath(k)
        if path and k not in named:
            con.execute('INSERT OR REPLACE INTO downloads VALUES(?,?,?,?,?,?,?,?,?)',(k,'hkl',h['url'],h['time'],path.stat().st_size,h['checksum'],'downloaded','COD online HKL',str(path)))
    for k in retired:
        con.execute("UPDATE cod_inventory SET hkl_available=0,cif_available=0,fail_reason='Live COD status retracted. No current HKL returned. Historic CIF was included in the archive screen.' WHERE cod_id=?",(k,))
        con.execute("insert or replace into downloads values(?,?,?,?,?,?,?,?,?)",(k,'hkl',BASE+k+'.hkl','',None,'','retracted','COD live record status and HKL retrieval log',''))
    con.execute('CREATE TABLE IF NOT EXISTS hkl_links (cod_id TEXT PRIMARY KEY, hkl_cod_id TEXT, link_basis TEXT)')
    con.executemany('INSERT OR REPLACE INTO hkl_links VALUES(?,?,?)',[(k,v,'_cod_database_fobs_code') for k,v in links.items()]+[(r['cod_id'],r['resource_id'],'_cod_database_fobs_code') for r in entries if r['cod_id']!=r['resource_id']])
    con.execute('CREATE TABLE IF NOT EXISTS cbd_profiles ('+','.join('"'+k+'" TEXT' for k in entries[0])+', PRIMARY KEY(sample_id))')
    existing={row[1] for row in con.execute('PRAGMA table_info(cbd_profiles)')}
    if 'T' not in existing:
        con.execute('ALTER TABLE cbd_profiles ADD COLUMN "T" TEXT')
    if 'phase_source' not in existing:
        con.execute('ALTER TABLE cbd_profiles ADD COLUMN "phase_source" TEXT')
    for key in ('radiation_source','radiation_source_evidence'):
        if key not in existing:
            con.execute(f'ALTER TABLE cbd_profiles ADD COLUMN "{key}" TEXT')
    phase_count_integer(con)
    # Drop sample IDs from an older manifest before reloading a revised release.
    con.execute('DELETE FROM cbd_profiles')
    cols=','.join('"'+key+'"' for key in entries[0])
    con.executemany('INSERT OR REPLACE INTO cbd_profiles ('+cols+') VALUES('+','.join(['?']*len(entries[0]))+')',[tuple(r.values()) for r in entries])
    con.execute('CREATE INDEX IF NOT EXISTS cbd_codid ON cbd_profiles(cod_id)')
    con.execute('CREATE INDEX IF NOT EXISTS cbd_profile_hash ON cbd_profiles(xy_sha256)')
    con.commit()
    review=con.execute('PRAGMA integrity_check').fetchone()[0]
    assert review=='ok'
    assert con.execute('select count(*) from cbd_profiles').fetchone()[0]==len(entries)
    records=[dict(zip(('cod_id','role','source_url','download_time','bytes','checksum','status','acquisition','local_file'),z)) for z in con.execute("select * from downloads where cod_id in (select cod_id from phase_mapping) order by cod_id,role")]
    con.execute('PRAGMA wal_checkpoint(TRUNCATE)')
    con.close()
    save_csv(OUT/'source_files.csv',list(records[0]),records)
    save_csv(OUT/'cell_volume_check.csv',['sample_id','cod_id','a','b','c','alpha','beta','gamma','cell_volume','cell_volume_recomputed','cell_volume_difference','cell_volume_difference_percent'],entries)
    save_csv(OUT/'field_coverage.csv',['field','populated_rows','empty_rows','percent_populated'],[dict(field=k,populated_rows=sum(bool(r[k]) for r in entries),empty_rows=sum(not r[k] for r in entries),percent_populated=round(sum(bool(r[k]) for r in entries)*100/len(entries),2)) for k in FIELD_NAMES])
    result=dict(downloaded_current_CIF_files=len(valid_live),CIFs_with_powder_tags=len(tagged),CIFs_with_revision_markers=len(cifrows)-len(unmarked),revision_mismatches=len(badrev),accepted_CIFs_without_revision_marker=sorted(named&set(unmarked)),accepted_source_files=len(records),HKLs_in_primary_mirror=len(primary_ids),other_HKLs_scanned=len(supplemental),primary_mirror_overlap_with_supplement=len(primary_ids&supplemental),distinct_HKL_file_IDs=len(primary_ids|supplemental),linked_HKL_aliases=links,retracted_HKL_records=len(retired),unresolved_active_HKL_ids=sorted(flags-set(hkl_rows)-set(links)-retired),unexamined_HKL_pd_candidates=sorted(matches-set(valid_live)),sqlite_integrity=review,updated_utc=utc())
    (P/'reports/source_accounting.json').write_text(json.dumps(result,indent=2)+'\n',encoding='utf8')
    print(json.dumps(result,indent=2))
if __name__=='__main__':main()
