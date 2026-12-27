from acquire import *
import sqlite3,struct,shutil,collections
def connection():
    con=sqlite3.connect(DB/'cod_inventory.sqlite',timeout=120)
    con.execute('PRAGMA journal_mode=WAL')
    return con
def initialise():
    b=bytearray((DB/'central.bin').read_bytes())
    assert len(b)==53953812 and b[-65536:]==(DB/'tail.bin').read_bytes()
    struct.pack_into('<Q',b,len(b)-34,len(b)-98)
    struct.pack_into('<Q',b,len(b)-50,0)
    z=zipfile.ZipFile(io.BytesIO(b))
    assert len(z.filelist)==529218
    snap={p.filename[-11:-4]:p for p in z.filelist if re.search(r'/[0-9]{7}\.cif$',p.filename)}
    assert len(snap)==521901
    for f in ['resource.json','powder_manifest.csv','scan_summary.json','archive_inventory_summary.json']:
        if not (DB/('prior_'+f)).exists():shutil.copyfile(SRC/'full_snapshot'/f,DB/('prior_'+f))
    prior=json.loads((DB/'prior_resource.json').read_text())
    assert prior['size']==27107247440 and prior['etag'] in (P/'logs/central.headers').read_text()
    hits={x['cod_id']:x for x in csv.DictReader(open(DB/'prior_powder_manifest.csv',encoding='utf-8-sig'))}
    for k,r in hits.items():assert snap[k].file_size==int(r['bytes']) and snap[k].filename==r['archive_member']
    live={i:(rev,hkl) for i,rev,hkl in [l.split('\t') for l in (DB/'live_inventory.tsv').read_text().splitlines()]}
    powder=ids('live_powder.tsv')
    print('live',len(live),'archive',len(snap),'archive only',len(snap.keys()-live.keys()),'live only',len(live.keys()-snap.keys()),'powder',len(powder),'historical powder tags',len(hits),'outside current powder',len(hits.keys()-powder))
    missing=sorted(hits.keys()-powder);(DB/'archive_extra.lst').write_text(''.join(i+'\n' for i in missing))
    (DB/'new_ids.lst').write_text(''.join(i+'\n' for i in sorted(live.keys()-snap.keys()-powder)))
    db=connection()
    db.executescript('''
    CREATE TABLE IF NOT EXISTS cod_inventory(cod_id TEXT PRIMARY KEY,cif_available INTEGER,hkl_available INTEGER,scanned INTEGER,profile_found INTEGER,status TEXT,fail_reason TEXT,source_url TEXT,checksum TEXT,svn_revision INTEGER,powder_method INTEGER,archive_member INTEGER,prior_archive_pd_hit INTEGER,live_inventory INTEGER,hkl_scanned INTEGER DEFAULT 0,scan_source TEXT);
    CREATE TABLE IF NOT EXISTS archive_index(cod_id TEXT PRIMARY KEY,member TEXT,bytes INTEGER,compressed_bytes INTEGER,crc32 TEXT,header_offset INTEGER);
    CREATE TABLE IF NOT EXISTS downloads(cod_id TEXT,role TEXT,source_url TEXT,download_time TEXT,bytes INTEGER,checksum TEXT,status TEXT,acquisition TEXT,local_file TEXT,PRIMARY KEY(cod_id,role));
    CREATE TABLE IF NOT EXISTS phase_mapping(cbd_id TEXT,cod_id TEXT,profile_id TEXT,diffraction_id TEXT,source_role TEXT,block_name TEXT,intensity_tag TEXT,link_basis TEXT,PRIMARY KEY(cbd_id,cod_id));
    ''')
    db.executemany('INSERT OR IGNORE INTO archive_index VALUES(?,?,?,?,?,?)',((k,x.filename,x.file_size,x.compress_size,f'{x.CRC:08x}',x.header_offset) for k,x in snap.items()))
    def rows():
        for k in sorted(live.keys()|snap.keys()):
            rev,h=live.get(k,('',None))
            status='candidate_pending' if k in powder or k in hits else 'prior_archive_no_pd_tags' if k in snap else 'live_inventory_only'
            yield (k,1,int(h=='1') if h!=None else None,0,None,status,'',BASE+k+'.cif','',int(rev) if rev else None,int(k in powder),int(k in snap),int(k in hits),int(k in live),0,'')
    db.executemany('INSERT OR IGNORE INTO cod_inventory VALUES('+','.join(['?']*16)+')',rows())
    db.commit();db.close()
    print(utc(),'inventory complete')
if __name__=='__main__':initialise()

