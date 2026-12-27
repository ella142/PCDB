from __future__ import annotations
from pathlib import Path
import datetime
import sys,csv,json,sqlite3,hashlib,shutil,collections,math,traceback
from plot_profiles import plot_one
from concurrent.futures import ProcessPoolExecutor
sys.path.insert(0,str(Path(__file__).resolve().parent))
from acquire import *
from profiles import loops,parse,fields,text,get,plain
from crystal import FIELD_NAMES,MORE,metadata as crystal_metadata,volume
from fetch_hkl import hpath
from zipfile import ZipFile, ZIP_DEFLATED
from manifest_rows import COLUMNS, MANIFEST, DETAILS, publish
from phase_evidence import enrich
OUT=P/'metadata';DATA=P/'dataset';RAW=P/'raw';DBFILE=DB/'cod_inventory.sqlite'
AXIS_LABEL={'2theta':'2θ (degrees)','tof':'Time of flight (µs)','d':'d-spacing (Å)','Q':'Q (Å⁻¹)'}
URL_BASE='https://www.crystallography.net/cod/'
def hashfile(path):
    h=hashlib.sha256()
    with path.open('rb') as f:
        for part in iter(lambda:f.read(1024*1024),b''):h.update(part)
    return h.hexdigest()
def offer_link(src,dest):
    dest.parent.mkdir(parents=True,exist_ok=True)
    if dest.exists():
        if not os.path.samefile(src,dest) and hashfile(src)!=hashfile(dest):raise ValueError('source differs from existing deposit '+str(dest))
        return
    if not src.is_relative_to(P):
        shutil.copy2(src,dest)
        return
    try:os.link(src,dest)
    except OSError:shutil.copy2(src,dest)
def save_csv(path,header,rows):
    path.parent.mkdir(parents=True,exist_ok=True)
    with path.open('w',newline='',encoding='utf-8-sig') as f:
        w=csv.DictWriter(f,fieldnames=header,extrasaction='ignore')
        w.writeheader()
        for row in rows:
            clean={k:(json.dumps(v,ensure_ascii=False,separators=(',',':')) if isinstance(v,(dict,list,tuple)) else v) for k,v in row.items()}
            w.writerow(clean)
def provenance():
    got={}
    f=DB/'batches.jsonl'
    if f.exists():
        for line in f.read_text(encoding='utf8').splitlines():
            try:batch=json.loads(line)
            except Exception:continue
            for k in batch.get('ids',[]):
                got[k]=dict(download_time=batch['time'],download_url=batch['url'],batch_sha256=batch['checksum'],batch_file_count=len(batch['ids']))
    h={}
    if (DB/'hkl_fetch.jsonl').exists():
        for line in (DB/'hkl_fetch.jsonl').read_text(encoding='utf8').splitlines():
            x=json.loads(line);x['download_time']=x.get('download_time',x.get('time',''));h[x['cod_id']]=x
    for path in C.glob('*.cif'):
        if path.stem not in got:
            stamp=datetime.datetime.fromtimestamp(path.stat().st_mtime,datetime.timezone.utc).isoformat(timespec='seconds')
            got[path.stem]=dict(download_time=stamp,download_url=URL_BASE+path.stem+'.cif' if path.stem=='4519550' else '',batch_sha256='',batch_file_count=1,acquisition='COD CIF retrieval, file write time recorded, no batch metadata')
    return got,h
def candidates():
    ids0=ids('live_powder.tsv')|ids('extra_cifs.lst')|ids('new_ids.lst')|{q.stem for q in C.glob('*.cif')}
    for csvpath in [DB/'hkl_scan.tsv']:
        if csvpath.exists():
            for line in csvpath.read_text(encoding='ascii',errors='ignore').splitlines():
                z=line.split('\t')
                if len(z)<5 or not z[4]:continue
                if any(t in {'_pd_meas_intensity_total','_pd_meas_counts_total','_pd_meas_counts','_pd_meas_intensity','_pd_proc_intensity_total','_pd_proc_intensity_net','_pd_proc_intensity','_pd_proc_counts_total','_pd_meas_counts_net','_pd_proc_intensity_obs'} for t in z[4].split(',')):
                    ids0.add(z[0])
    return ids0
def distinct_axis_hash(data):
    cols,_=data
    return hashlib.sha256(('\n'.join(x+'\t'+y for x,y in cols)+'\n').encode('ascii')).hexdigest()
def split_key(k):return BASE+k+'.cif'
def source_paths(cid,role):
    cif=C/(cid+'.cif')
    hkl=hpath(cid)
    if role=='cif' and cif.exists():return cif,hkl
    if role=='hkl' and hkl:return cif,hkl
    return cif if cif.exists() else None,hkl
def structure_doc(cid,scan,profile_doc,source_doc):
    if source_doc is not None:return next((b for b in source_doc if b.name==cid),source_doc[0])
    if profile_doc is not None:
        for b in profile_doc:
            if b.name==cid:return b
        phaseids=fields(scan).get('_pd_phase_id',[])
        blocks=fields(scan).get('_pd_phase_block_id',[])
        for name in blocks:
            match=[b for b in profile_doc if b.name==name]
            if len(match)==1:return match[0]
    return parse(C/(cid+'.cif'))[0] if (C/(cid+'.cif')).exists() else scan
def source_scan(selection=None):
    keys=sorted(candidates() if selection is None else selection,key=lambda z:int(z) if z.isdigit() else z)
    print(utc(),'profile candidates',len(keys),flush=True)
    result=[];excluded=[];bad=[];seen={}
    for ci,cid in enumerate(keys,1):
        cp=C/(cid+'.cif')
        hp=hpath(cid)
        if not cp.exists() and hp is None:
            excluded.append(dict(cod_id=cid,status='retrieval_failed',reason='CIF and associated HKL are unavailable locally'))
            continue
        try:
            b=cp.read_bytes() if cp.exists() else b''
            if hp is None and not re.search(rb'_pd[_.]',b,re.I):
                if not ci%500:print(utc(),'screened',ci,'accepted arrays',len(result),flush=True)
                continue
            cdoc=__import__('gemmi').cif.read_string(b) if b else None
        except Exception as e:
            bad.append(dict(cod_id=cid,role='cif',reason=str(e)));cdoc=None
        for role,path,doc in [('cif',cp,cdoc),('hkl',hp,None)]:
            if role=='hkl' and hp is None:continue
            if role=='cif' and cdoc is None:continue
            if role=='hkl':
                try:
                    hb=hp.read_bytes()
                    if not re.search(rb'_pd[_.]',hb,re.I):continue
                    doc=__import__('gemmi').cif.read_string(hb)
                except Exception as e:
                    bad.append(dict(cod_id=cid,role='hkl',reason=str(e)));continue
            model=structure_doc(cid,doc[0] if doc else None,cdoc,cdoc)
            # Coordinates and observed intensities must be recoverable from this
            # same source file. COD file association alone does not authorize a
            # cross-file scan-axis/intensity join.
            for rec,scan_meta,data,reason in loops(doc,role):
                ident=(cid,rec['block_name'],rec['intensity_tag'],rec['observation_source'],distinct_axis_hash(data) if data else reason)
                if data and ident in seen:
                    prior=seen[ident]
                    if prior['role']=='cif' or role=='hkl':
                        excluded.append(dict(cod_id=cid,role=role,reason='same observed series as retained CIF/HKL source',duplicate_of=prior['role'],block_name=rec['block_name'],intensity_tag=rec['intensity_tag']))
                        continue
                    else:
                        result.remove(prior)
                        excluded.append(dict(cod_id=cid,role='cif',reason='same observed series as retained HKL source',duplicate_of='hkl',block_name=rec['block_name'],intensity_tag=rec['intensity_tag']))
                entry=dict(cod_id=cid,role=role,source_path=path,profile_doc=fields(doc[0]),model_doc=fields(model),scan_meta=scan_meta,record=rec,data=data,reject_reason=reason)
                if data:
                    seen[ident]=entry;result.append(entry)
                else:excluded.append(dict(cod_id=cid,role=role,reason=reason,block_name=rec['block_name'],intensity_tag=rec['intensity_tag'],loop_rows=rec['loop_rows'],range_check=rec.get('unverified_ranges','')))
        if not ci%500: print(utc(),'scanned',ci,'accepted arrays',len(result),flush=True)
    return result,excluded,bad
def headers():
    return FIELD_NAMES+MORE+['axis_min','axis_max','loop_index','block_index','loop_rows','omitted_non_numeric_rows','run_id','download_url','profile_source_url','profile_source_download_time','source_role','value_uncertainty','declared_point_counts','hkl_provenance','hkl_download_time','hkl_source_revision','identical_xy_group','download_method','source_file_checksum','hkl_file_checksum','acquisition_provenance','source_profile_sha256','profile_point_uncertainty','reported_phase_table','field_sources','range_validation','source_revision','related_cod_ids','profile_status']
def write_data(entries,excluded,bad):
    entries.sort(key=lambda e:(int(e['cod_id']) if e['cod_id'].isdigit() else e['cod_id'],e['record']['block_name'],e['record']['block_index'],e['record']['loop_index'],e['record']['intensity_tag'],e['role']))
    got,hgot=provenance()
    manifest=[];mapping=[];success=[];records=[];evidence=[]
    tasks=[];pending_json=[];pool=ProcessPoolExecutor(max_workers=4)
    # Preserve the published CBD IDs, including gaps left by the filtering step.
    with (OUT/'original_to_same_file.csv').open(encoding='utf-8-sig',newline='') as lookup:
        ref=[r for r in csv.DictReader(lookup) if r['status']=='retained']
    keycols=('block_index','loop_index','intensity_tag')
    by_scan={(r['cod_id'],r['profile_source_file'],*(r[k] for k in keycols)):int(r['original_sample_id'][4:]) for r in ref}
    stable=[by_scan[(e['cod_id'],'COD_'+e['cod_id']+'.'+e['role'],*(str(e['record'][k]) for k in keycols))] for e in entries]
    if len(set(stable))!=len(entries) or len(entries)!=len(ref):
        raise ValueError('These source scans differ from the saved same-file release')
    groups=collections.defaultdict(list)
    for index,e in enumerate(entries):
        groups[distinct_axis_hash(e['data'])].append((stable[index],e['cod_id']))
    same={i:g for g in groups.values() if len(g)>1 for i,c in g}
    hashgroups=[dict(group='XY_'+str(g[0][0]).zfill(6),cbd_id='CBD_'+str(i).zfill(6),cod_id=cid,matching_rows=len(g)) for g in groups.values() if len(g)>1 for i,cid in g]
    save_csv(OUT/'identical_profiles.csv',['group','cbd_id','cod_id','matching_rows'],hashgroups)
    con=sqlite3.connect(DBFILE);con.execute('PRAGMA busy_timeout=60000')
    n=0
    for e in entries:
        n+=1;cid=e['cod_id'];rec=e['record'];meta=e['scan_meta'];cols,sigma=e['data']
        cbd=f'CBD_{stable[n-1]:06d}';profileid=f'CBD_PD_{stable[n-1]:06d}';rawdir=RAW/f'COD_{cid}'
        source_path=e['source_path'];cp=C/(cid+'.cif');hp=hpath(cid)
        local_prov=got.get(cid,{})
        doc=e['profile_doc']
        global_block=doc or {}
        model=e['model_doc']
        modelmeta=model or {}
        values=crystal_metadata(modelmeta,meta,rec,global_block)
        trace=enrich(values,cp,source_path,rec,cid)
        evidence.append(dict(sample_id=cbd,cod_id=cid,profile_source_file='COD_'+cid+'.'+e['role'],block_name=rec['block_name'],**trace))
        res=values.get('resource_id') or cid
        ext=hp is not None
        cf=cp if cp.exists() else None
        if cf:offer_link(cf,rawdir/('COD_'+cid+'.cif'))
        if ext:
            offer_link(hp,rawdir/('COD_'+cid+'.hkl'))
            hp=rawdir/('COD_'+cid+'.hkl')
        ds=DATA/cbd
        # Keep every deposit in raw, and only the scan source with each profile.
        scan_name=f"COD_{cid}.{e['role']}"
        ds.mkdir(parents=True,exist_ok=True)
        sources={p.name for p in ds.iterdir() if p.suffix.lower() in ('.cif','.hkl')}
        if sources - {scan_name}:
            raise FileExistsError(f'Unexpected existing source in {ds}: {sources}')
        offer_link(rawdir/scan_name,ds/scan_name)
        xy='profile.xy';xy_path=ds/xy
        with xy_path.open('w',newline='\n',encoding='ascii') as f:
            for x,y in cols:f.write(x+' '+y+'\n')
        xyhash=hashfile(xy_path)
        if '--metadata-only' not in sys.argv or not (ds/'profile.png').exists():
            tasks.append(pool.submit(plot_one,(str(ds),cbd,cid,rec['axis_type'],rec['observation_source'],rec['intensity_tag'])))
        cp_hash=hashfile(cf) if cf else ''
        hp_hash=hashfile(hp) if ext else ''
        now=local_prov.get('download_time','')
        if not now and e['role']=='hkl' and cid in hgot:now=hgot[cid]['download_time']
        run=meta.get('_pd_block_id',[''])[0]
        mapping.append(dict(cbd_id=cbd,cod_id=cid,profile_id=profileid,diffraction_id=res,source_role=e['role'],block_name=rec['block_name'],intensity_tag=rec['intensity_tag'],link_basis='observed intensity and scan axis in same CIF file' if e['role']=='cif' else 'observed intensity and scan axis in same HKL file'))
        base={x:'' for x in FIELD_NAMES+MORE}
        base.update({k:values.get(k,'') for k in FIELD_NAMES+MORE})
        hd=hgot.get(cid,{})
        hc=hd.get('time','') if ext else ''
        hmode=('COD online download' if hd else 'existing COD HKL mirror') if ext else ''
        hm=re.search(rb'(?mi)\$Revision:\s*(\d+)',hp.read_bytes()[:1500]) if hp else None
        grouped=same.get(stable[n-1],[])
        primary=e['role']
        res_url=URL_BASE+cid+'.'+primary
        axis=rec['axis_type']
        if axis in ('tof','2theta'):
            base.update(measurement_min=rec['measurement_min'],measurement_max=rec['measurement_max'])
        base.update(axis_min=rec['measurement_min'],axis_max=rec['measurement_max'],run_id=run,
            sample_id=cbd,resource_id=res,cbd_id=cbd,cod_id=cid,profile_id=profileid,diffraction_id=res,
            profile_source_file='COD_'+cid+'.'+primary,source_role=primary,
            profile_file=xy,source_url=URL_BASE+cid+'.cif',download_url=local_prov.get('download_url',''),
            download_time=now,checksum=cp_hash or hp_hash,source_file_checksum=cp_hash,hkl_file_checksum=hp_hash,
            profile_source_url=res_url,profile_source_download_time=hc if primary=='hkl' else now,
            source_profile_sha256=hp_hash if primary=='hkl' else cp_hash,hkl_provenance=hmode,
            hkl_download_time=hc,hkl_source_revision=hm[1].decode() if hm else '',
            acquisition_provenance='CIF from COD online'+('; HKL from '+hmode if ext else ''),
            download_method=local_prov.get('acquisition','COD REST ZIP'),
            profile_point_uncertainty='metadata.json' if sigma else '',
            reported_phase_table=values.get('reported_phase_table',{}),field_sources=values.get('field_sources',{}),
            range_validation={k:rec[k] for k in ('range_min','range_inc','range_max','endpoint_difference','endpoint_tolerance','expected_point_count','coordinate_metadata_source','axis_count_confirmation','increment_rounding_bound','tolerance_basis') if k in rec},
            source_revision='',related_cod_ids=' | '.join(sorted({code for _,code in grouped if code!=cid})),
            identical_xy_group='XY_'+str(grouped[0][0]).zfill(6) if grouped else '',
            profile_status='observed profile',xy_sha256=xyhash,value_uncertainty=values.get('value_uncertainty',{}))
        base['file_roles(cif/hkl)']=primary
        for k in ('block_name','block_index','loop_index','axis_type','axis_tag','axis_method','axis_unit','observation_source','intensity_tag','point_count','loop_rows','omitted_non_numeric_rows','declared_point_counts'):
            base[k]=rec.get(k,'')
        if cf:
            m=__import__('re').search(rb'(?mi)\$Revision: (\d+)',cf.read_bytes()[:500])
            base['source_revision']=m[1].decode() if m else ''
        jsonrow=dict(base)
        jsonrow['journal']=values['journal']
        jsonrow['classification_and_temperature']=trace
        jsonrow['source_file']=(ds/scan_name).relative_to(P).as_posix()
        for fmt,available in [('cif',cf),('hkl',ext)]:
            origin=ds if fmt==primary else rawdir
            jsonrow['original_cod_'+fmt+'_path']=(origin/f'COD_{cid}.{fmt}').relative_to(P).as_posix() if available else ''
        jsonrow['files']={name:dict(size_bytes=(ds/name).stat().st_size,sha256=digest)
                          for name,digest in [(base['profile_file'],xyhash),(scan_name,base['source_profile_sha256'])]}
        jsonrow['profile_extraction']=rec
        jsonrow['profile_axis']=dict(type=rec['axis_type'],unit=rec['axis_unit'],tag=rec['axis_tag'],extraction=rec['axis_method'],point_count=len(cols),range_check=base['range_validation'])
        jsonrow['value_uncertainty']={k:values['value_uncertainty'][k] for k in values.get('value_uncertainty',{})}
        jsonrow['value_uncertainty']['profile_point_uncertainty']=[dict(source_row=i,coordinate_sigma=sx,intensity_sigma=sy) for i,sx,sy in sigma]
        jsonrow['profile_point_uncertainty']=base['profile_point_uncertainty']
        tokens=values.get('reported_numeric_tokens',{}).copy()
        jsonrow['reported_instrument_fields']={k:tokens.pop(k) for k in ('reported_probe','reported_target','wavelength_reported') if k in tokens}
        jsonrow['reported_numeric_tokens']=tokens
        if rec.get('omitted_row_numbers'):
            original=parse(source_path)[rec['block_index']]
            lp=[item.loop for item in original if item.loop][rec['loop_index']]
            v=lp.values;w=lp.width()
            jsonrow['omitted_rows']={'original_columns':list(lp.tags),'rows':[{'source_row':i,'tokens':v[(i-1)*w:i*w]} for i in rec['omitted_row_numbers']]}
        jsonrow['download_provenance']=dict(url=base['source_url'],download_time=now,sha256=cp_hash or hp_hash,source_revision=base['source_revision'],acquisition=base['acquisition_provenance'])
        jsonrow['run_id']=run
        jsonrow['download_provenance'].update(batch_url=base['download_url'],batch_sha256=local_prov.get('batch_sha256',''),download_method=base['download_method'])
        if ext:jsonrow['hkl_download_provenance']=dict(url=hd.get('url',URL_BASE+cid+'.hkl'),download_time=hc,sha256=hp_hash,acquisition=hmode,source_revision=base['hkl_source_revision'])
        pending_json.append((ds,jsonrow))
        manifest.append(base)
        records.append((cid,e['role'],source_path,cp,hp,base,rec,values,local_prov))
        if cf:
            durl=local_prov.get('download_url') or URL_BASE+cid+'.cif'
            con.execute('INSERT OR REPLACE INTO downloads VALUES(?,?,?,?,?,?,?, ?,?)',(cid,'cif',durl,now,cf.stat().st_size,cp_hash,'downloaded',local_prov.get('acquisition','COD REST API current CIF'),str(rawdir/('COD_'+cid+'.cif'))))
        if ext:
            hd=hgot.get(cid,{})
            hurl=hd.get('url','https://www.crystallography.net/cod/'+cid+'.hkl')
            htime=hd.get('download_time',hd.get('time',''))
            con.execute('INSERT OR REPLACE INTO downloads VALUES(?,?,?,?,?,?,?, ?,?)',(cid,'hkl',hurl,htime,hp.stat().st_size,hp_hash,'downloaded',hmode,str(hp)))
        success.append(dict(cbd_id=cbd,cod_id=cid,profile_id=profileid,resource_id=res,axis=rec['axis_type'],source=e['role'],points=len(cols),xy_sha256=xyhash))
        if not n%100: print(utc(),'written',n,flush=True)
    for q,t in enumerate(tasks,1):
        t.result()
        if not q%200:print(utc(),'plots ready',q,flush=True)
    pool.shutdown()
    part=DETAILS.with_suffix('.zip.part')
    with ZipFile(part,'w',compression=ZIP_DEFLATED,compresslevel=3) as supplement:
        for ds,js in pending_json:
            png=ds/'profile.png'
            js['files']['profile.png']=dict(size_bytes=png.stat().st_size,sha256=hashfile(png))
            supplement.writestr(f'{ds.name}/metadata.json',json.dumps(js,indent=2,ensure_ascii=False)+'\n')
    part.replace(DETAILS)
    save_csv(OUT/'CBD_manifest.csv',headers(),manifest)
    save_csv(MANIFEST,COLUMNS,manifest)
    alias=MANIFEST.with_name('manifest_updated.csv')
    if alias.is_file() and alias!=MANIFEST:
        shutil.copyfile(MANIFEST,alias)
    save_csv(OUT/'classification_evidence.csv',list(evidence[0]),evidence)
    publish()
    save_csv(OUT/'phase_mapping.csv',['cbd_id','cod_id','profile_id','diffraction_id','source_role','block_name','intensity_tag','link_basis'],mapping)
    exhead=sorted(set().union(*(r.keys() for r in excluded))) if excluded else ['cod_id','reason']
    save_csv(OUT/'profile_exclusions.csv',exhead,excluded)
    save_csv(OUT/'parse_errors.csv',['cod_id','role','reason'],bad)
    con.execute('DELETE FROM phase_mapping')
    con.executemany('INSERT OR REPLACE INTO phase_mapping VALUES(?,?,?,?,?,?,?,?)',[(x['cbd_id'],x['cod_id'],x['profile_id'],x['diffraction_id'],x['source_role'],x['block_name'],x['intensity_tag'],x['link_basis']) for x in mapping])
    found={e['cod_id'] for e in entries}
    cands=candidates()
    con.execute("UPDATE cod_inventory SET scanned=1,profile_found=0,status='official_2025_archive_scan_found_no_pd_tags',fail_reason=NULL WHERE archive_member=1 AND prior_archive_pd_hit=0")
    failed={x['cod_id'] for x in excluded if x.get('reason')=='CIF and associated HKL are unavailable locally'}
    parse_failed={x['cod_id'] for x in bad}
    no_profile=cands-found-failed-parse_failed
    con.executemany("UPDATE cod_inventory SET scanned=1,profile_found=0,status='confirmed_no_extractable_observed_profile',fail_reason=NULL WHERE cod_id=?",[(i,) for i in no_profile])
    con.executemany("UPDATE cod_inventory SET scanned=1,profile_found=0,status='download_failed',fail_reason=? WHERE cod_id=?",[(x['reason'],x['cod_id']) for x in excluded if x.get('reason')=='CIF and associated HKL are unavailable locally'])
    con.executemany("UPDATE cod_inventory SET scanned=1,profile_found=0,status='parse_failed',fail_reason=? WHERE cod_id=?",[(x['reason'],x['cod_id']) for x in bad])
    hkl_scanned=[line.split('\t',1)[0] for line in (DB/'hkl_scan.tsv').read_text(encoding='ascii',errors='ignore').splitlines() if line.strip()]
    con.executemany("UPDATE cod_inventory SET hkl_scanned=1,scan_source='COD full HKL mirror parsed locally' WHERE cod_id=?",[(i,) for i in hkl_scanned])
    con.execute("UPDATE cod_inventory SET scan_source='Prior complete COD 2025 archive tag scan, verified index' WHERE status='official_2025_archive_scan_found_no_pd_tags'")
    con.executemany("UPDATE cod_inventory SET scanned=1,profile_found=1,status='profile_extracted',fail_reason=NULL,checksum=? WHERE cod_id=?",[(r[5]['checksum'],r[0]) for r in records])
    con.execute("UPDATE cod_inventory SET scan_source='Downloaded COD CIF, candidate loop validation and available HKL' WHERE status IN ('profile_extracted','confirmed_no_extractable_observed_profile')")
    con.execute("UPDATE cod_inventory SET hkl_scanned=1,hkl_available=1 WHERE cod_id IN (select cod_id from downloads where role='hkl')")
    con.commit()
    counts=dict(candidate_cod_ids=len(cands),matched_observed_profile_COD_ids=len(found),accepted_profile_rows=len(manifest),raw_measurement_rows=sum(r['observation_source']=='raw measurement' for r in manifest),processed_observation_rows=sum(r['observation_source']=='processed observation' for r in manifest),profile_sources=dict(collections.Counter(r['profile_source_file'].rsplit('.',1)[-1] for r in manifest)),axes=dict(collections.Counter(r['axis_type'] for r in manifest)),intensity_tags=dict(collections.Counter(r['intensity_tag'] for r in manifest)),distinct_COD_ids=len(found),downloaded_cif_count=sum((C/(i+'.cif')).exists() for i in cands),profile_directory_count=len(list(DATA.glob('CBD_*'))),excluded_rows=len(excluded),parse_error_rows=len(bad),hkl_mirror_complete_scan_rows=sum(1 for _ in open(DB/'hkl_scan.tsv',encoding='ascii',errors='ignore')) if (DB/'hkl_scan.tsv').exists() else 0,newer_than_archive_cif_candidate_ids=len(ids('new_ids.lst')),newer_than_archive_cifs_downloaded=len(ids('new_ids.lst')&{p.stem for p in C.glob('*.cif')}),live_inventory_records=len(ids('new_ids.lst')|{l.split('\t')[0] for l in (DB/'live_inventory.tsv').read_text(encoding='utf8').splitlines() if l}),live_powder_method_records=len(ids('live_powder.tsv')),historic_2025_archive_CIF_count=521901,historic_archive_pd_tag_CIF_count=5122,generated_utc=datetime.datetime.now(datetime.timezone.utc).isoformat())
    counts.update(unique_exact_xy_series=len(groups),identical_xy_groups=sum(len(g)>1 for g in groups.values()),total_xy_points=sum(r['point_count'] for r in manifest),
        axis_methods=dict(collections.Counter(r['axis_method'] for r in manifest)),live_ids_absent_from_archive=con.execute('select count(*) from cod_inventory where archive_member=0').fetchone()[0],
        profiles_with_attached_hkl=sum(r['source_role']=='hkl' for r in manifest),
        profiles_with_archived_hkl=sum(bool(r['hkl_file_checksum']) for r in manifest),
        one_profile_source_per_sample=True,
        scan_scope='Historical tag screen reused for the 2025 archive. Live powder-method entries, extra candidates and all IDs missing from the snapshot were downloaded. Older non-powder revisions were not all downloaded again.')
    (P/'reports'/'profile_coverage.json').write_text(json.dumps(counts,indent=2)+'\n',encoding='utf8')
    (P/'reports'/'profile_provenance.json').write_text(json.dumps(dict(cod_source_url='https://www.crystallography.net/cod/',cod_sql='sql.crystallography.net/cod, cod_reader SELECT only',public_API='https://www.crystallography.net/cod/result?format=zip&id=...',working_batch_provenance=str(DB/'batches.jsonl'),official_cod_archive='https://www.crystallography.net/archives/cod-cifs-mysql.zip',official_archive_release_last_modified='2025-02-09',live_inventory_records=535261,live_powder_records=5329,current_revision_audit='live_cif_revision_validation.json',api_mirror='University of Granada COD public mirror as required for resilient bulk current-file retrieval',rate_limit='Two bulk workers with a per-worker delay. Single-file HKL acquisition used a 10-second interval.',data_license='COD public-domain contributions. Please cite original data authors and COD.'),indent=2)+'\n',encoding='utf8')
    con.close()
    return counts
def main():
    import gzip
    cache=DB/'extracted_observations.jsonl.gz'
    if '--from-scan' in sys.argv:
        with gzip.open(cache,'rt',encoding='utf8') as f:
            excluded,bad=json.loads(next(f))
            entries=[json.loads(line) for line in f]
            for e in entries:e['source_path']=Path(e['source_path'])
    else:
        entries,excluded,bad=source_scan()
        with gzip.open(cache.with_suffix('.part'),'wt',encoding='utf8',compresslevel=2) as f:
            print(json.dumps([excluded,bad]),file=f)
            for e in entries:print(json.dumps(e,default=str,ensure_ascii=False),file=f)
        cache.with_suffix('.part').replace(cache)
        print('Staged',len(entries),'profiles',len(excluded),'exclusions',len(bad),'parse errors',flush=True)
        if '--scan-only' in sys.argv:return
    report=write_data(entries,excluded,bad)
    print(json.dumps(report,indent=2),flush=True)
if __name__=='__main__':main()

