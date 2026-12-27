"""Check each published profile against the deposited CIF or HKL, and verify links."""
from __future__ import annotations
import csv, json, sys, sqlite3, math, hashlib, collections, os
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
from PIL import Image
from profiles import parse,loops,fields
from crystal import FIELD_NAMES
from network import P,utc
from decimal import Decimal
from functools import lru_cache
from zipfile import ZipFile
from manifest_rows import COLUMNS, DETAILS, read_rows, json_row, sample_json
from radiation import for_profile
from phase_counts import determine
from phase_evidence import phase_references, temperature, mass_ranking
DB=P/'database'
@lru_cache(maxsize=1)
def extended_records():
    # Each validation worker uses its own archive handle.
    return ZipFile(DETAILS)

def sha(path):
    with path.open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
def csvread(p):
    with p.open(encoding='utf-8-sig',newline='') as f:
        reader=csv.DictReader(f)
        assert len(reader.fieldnames)==len(set(reader.fieldnames))
        return list(reader)
def check_group(rows):
    errors=[]
    cid=rows[0]['cod_id'];raw=P/'raw'/('COD_'+cid)
    hashed={p.name:sha(p) for p in raw.iterdir() if p.is_file()}
    cp=raw/('COD_'+cid+'.cif');doc=parse(cp)
    expected={}
    phase_codes={}
    scans={}
    radiation={}
    model_block=next((b for b in doc if b.name==cid),doc[0])
    model=fields(model_block)
    for role in set(r['source_role'] for r in rows):
        representative=next(r for r in rows if r['source_role']==role)
        dep=parse(P/'dataset'/representative['sample_id']/representative['profile_source_file'])
        for rec,sm,data,reason in loops(dep,role):
            if data:
                key=(role,str(rec['block_index']),str(rec['loop_index']),rec['intensity_tag'])
                expected[key]=data,rec
                phase_codes[key]=phase_references(dep[rec['block_index']])
                scans[key]=sm
                radiation[key]=for_profile(sm,model,rec,len(dep)==1,
                                           role=='cif' and rec['block_name']==model_block.name)
    counts=collections.Counter()
    for r in rows:
        name=r['sample_id'];folder=P/'dataset'/name
        def require(test,msg):
            if not test:errors.append(name+' '+msg)
        require(r['profile_source_file']==f"COD_{r['cod_id']}.{r['source_role']}",
                'profile source filename and source role')
        j=json.loads(extended_records().read(f'{name}/metadata.json'))
        for k in FIELD_NAMES+['cbd_id','cod_id','profile_id','source_role','profile_source_file','download_time','source_url','checksum','axis_unit','axis_type','profile_file','point_count','cell_volume_recomputed','cell_volume_difference','cell_volume_difference_percent']:
            require(str(j[k])==r[k],'CSV/JSON mismatch '+k)
        src=r['profile_source_file']
        expected_names={src,'profile.xy','profile.png'}
        require({p.name for p in folder.iterdir()}==expected_names|{'metadata.json'},'sample file inventory')
        require(set(j['files'])==expected_names,'supplementary inventory')
        require(j['source_file']==(folder/src).relative_to(P).as_posix(),'profile source path')
        require(r['file_roles(cif/hkl)']==r['source_role'] in ('cif','hkl'),'source file role')
        require(sha(folder/src)==r['source_profile_sha256']==hashed[src]==j['files'][src]['sha256'],'sample vs raw checksum')
        for ext in ('cif','hkl'):
            filename=f'COD_{cid}.{ext}'
            path=folder/filename if filename==src else raw/filename
            original=path.relative_to(P).as_posix() if filename in hashed else ''
            require(j['original_cod_'+ext+'_path']==original,'deposit location '+ext)
            require(hashed.get(filename,'')==r['source_file_checksum' if ext=='cif' else 'hkl_file_checksum'],'deposit checksum '+ext)
        counts['sample_source_'+r['source_role']]+=1
        key=(r['source_role'],r['block_index'],r['loop_index'],r['intensity_tag'])
        require(key in expected,'observed array missing in source')
        if key not in expected:continue
        require(r['source']=='COD','source database')
        require(r['resource_id'].isdigit(),'COD resource identifier')
        source=radiation[key]
        for field in ('radiation_source','radiation_source_evidence'):
            require(source[field]==r[field]==j[field],'radiation mismatch '+field)
        require(all(j['classification_and_temperature'][k]==v for k,v in source.items()),'radiation evidence')
        counts['radiation '+r['radiation_source']]+=1
        phase=determine(model,scans[key],phase_codes[key],cid,r['block_name'],r['profile_source_file'],r['doi'])
        ev=j['classification_and_temperature']
        for k in ('phase_source','phase_count','phase_class'):
            require(str(phase[k])==r[k], 'phase determination '+k)
        for k,v in phase.items():
            require(ev[k]==v,'phase evidence '+k)
        counts['phase_source_'+r['phase_source']]+=1
        counts['phase_class_'+(r['phase_class'] or 'blank')]+=1
        require(type(j['phase_count']) is int if r['phase_count'] else j['phase_count']=='','phase count JSON type')
        temp,su,token,_,_=temperature(scans[key],model)
        require(r['T']==temp and j['value_uncertainty'].get('T','')==su,'temperature or uncertainty mismatch')
        require(j['reported_numeric_tokens'].get('T','')==token,'reported temperature token')
        mass=mass_ranking(model,scans[key],r['phase_count'],j['reported_phase_table'])
        require(mass['phase_class']==ev['mass_class'],'supplementary mass rank')
        for field in ['material_class','phase_class','phase_count','T']:
            counts[field+'_populated']+=bool(r[field])
        (pairs,sigmas),rec=expected[key]
        require(rec['axis_tag']==r['axis_tag'] and rec['axis_method']==r['axis_method'],
                'scan axis was not parsed from the profile source file')
        xy=folder/'profile.xy';png=folder/'profile.png'
        require(len(pairs)==int(r['point_count'])>1,'number of extracted points')
        with xy.open('rb') as f:
            for x,y in pairs:
                if f.readline()!=(x+' '+y+'\n').encode('ascii'):
                    errors.append(name+' source/XY coordinate or intensity mismatch');break
                if not (math.isfinite(float(x)) and math.isfinite(float(y))):errors.append(name+' invalid number');break
            require(f.read()==b'','extra XY data')
        require(sha(xy)==r['xy_sha256']==j['files']['profile.xy']['sha256'],'XY SHA-256')
        require(sha(png)==j['files']['profile.png']['sha256'],'PNG SHA-256')
        with Image.open(png) as im:
            require(im.width>=1000 and im.height>=500 and im.format=='PNG','invalid image')
            im.verify()
        require(r['axis_min']==rec['measurement_min'] and r['axis_max']==rec['measurement_max'],'coordinate limits')
        if r['axis_type'] in ('2theta','tof'):
            require(r['axis_min']==r['measurement_min'] and r['axis_max']==r['measurement_max'],'measurement limits')
        else: require(not r['measurement_min'] and not r['measurement_max'],'d or Q mislabeled as 2theta')
        if r['axis_type']=='tof': require(r['measurement_mode']=='tof' and not r['wavelength'],'TOF mode or wavelength')
        require(len(sigmas)==len(j['value_uncertainty']['profile_point_uncertainty']),'point uncertainties')
        require(len(pairs)+int(r['omitted_non_numeric_rows'])==int(r['loop_rows']),'source row accounting')
        if r['axis_method']=='range':
            lo=Decimal(rec['range_min']);step=Decimal(rec['range_inc']);hi=Decimal(rec['range_max'])
            err=abs(lo+(int(r['loop_rows'])-1)*step-hi)
            require(err<=Decimal(rec['endpoint_tolerance']),'grid outside tolerance')
            if err>abs(step):
                counts['grids_with_accumulated_increment_rounding']+=1
                require(Decimal(rec['axis_count_confirmation'])==int(r['loop_rows']),'rounded increment without matching declared count')
                require(err<=Decimal(rec['increment_rounding_bound']),'rounded-grid discrepancy')
            counts['validated_grids']+=1
        if all(r[k] for k in ('a','b','c','alpha','beta','gamma')):
            import gemmi
            cell=gemmi.UnitCell(*(float(r[k]) for k in ('a','b','c','alpha','beta','gamma')))
            require(math.isclose(cell.volume,float(r['cell_volume_recomputed']),abs_tol=1e-7,rel_tol=1e-11),'cell volume differs from Gemmi')
            if r['cell_volume']:require(math.isclose(cell.volume-float(r['cell_volume']),float(r['cell_volume_difference']),abs_tol=1e-7),'reported volume delta')
            counts['volume_recomputations']+=1
        counts['independently_reparsed_same_file_profiles']+=1;counts['source_series_checked']+=1;counts['valid_PNGs']+=1;counts['xy_points_checked']+=len(pairs)
        counts['omitted_source_rows']+=int(r['omitted_non_numeric_rows'])
        counts['rows_with_omissions']+=bool(int(r['omitted_non_numeric_rows']))
        counts['source_point_uncertainties']+=len(sigmas)
    return counts,errors
def audit():
    rows=csvread(P/'metadata/CBD_manifest.csv');mapping=csvread(P/'metadata/phase_mapping.csv')
    grouped=collections.defaultdict(list)
    for row in rows:grouped[row['cod_id']].append(row)
    errors=[];counts=collections.Counter()
    def require(test,msg):
        if not test:errors.append(msg)
    compact=read_rows()
    evidence=csvread(P/'metadata/classification_evidence.csv')
    by_sample={t['sample_id']:t for t in evidence}
    require(set(by_sample)==set(compact),'radiation evidence sample IDs')
    require(len(evidence)==len(compact),'evidence count')
    for item in evidence:
        row=compact.get(item['sample_id'],{})
        require(all(row.get(key)==item[key] for key in ('T','material_class','phase_class','phase_count','phase_source')),'evidence mismatch '+item['sample_id'])
    require(set(compact)=={r['sample_id'] for r in rows},'template CSV sample IDs')
    with ZipFile(DETAILS) as supplement:
        require(sorted(supplement.namelist())==sorted(f'{sid}/metadata.json' for sid in compact),'supplementary records')
    for r in rows:
        sid=r['sample_id']
        record=compact.get(sid,{})
        require(record=={k:r[k] for k in COLUMNS},'template vs extended manifest '+sid)
        jsonfile=P/'dataset'/sid/'metadata.json'
        require(json.loads(jsonfile.read_bytes(),object_pairs_hook=list)==list(sample_json(record,by_sample[sid]).items()),'sample metadata vs CSV and radiation evidence '+sid)
    counts['template_columns']=len(COLUMNS)
    counts['sample_json_rows_checked']=len(compact)
    require(len(rows)==len(mapping)>0,'mapping length mismatch')
    require(len({r['profile_id'] for r in rows})==len(rows),'duplicate profile IDs')
    comparison=csvread(P/'metadata/original_to_same_file.csv')
    kept={r['same_file_sample_id']:r for r in comparison if r['status']=='retained'}
    excluded={r['original_sample_id'] for r in comparison if r['status']=='excluded'}
    require(len({r['original_sample_id'] for r in comparison})==len(comparison)==len(kept)+len(excluded),'ID mapping count')
    require({r['sample_id'] for r in rows}=={d.name for d in (P/'dataset').glob('CBD_*')}==set(kept),'sample IDs vs directories and original IDs')
    require(excluded=={r['previous_sample_id'] for r in csvread(P/'reports/cross_file_pairs_rejected.csv')},'excluded ID list')
    require(not excluded.intersection(kept),'reused excluded ID')
    for row in rows:
        origin=kept[row['sample_id']]
        require(origin['original_sample_id']==row['sample_id'] and all(origin[key]==row[key] for key in ('cod_id','resource_id','profile_source_file','block_name','block_index','loop_index','intensity_tag','axis_tag','axis_method','point_count','xy_sha256')),'changed source or XY '+row['sample_id'])
        require('matching linked CIF block' not in row['range_validation'],'external range '+row['sample_id'])
    counts['original_ID_and_XY_hash_matches']=len(kept)
    counts['excluded_cross_file_profiles']=len(excluded)
    require({d.name for d in (P/'raw').glob('COD_*')}=={'COD_'+cid for cid in grouped},'raw source directories')
    for r,m in zip(rows,mapping):
        require(all(r[k]==m[k] for k in ('cbd_id','profile_id','cod_id','source_role','block_name','intensity_tag')) and r['resource_id']==m['diffraction_id'] and m['diffraction_id'],'mapping mismatch '+r['sample_id'])
    with ProcessPoolExecutor(max_workers=4) as ex:
        for i,(stats,issues) in enumerate(ex.map(check_group,grouped.values(),chunksize=5),1):
            counts.update(stats);errors.extend(issues)
            if i%200==0:print(utc(),'verified COD entries',i,'series',counts['source_series_checked'],flush=True)
    con=sqlite3.connect(DB/'cod_inventory.sqlite')
    integrity=con.execute('PRAGMA integrity_check').fetchone()[0]
    require(integrity=='ok','SQLite integrity '+integrity)
    sqlmanifest=con.execute('SELECT * FROM cbd_profiles ORDER BY sample_id')
    sqlcolumns=[col[0] for col in sqlmanifest.description]
    require([dict(zip(sqlcolumns,t)) for t in sqlmanifest]==[json_row(r) for r in sorted(rows,key=lambda r:r['sample_id'])],'SQLite extended manifest differs from CSV')
    sqlrows=con.execute('select * from phase_mapping order by cbd_id').fetchall()
    require(sqlrows==[tuple(x.values()) for x in mapping],'SQLite phase mapping differs from CSV')
    require({x[0] for x in con.execute('select cod_id from cod_inventory where profile_found=1')}==set(grouped),'accepted COD inventory differs from manifest')
    status=dict(con.execute('select status,count(*) from cod_inventory group by status'))
    downloads=dict(con.execute("select role,count(*) from downloads where cod_id in (select cod_id from phase_mapping) and status='downloaded' group by role"))
    dbstats=dict(status=status,accepted_source_files=downloads,cod_inventory=con.execute('select count(*) from cod_inventory').fetchone()[0],phase_mapping=len(sqlrows))
    con.close()
    require(counts['source_series_checked']==len(rows),'not all rows checked')
    result=dict(manifest_rows=len(rows),mapped_profiles=len(mapping),unique_CBD_ids=len({r['sample_id'] for r in rows}),distinct_COD_records=len(grouped),**counts,axis_types=dict(collections.Counter(r['axis_type'] for r in rows)),sqlite_integrity=integrity,sqlite=dbstats,errors=errors,verified_at_utc=utc())
    (P/'reports/final_validation.json').write_text(json.dumps(result,indent=2)+'\n',encoding='utf8')
    print(json.dumps(result,indent=2),flush=True)
    return 1 if errors else 0
if __name__=='__main__':sys.exit(audit())
