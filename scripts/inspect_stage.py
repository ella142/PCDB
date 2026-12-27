import gzip,json,collections
from acquire import *
from crystal import metadata
with gzip.open(DB/'extracted_observations.jsonl.gz','rt',encoding='utf8') as f:
    excluded,bad=json.loads(next(f))
    print('excluded',collections.Counter(x.get('reason') for x in excluded),'bad',bad)
    print('excluded:',[(x['cod_id'],x['role'],x.get('loop_rows'),x.get('reason','')[:8]) for x in excluded])
    fields=collections.Counter();d=collections.Counter();n=collections.Counter();m=collections.Counter();tags=collections.Counter();du=collections.defaultdict(set);d0=[];tofs=collections.Counter()
    powder=ids('live_powder.tsv');arr=set();on=ids('new_ids.lst');cds=set();unknown=set(json.loads((P/'reports/live_cif_revision_validation.json').read_text())['unversioned_ids'])
    for line in f:
        e=json.loads(line);cid=e['cod_id'];r=e['record'];cols,sigma=e['data'];scan=e['scan_meta'];model=e['model_doc'];v=metadata(model,scan,r,e['profile_doc'])
        fields.update(k for k,val in v.items() if val)
        n[r['axis_type'],r['axis_method']]+=1
        tags[r['intensity_tag']]+=1
        if r['axis_type']=='d':
            d[tuple(r['available_axis_tags'])]+=1;d0.append((cid,r['axis_tag'],r['intensity_tag']))
        if 'time_of_flight' in ' '.join(r['available_axis_tags']):tofs[r['axis_type']]+=1
        if len(sigma):m['sigma']+=1
        if r['omitted_non_numeric_rows']:m['omitted']+=1
        if cid not in powder:arr.add(cid)
        if cid in on:cds.add(cid)
        if cid in unknown:m['unknown revision']+=1
        du[cid].add(v['resource_id'])
    print(fields,n,tags,'d',d,d0[:5],'tof',tofs,'other',m,'nonpowder',arr,'in extra list',cds,'resource overrides',[(k,z) for k,z in du.items() if {k}!=z][:15])

