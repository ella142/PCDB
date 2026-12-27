from fetch_hkl import *
from profiles import *
from collections import Counter
def diagnose():
    powder=ids('live_powder.tsv')|ids('extra_cifs.lst')
    ns=Counter();mount=Counter();types=Counter();rej=[];tags=Counter();mismatch=[];w=[];stats={};multiplicity=Counter();els=Counter()
    for k in sorted(powder):
        p=C/(k+'.cif')
        if not p.is_file():continue
        main_doc=parse(p)
        main=fields(main_doc[0])
        for role,f in [('cif',p),('hkl',hpath(k))]:
            if not f:continue
            try:doc=parse(f)
            except Exception as e:
                print(k,role,repr(e)[:150]);continue
            for rec,meta,data,reason in loops(doc,role,main_doc if role=='hkl' else None):
                ns[role,reason or rec['axis_method']]+=1
                tags[rec['intensity_tag']]+=1
                if not data:
                    rej.append(dict(cod_id=k,reason=reason,**rec));continue
                cols,sus=data
                for key in ['_pd_spec_mount_mode','_diffrn_radiation_probe','_pd_instr_radiation_probe','_pd_instr_geometry','_diffrn_radiation_type','_diffrn_source_target','_diffrn_radiation_tube_anode','_pd_meas_scan_method','_pd_meas_geometry']:
                    val=get(meta,key) or get(main,key)
                    if val:mount[key,val]+=1
                if rec['omitted_non_numeric_rows'] or len(cols)<50 or any(v!=str(rec['loop_rows']) for v in rec['declared_point_counts'].values()):mismatch.append([k,role,len(cols),rec['loop_rows'],rec['declared_point_counts']])
                for key in meta:
                    if 'phase' in key or 'class' in key:els[key]+=1
                types[rec['axis_type']]+=1
                stats[k]=stats.get(k,[])+[(role,rec['block_name'],rec['intensity_tag'],sha(str(cols).encode()),len(cols))]
                multiplicity[role,len(meta.get('_pd_phase_id',[]))]+=1
                if rec['axis_type']=='tof' and get(meta,'_diffrn_radiation_wavelength'):w.append((k,get(meta,'_diffrn_radiation_wavelength')))
    print(utc(),ns,tags,types,multiplicity,els)
    for key in dict(mount):
        if mount[key]<2:continue
        if key[0] in ('_diffrn_radiation_type','_pd_meas_scan_method'):continue
        print(key,mount[key])
    print('TOF reported wavelength',len(w),w[:5])
    print('mismatches',len(mismatch),mismatch[:8])
    print('dups',[(i,v) for i,v in stats.items() if len({r[0] for r in v})>1][:2])
    for out,name in [(rej,'rejected'),(stats,'series'),(mismatch,'mismatch')]:
        (DB/(name+'.json')).write_text(json.dumps(out,indent=1))
if __name__=='__main__':diagnose()

