from pathlib import Path
from acquire import *
import gemmi
def verify():
    expected={line.split('\t')[0]:line.split('\t')[1] for line in (DB/'live_inventory.tsv').read_text(encoding='utf8').splitlines() if '\t' in line}
    candidate={p.stem for p in C.glob('*.cif')}|ids('live_powder.tsv')|ids('extra_cifs.lst')|ids('new_ids.lst')
    intensity_tags={'_pd_meas_intensity_total','_pd_meas_counts_total','_pd_meas_counts','_pd_meas_intensity','_pd_proc_intensity_total','_pd_proc_intensity_net','_pd_proc_intensity','_pd_proc_counts_total','_pd_meas_counts_net','_pd_proc_intensity_obs'}
    hscan=DB/'hkl_scan.tsv'
    if hscan.exists():
        for line in hscan.read_text(encoding='ascii',errors='ignore').splitlines():
            parts=line.split('\t')
            if len(parts)>4 and any(t in intensity_tags for t in parts[4].split(',')):candidate.add(parts[0])
    err=[];bad=[];unversioned=[]
    cached=list(C.glob('*.cif'))
    for p in cached:
        cid=p.stem
        if cid not in expected:continue
        try:
            b=p.read_bytes()
            if not re.search(rb'(?im)^data_'+cid.encode()+rb'\s',b):
                err.append((cid,'COD data block missing or ID mismatch'));continue
            gemmi.cif.read_string(b)
            m=re.search(rb'(?mi)\$Revision:\s*(\d+)',b[:1500])
            if not m:unversioned.append(cid);continue
            rev=m[1].decode('ascii')
            if rev!=expected[cid]:bad.append((cid,expected[cid],rev))
        except Exception as e:err.append((cid,str(e)))
    downloaded={p.stem for p in cached}
    miss=sorted(candidate-downloaded)
    report=dict(live_cod_inventory=len(expected),candidate_cod_CIF_ids=len(candidate),downloaded_candidate_CIFs=sum(cid in expected for cid in candidate&downloaded),candidate_CIFs_not_downloaded=len(miss),missing_candidate_ids=miss[:100],downloaded_CIFs_checked=sum(p.stem in expected for p in cached),revision_mismatch_count=len(bad),valid_CIFs_without_revision_marker=len(unversioned),unversioned_ids=unversioned[:100],invalid_cif_count=len(err),revision_mismatch=bad[:100],invalid=err[:100],verified_at_utc=utc())
    (P/'reports'/'live_cif_revision_validation.json').write_text(json.dumps(report,indent=2)+'\n',encoding='utf8')
    print(json.dumps(report,indent=2),flush=True)
    return 0 if not bad and not err and not miss else 1
if __name__=='__main__':sys.exit(verify())

