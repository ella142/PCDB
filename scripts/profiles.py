"""pdCIF parser. Return only observed quantities on recorded or checked axes."""
from decimal import Decimal,InvalidOperation
import gemmi,re,math,collections
from functools import lru_cache
from radiation import TAGS as RADIATION_TAGS
def text(v):
    if v is None:return ''
    s=gemmi.cif.as_string(v).strip()
    return '' if s in {'?','.',''} else s
def tag(s):return s.lower().replace('.','_')
def fields(block):
    d={}
    for it in block:
        if it.pair:d[tag(it.pair[0])]=[text(it.pair[1])]
        elif it.loop:
            lp=it.loop
            keep=[(j,tag(k)) for j,k in enumerate(lp.tags) if tag(k) in RADIATION_TAGS or k.lower().startswith(('_pd_phase','_pd_block','_diffrn_radiation_wavelength','_diffrn_radiation_probe','_cod_related_diffrn','_cod_database_fobs','_pd_diffractogram'))]
            if keep:
                v=lp.values
                for j,k in keep:d[k]=[text(x) for x in v[j::lp.width()]]
    return d
def get(d,*keys):
    for key in keys:
        for v in d.get(key,[]):
            if v:return v
    return ''
numre=re.compile(r'^([+-]?(?:\d+(?:\.\d*)?|\.\d+))(?:\((\d+)\))?([Ee][+-]?\d+)?(?:\((\d+)\))?$')
def splitnum(s):
    m=numre.fullmatch(s.strip())
    if not m:return '',''
    v=m[1]+(m[3] or '')
    su=m[2] or m[4]
    if su:
        e=int((m[3] or 'E0')[1:])-len(m[1].partition('.')[2])
        su=format(Decimal(su).scaleb(e),'f')
    return v,su or ''
def plain(s):
    if not s or s in {'?','.'}:return ''
    if s[0] in ("'",'"',';'):s=text(s)
    if '(' in s:return splitnum(s)[0]
    try:return s if math.isfinite(float(s)) else ''
    except ValueError:return ''
Y={'_pd_meas_counts_total','_pd_meas_intensity_total','_pd_meas_intensity_net','_pd_meas_counts','_pd_meas_intensity','_pd_proc_intensity_net','_pd_proc_intensity_total','_pd_proc_intensity','_pd_proc_counts_total','_pd_meas_counts_net','_pd_proc_intensity_obs'}
X={}
for suffix,kind,unit in [('time_of_flight','tof','µs'),('tof','tof','µs'),('2theta_scan','2theta','degree'),('2theta_corrected','2theta','degree'),('2theta','2theta','degree'),('angle_2theta','2theta','degree'),('d_spacing','d','Å'),('recip_len_q','Q','Å⁻¹'),('q','Q','Å⁻¹')]:
    for grp in ('meas','proc'):X['_pd_'+grp+'_'+suffix]=(kind,unit)
def grid(meta,n,grp):
    problems=[]
    for group in (grp,'proc' if grp=='meas' else 'meas'):
        for suffix in ('2theta','time_of_flight','d_spacing','recip_len_q'):
            pre=f'_pd_{group}_{suffix}_range_'
            numbers=[splitnum(get(meta,pre+k))[0] for k in ['min','inc','max']]
            if not all(numbers):continue
            low,step,high=map(Decimal,numbers)
            if step==0:problems.append(pre+'zero step');continue
            err=low+step*(n-1)-high
            tol=abs(step)
            # A declared count and an increment rounded at the published precision
            # can explain an accumulated endpoint offset over many scan steps.
            declared=get(meta,f'_pd_{group}_number_of_points')
            recorded_count=splitnum(declared)[0]
            digit=Decimal(1).scaleb(step.as_tuple().exponent)
            rounding_bound=abs(digit)*Decimal('0.5')*(n-1)
            count_matches=bool(recorded_count and Decimal(recorded_count)==n)
            if count_matches and n>=2 and abs(err)>tol and abs(err)<=rounding_bound and high!=low:
                tol=rounding_bound
            details=dict(axis_count_confirmation=declared,increment_rounding_bound=str(rounding_bound),
                         tolerance_basis='declared point count and rounding of the printed increment' if tol>abs(step) else 'one printed step',
                         range_min=numbers[0],range_inc=numbers[1],range_max=numbers[2],endpoint_difference=str(err),endpoint_tolerance=str(tol),range_prefix=pre,expected_point_count=str((high-low)/step+1))
            if abs(err)>tol:
                problems.append(details);continue
            xs=[format(low+step*i,'f') for i in range(n)]
            return xs,pre+'min/inc/max',X[f'_pd_{group}_{suffix}'],details
    return [],'',('',''),dict(unverified_ranges=problems)
def loops(doc,role,other=None):
    for bi,block in enumerate(doc):
        meta=fields(block)
        block_loops=[item.loop for item in block if item.loop]
        other_meta=None
        if other:
            matches=[b for b in other if b.name==block.name]
            if not matches and len(other)==len(doc):matches=[other[bi]]
            if len(matches)==1:other_meta=fields(matches[0])
        axis_arrays=[]
        for aj,lp in enumerate(block_loops):
            ts=[tag(t) for t in lp.tags]
            for candidate in X:
                if candidate in ts and 'point_id' not in candidate:
                    axis_arrays.append((candidate,lp.values[ts.index(candidate)::lp.width()],aj,ts))
        for li,lp in enumerate(block_loops):
            tags=[tag(t) for t in lp.tags]
            yy=[y for y in tags if y in Y]
            if not yy:continue
            n=lp.length();v=lp.values
            for y in yy:
                group=y.split('_')[2]
                rec=dict(role=role,block_name=block.name,block_index=bi,loop_index=li,intensity_tag=y,observation_source='raw measurement' if group=='meas' else 'processed observation',loop_rows=n)
                if any(t in tags for t in ('_refln_index_h','_diffrn_refln_index_h','_pd_refln_index_h')) and not any(t in tags for t in X):
                    yield rec,meta,None,'reflection indices only';continue
                ys=v[tags.index(y)::lp.width()]
                if not any(plain(a) for a in ys):
                    yield rec,meta,None,'no numeric observed intensities';continue
                axes=[t for t in X if t in tags]
                candidates=[(t,v[tags.index(t)::lp.width()]) for t in axes]
                candidates.extend((t,arr) for t,arr,aj,_ in axis_arrays if aj!=li and len(arr)==n)
                candidates.sort(key=lambda q:(q[0] not in tags,X[q[0]][0] in ('Q','d'),q[0].split('_')[2]!=group,q[0]))
                xs=None;x='';kind=unit='';details={}
                for candidate,trial in candidates:
                    points=set()
                    for a,b in zip(trial,ys):
                        if plain(a) and plain(b):points.add(float(plain(a)))
                        if len(points)>=2:break
                    if len(points)>=2:
                        xs=trial;x=candidate;kind,unit=X[x]
                        rec['axis_method']='explicit' if candidate in tags else 'separate loop coordinates'
                        break
                if xs is None:
                    xs,x,(kind,unit),details=grid(meta,n,group)
                    rec.update(details)
                    if not xs:
                        if details.get('unverified_ranges'):
                            reason='range and point count disagree'
                        else:
                            other_grid=grid(other_meta,n,group)[0] if other_meta else []
                            reason=('coordinate available only in linked file; cross-file intensity-axis pairing prohibited'
                                    if other_grid else 'no recoverable coordinate in source file')
                        yield rec,meta,None,reason;continue
                    rec['axis_method']='range'
                rec.update(axis_tag=x,axis_type=kind,axis_unit=unit,available_axis_tags=[q[0] for q in candidates])
                cols=[];skipped=[];sus=[];limits=[math.inf,-math.inf];extrema=['','']
                for j,(a,b) in enumerate(zip(xs,ys)):
                    ax,by=plain(a),plain(b)
                    if not ax or not by:skipped.append(j+1);continue
                    if '(' in a or '(' in b:sus.append((j+1,splitnum(text(a))[1],splitnum(text(b))[1]))
                    af=float(ax)
                    if af<limits[0]:limits[0]=af;extrema[0]=ax
                    if af>limits[1]:limits[1]=af;extrema[1]=ax
                    cols.append((ax,by))
                rec.update(point_count=len(cols),measurement_min=extrema[0],measurement_max=extrema[1],omitted_non_numeric_rows=len(skipped))
                if not cols or limits[0]==limits[1]:
                    yield rec,meta,None,'no scan with distinct numeric coordinates';continue
                if skipped:rec['omitted_row_numbers']=skipped
                declared={g:get(meta,'_pd_'+g+'_number_of_points') for g in ('meas','proc')}
                rec['declared_point_counts']={k:v for k,v in declared.items() if v}
                yield rec,meta,(cols,sus),''
def parse(path):
    b=path.read_bytes()
    return gemmi.cif.read_string(b)

