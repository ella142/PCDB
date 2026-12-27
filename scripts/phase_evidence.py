"""Link profiles to temperatures, phase identifiers, mass fractions and material evidence."""
from decimal import Decimal
from functools import lru_cache
from pathlib import Path

from material_evidence import assess
from phase_counts import apply_decision
from radiation import for_profile
from profiles import fields, get, parse, splitnum, tag, text

TEMP_KEYS = ('_diffrn_ambient_temperature', '_diffrn_measurement_temperature')


@lru_cache(maxsize=2)
def deposited_doc(filename):
    return parse(Path(filename))


def phase_references(block):
    """Distinct complete reflection phase codes, never reflection intensities or phase angles."""
    for item in block:
        loop = item.loop
        if not loop:
            continue
        tags = [tag(t) for t in loop.tags]
        if not any(all(prefix + axis in tags for axis in 'hkl')
                   for prefix in ('_pd_refln_index_', '_refln_index_')):
            continue
        for key in ('_pd_refln_phase_id', '_refln_phase_id'):
            if key not in tags:
                continue
            ids = [text(token) for token in loop.values[tags.index(key)::loop.width()]]
            if ids and all(ids):
                return key, list(dict.fromkeys(ids))
    return '', []


def temperature(scan, model):
    for origin,source in [('profile',scan),('structure',model)]:
        for key in TEMP_KEYS:
            raw=get(source,key)
            if not raw:
                continue
            val,uncertainty=splitnum(raw)
            if val and Decimal(val)>0:
                return val,uncertainty,raw,origin,key
            return '','',raw,origin,key
    return '','','','',''


def mass_ranking(model,scan,n,table):
    """Link the model to a phase by block ID, independently of table order."""
    model_id=get(model,'_pd_block_id')
    scan_id=get(scan,'_pd_block_id')
    link={v.casefold() for v in model.get('_pd_block_diffractogram_id',[]) if v}
    info=dict(mass_source='',phase_block_id=model_id,phase_id='',mass_percent_token='',all_mass_tokens='',
              mass_rank='',phase_class='',phase_reason='No reported phase masses.')
    source=scan
    if any(scan.get('_pd_phase_mass_%',[])):
        info['mass_source']='profile'
    elif any(model.get('_pd_phase_mass_%',[])) and scan_id and scan_id.casefold() in link:
        source=model
        info['mass_source']='linked structure'
    else:
        if any(model.get('_pd_phase_mass_%',[])):
            info['phase_reason']='No verified link from the structure mass table to this scan.'
        return info
    masses=source['_pd_phase_mass_%']
    blocks=source.get('_pd_phase_block_id',[])
    ids=source.get('_pd_phase_id',[])
    info['all_mass_tokens']=' | '.join(masses)
    def reject(note):
        info['phase_reason']=note
        return info
    if not model_id or not blocks or not all(blocks):
        return reject('No model-to-phase block identifier.')
    idxs=[i for i,x in enumerate(blocks) if x.casefold()==model_id.casefold()]
    if len(idxs)!=1 or len({x.casefold() for x in blocks})!=len(blocks):
        return reject('No unique matching phase block.')
    i=idxs[0]
    if blocks[i]!=model_id and (not scan_id or scan_id.casefold() not in link):
        return reject('Case variant has no confirming scan link.')
    if not ids or not all(ids) or len(set(ids))!=len(ids) or len(masses)!=len(blocks) or len(masses)!=len(ids):
        return reject('Masses could not be linked one-to-one to phase IDs.')
    info['phase_id']=ids[i]
    info['mass_percent_token']=masses[i]
    if str(len(ids))!=str(n):
        return reject('Mass table covers only part of the identified phases.')
    if info['mass_source']=='linked structure':
        ref=table.get('_pd_refln_phase_id') or table.get('_refln_phase_id') or table.get('_pd_phase_id')
        if not ref or set(ref)!=set(ids):
            return reject('Linked table does not match the profile phase IDs.')
    parsed=[splitnum(x) for x in masses]
    if not all(x[0] for x in parsed):
        return reject('Missing or nonnumeric mass fraction.')
    v=[Decimal(x) for x,_ in parsed]
    sigma=[Decimal(s or 0) for _,s in parsed]
    if any(x<=0 or x>100 for x in v):
        return reject('Mass percentage outside the valid range.')
    half_unit=[Decimal('0.5').scaleb(x.as_tuple().exponent) for x in v]
    if abs(sum(v)-100)>sum(half_unit) or (len(v)==1 and v[0]!=100):
        return reject('Reported masses do not total 100 percent within printed rounding.')
    lo=[x-max(s,q) for x,s,q in zip(v,sigma,half_unit)]
    hi=[x+max(s,q) for x,s,q in zip(v,sigma,half_unit)]
    best=v.index(max(v))
    if any(hi[j]>=lo[best] for j in range(len(v)) if j!=best):
        return reject('Highest mass is ambiguous within the reported precision or uncertainty.')
    if all(hi[j]<lo[i] or lo[j]>hi[i] for j in range(len(v)) if j!=i):
        info['mass_rank']=str(1+sum(x>v[i] for x in v))
    info['phase_class']='major phase' if i==best else 'minor phase'
    info['phase_reason']=('Matched 100 percent of reported mass.' if len(v)==1 else
                          'Largest linked mass fraction.' if i==best else 'Below the largest linked mass fraction.')
    return info


def enrich(values,model_path,profile_path,rec,cid):
    """Apply the same evidence rules to live builds and cached extractions."""
    doc=deposited_doc(str(model_path))
    model_block=next((b for b in doc if b.name==cid),doc[0])
    model=fields(model_block)
    profile=deposited_doc(str(profile_path))
    block=profile[int(rec['block_index'])]
    if block.name != rec['block_name']:
        raise ValueError('Profile block mismatch')
    scan=fields(block)
    phase=apply_decision(values,model,scan,phase_references(block),cid,block.name,'COD_'+cid+'.'+rec['role'])
    mat,basis,why=assess(str(model_path),cid,values['formula'])
    values['material_class']=mat
    origins=values['field_sources']
    radiation=for_profile(scan,model,rec,len(profile)==1,
                          rec['role']=='cif' and block.name==model_block.name)
    values['radiation_source']=radiation['radiation_source']
    values['radiation_source_evidence']=radiation['radiation_source_evidence']
    origins['radiation_source']=[radiation['radiation_origin'],radiation['radiation_tag']] if radiation['radiation_tag'] else ['','not_reported']
    origins.pop('material_class',None)
    if mat:
        origins['material_class']=['structure',basis]
    temp,uncertainty,token,origin,tagname=temperature(scan,model)
    values['T']=temp
    if token:
        values['reported_numeric_tokens']['T']=token
    if temp:
        origins['T']=[origin,tagname]
    if uncertainty:
        values['value_uncertainty']['T']=uncertainty
    mass=mass_ranking(model,scan,values['phase_count'],values['reported_phase_table'])
    # Preserve the earlier rank in separate supplementary fields only.
    mass['mass_class']=mass.pop('phase_class')
    mass['mass_reason']=mass.pop('phase_reason')
    ev=dict(journal=values['journal'],material_class=mat,material_basis=basis,material_evidence=why,
            mineral_tag=get(model,'_chemical_name_mineral'),**phase,
            **mass,T=temp,T_unit='K' if temp else '',T_origin=origin,T_tag=tagname,T_token=token,
            T_uncertainty=uncertainty,cell_temperature_token=get(scan,'_cell_measurement_temperature') or get(model,'_cell_measurement_temperature'))
    ev.update(radiation)
    return ev


