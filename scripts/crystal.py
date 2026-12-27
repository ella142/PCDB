from profiles import get,splitnum,fields
import math,re
from decimal import Decimal
FIELD_NAMES='sample_id resource_id source file_roles(cif/hkl) target wavelength prob measurement_mode formula doi diffraction_geometry material_class phase_class phase_count symmetry space_group alpha beta gamma a b c cell_volume measurement_min measurement_max computing_structure_refinement(resource)'.split()
FIELD_NAMES.insert(FIELD_NAMES.index('b'),'T')
FIELD_NAMES.append('phase_source')
FIELD_NAMES.append('radiation_source')
MORE='cbd_id cod_id profile_id diffraction_id profile_source_file observation_source intensity_tag axis_tag axis_type axis_unit axis_method point_count block_name profile_file source_url download_time checksum cell_volume_recomputed cell_volume_difference cell_volume_difference_percent xy_sha256'.split()
MORE.append('radiation_source_evidence')
lengths={'a':'_cell_length_a','b':'_cell_length_b','c':'_cell_length_c','alpha':'_cell_angle_alpha','beta':'_cell_angle_beta','gamma':'_cell_angle_gamma','cell_volume':'_cell_volume'}
def volume(row):
    if not all(row.get(k) for k in ('a','b','c','alpha','beta','gamma')):return {}
    a,b,c,alpha,beta,gamma=[float(row[k]) for k in ('a','b','c','alpha','beta','gamma')]
    ca,cb,cg=map(lambda q:math.cos(math.radians(q)),(alpha,beta,gamma))
    r=1-ca*ca-cb*cb-cg*cg+2*ca*cb*cg
    if r<=0 or min(a,b,c)<=0:return {'volume_note':'invalid cell parameters'}
    v=a*b*c*math.sqrt(r)
    d={'cell_volume_recomputed':format(v,'.10f')}
    if row.get('cell_volume'):
        reported=float(row['cell_volume']);delta=v-reported
        d['cell_volume_difference']=format(delta,'.10f')
        if reported:d['cell_volume_difference_percent']=format(100*delta/reported,'.9f')
    return d
def metadata(model,scan,rec,global_block):
    origins={};values={};su={};tokens={}
    blocks=[('profile',scan),('structure',model),('file_header',global_block)]
    def lookup(field,keys,structure=False):
        for lab,d in ([blocks[1],blocks[0],blocks[2]] if structure else blocks):
            for key in keys:
                v=get(d,key)
                if v:
                    origins[field]=[lab,key];return ' '.join(v.split())
        return ''
    for field,key in lengths.items():
        token=lookup(field,[key],True)
        if token:tokens[field]=token
        v,s=splitnum(token)
        values[field]=v
        if s:su[field]=s
    values.update(volume(values))
    for k,keys in {
        'formula':['_chemical_formula_sum'],
        'doi':['_journal_paper_doi','_publ_doi','_citation_doi'],
        'symmetry':['_symmetry_cell_setting','_space_group_crystal_system'],
        'space_group':['_space_group_name_h-m_alt','_symmetry_space_group_name_h-m','_space_group_name_h-m_ref','_space_group_name_h-m'],
        'computing_structure_refinement(resource)':['_computing_structure_refinement'],
        'target':['_diffrn_source_target','_diffrn_radiation_tube_anode'],
        'prob':['_diffrn_radiation_probe','_pd_instr_radiation_probe'],
        'diffraction_geometry':['_pd_instr_geometry','_diffrn_measurement_geometry','_pd_meas_geometry'],
        'material_class':['_cod_material_class','_chemical_material_class'],
        'journal':['_journal_name_full'],
        'radiation_type':['_diffrn_radiation_type'],
        'mount_mode':['_pd_spec_mount_mode'],
        'mineral_name':['_chemical_name_mineral']
    }.items():
        values[k]=lookup(k,keys,k in ('formula','doi','symmetry','space_group','journal','mineral_name','material_class','computing_structure_refinement(resource)'))
    if not values['doi']:
        for lab,d in (blocks[1],blocks[0],blocks[2]):
            ref=get(d,'_journal_article_reference')
            m=re.fullmatch(r'(?:https?://(?:dx\.)?doi\.org/|doi:\s*)?(10\.\d{4,9}/\S+)',ref,re.I)
            if m:
                values['doi']=m[1];origins['doi']=[lab,'_journal_article_reference'];break
    if values['target']:
        tokens['reported_target']=values['target']
        aliases={'copper':'Cu','molybdenum':'Mo','mercury':'Hg','cu anode':'Cu',r'cu\ka':'Cu',r'cu \ka':'Cu'}
        values['target']=aliases.get(values['target'].lower(),values['target'])
        if values['target'].lower() in ('synchrotron','bending magnet'):
            values['target']='';origins.pop('target',None)
    if values['prob']:
        tokens['reported_probe']=values['prob']
        if values['prob'].lower()=='xcelerator':
            values['prob']='';origins.pop('prob',None)
    # Only confirmed mineral names in this release. The field also contains
    # laboratory codes, synthetic frameworks and "??" in some deposited CIFs.
    if not values['material_class'] and values['mineral_name'].casefold() in {'tremolite','argentite'}:
        values['material_class']='mineral'
        origins['material_class']=origins.get('mineral_name',['structure','_chemical_name_mineral'])
    values['source']='COD'
    origins['source']=['database','COD']
    values['resource_id']=lookup('resource_id',['_cod_database_code_diffrn_file','_cod_database_fobs_code','_cod_related_diffrn_file_code'])
    if not values['resource_id']:values['resource_id']=lookup('resource_id',['_cod_database_code'])
    mode=lookup('measurement_mode',['_pd_meas_mode','_diffrn_measurement_mode'])
    if not mode and values['mount_mode'].lower() in ('reflection','transmission'):
        mode=values['mount_mode'].lower();origins['measurement_mode']=origins['mount_mode']
    for lab,d in blocks:
        for key in ('_diffrn_measurement_method','_diffrn_measurement_device_type','_diffrn_source'):
            desc=get(d,key)
            if not desc:continue
            if rec['axis_type']=='d' and re.search(r'\b(tof|time[ -]of[ -]flight)\b',desc,re.I):
                mode='tof';origins['measurement_mode']=[lab,key]
            mode_match=re.search(r'\b(reflection|transmission)\b',desc,re.I)
            if not mode and mode_match:
                mode=mode_match[1].lower();origins['measurement_mode']=[lab,key]
            geom=re.search(r'\b(Debye[ -]Scherrer|Bragg[ -]Brentano)\b',desc,re.I)
            if not values['diffraction_geometry'] and geom:
                values['diffraction_geometry']=geom[1].replace(' ','-').title();origins['diffraction_geometry']=[lab,key]
    if rec['axis_type']=='tof':
        mode='tof';origins['measurement_mode']=['profile',rec['axis_tag']]
    elif not mode:
        m=re.search(r'\b(reflection|transmission)\b',values['diffraction_geometry'],re.I)
        if m:mode=m[1].lower();origins['measurement_mode']=origins['diffraction_geometry']
    values['measurement_mode']=mode
    if not values['diffraction_geometry'] and values['mount_mode'].lower() in ('reflection','transmission'):
        values['diffraction_geometry']=values['mount_mode'].lower()
        origins['diffraction_geometry']=origins['mount_mode']
    if not values['diffraction_geometry'] and mode in ('reflection','transmission'):
        values['diffraction_geometry']=mode;origins['diffraction_geometry']=origins['measurement_mode']
    wave=[]
    for lab,d in blocks:
        key='_diffrn_radiation_wavelength'
        if any(d.get(key,[])) and 'wavelength_reported' not in tokens:tokens['wavelength_reported']=d[key]
        candidates=[(a,*splitnum(a)) for a in d.get(key,[]) if splitnum(a)[0] and Decimal(splitnum(a)[0])>0]
        if candidates:
            wave=candidates;origins['wavelength']=[lab,key];break
    if wave:
        tokens['wavelength']=[x[0] for x in wave]
        errors=[x[2] for x in wave]
        if any(errors):su['wavelength']=errors[0] if len(errors)==1 else errors
    values['wavelength']='' if mode.lower()=='tof' else ' | '.join(x[1] for x in wave)
    phase_table={}
    for key in ('_pd_phase_id','_pd_phase_block_id','_pd_phase_mass_%','_pd_phase_name'):
        if scan.get(key):phase_table[key]=scan[key]
        elif key in ('_pd_phase_id','_pd_phase_block_id') and model.get(key) and rec.get('role')!='hkl':phase_table[key]=model[key]
    # The scan, linked model and publication are evaluated together in enrich().
    values.update(phase_count='',phase_class='',phase_source='not_reported')
    values.update(value_uncertainty=su,reported_numeric_tokens=tokens,field_sources=origins,reported_phase_table=phase_table)
    return values

