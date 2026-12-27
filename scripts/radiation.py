"""Classify the incident radiation from the actual profile block and its linked model."""
import re

LAB = 'X-ray (laboratory)'
SYNCH = 'X-ray (synchrotron)'
UNKNOWN = 'unknown'
ALLOWED = (LAB, SYNCH, 'neutron', 'electron', 'other', UNKNOWN)
PROBE = ('_diffrn_radiation_type', '_pd_instr_radiation_type',
         '_diffrn_radiation_probe', '_pd_instr_radiation_probe')
SOURCE = ('_diffrn_source', '_pd_instr_location', '_diffrn_source_type',
          '_diffrn_radiation_source', '_diffrn_source_device',
          '_diffrn_measurement_device_type', '_diffrn_measurement_device',
          '_diffrn_measurement_method', '_pd_instr_name', '_pd_instr_source',
          '_pd_meas_scan_method', '_pd_meas_mode', '_diffrn_measurement_mode')
TAGS = PROBE + SOURCE
TOF = re.compile(r'\b(?:time\s*[- ]?\s*of\s*[- ]?\s*flight|tof)\b')
SYN = re.compile(r'\b(?:synchrotron|syncrothron|synchontron|sychrotron)\b')
BEAM = re.compile(r'\bbeam[- ]?lines?\b')
LAB_SOURCE = re.compile(
    r'\b(?:sealed(?:\s+(?:cu|mo|co|x[- ]?ray|cu x[- ]?ray))?\s+tube|'
    r'rotating[- ]anode|x[- ]?ray[- ](?:tube|generator)|'
    r'fine[- ]focus(?:\s+sealed)?\s+tube|laboratory|lab)\b')
INSTITUTION = re.compile(r'\b(?:national|accelerator|daresbury|appleton|argonne|arg[o]?n)\s+lab(?:oratory)?\b')
# Reviewed codes in device or source tags only. A block ID, wavelength, target
# symbol, instrument brand or publication title is never used as a source.
BEAM_CODE = re.compile(r'^(?:alba[- ]bl0?4|17[- ]?bm(?:-?b)?)$')
X_RAY = re.compile(r'\bx[- ]?rays?\b|^(?:cu|co|mo|fe|cr|ag)?\s*k(?:\\?a|α|~a|/a|alpha)',re.I)


def normalize(value):
    return ' '.join(re.sub('[‐‑‒–—−]', '-', value.casefold().replace('_',' ')).split())


def observations(tags):
    for key in TAGS:
        for value in tags.get(key, ()):
            raw = ' '.join(value.split())
            if raw and raw not in ('?', '.'):
                yield key, raw, normalize(raw)


def block_result(tags, axis_key=''):
    """Return category, decisive field, raw token and a reason for one block."""
    evidence = list(observations(tags))
    xray = any(X_RAY.search(v) for k,_,v in evidence if k in PROBE or k=='_diffrn_source')
    special = []
    for key,raw,v in evidence:
        if key not in PROBE:
            continue
        if re.search(r'\bneutrons?\b',v):
            special.append(('neutron',key,raw,'explicit neutron type or probe'))
        if re.search(r'\belectrons?\b',v):
            special.append(('electron',key,raw,'explicit electron type or probe'))
        if SYN.search(v):
            special.append((SYNCH,key,raw,'explicit synchrotron type'))
        if re.fullmatch(r'(?:gamma[- ]?rays?|muons?|protons?|positrons?|other)',v):
            special.append(('other',key,raw,'explicit other probe'))
    if len({s[0] for s in special}) > 1:
        return UNKNOWN,'','','conflicting radiation types'
    if special:
        return special[0]
    if axis_key:
        return 'neutron',axis_key,'TOF','measured time-of-flight axis'
    for key,raw,v in evidence:
        if TOF.search(v):
            return 'neutron',key,raw,'time-of-flight instrument or mode'
    candidates = []
    for key,raw,v in evidence:
        if key in PROBE:
            continue
        if re.search(r'\bneutrons?\b',v) and (key!='_pd_instr_location' or
                re.search(r'neutron (?:spallation|source|powder|diffractometer|beam)',v)):
            if not xray:
                candidates.append(('neutron',key,raw,'explicit neutron source or instrument'))
            continue
        if re.search(r'\belectron (?:microscope|diffraction|gun)\b',v):
            candidates.append(('electron',key,raw,'explicit electron instrument'))
        elif SYN.search(v):
            candidates.append((SYNCH,key,raw,'synchrotron source or instrument'))
        elif BEAM.search(v) and not re.search(r'\b(?:reactor|spallation|isis|frm ii|ber ii|j-parc)\b',v):
            candidates.append((SYNCH,key,raw,'explicit beamline'))
        elif BEAM_CODE.fullmatch(v) and xray:
            candidates.append((SYNCH,key,raw,'named X-ray beamline'))
        elif LAB_SOURCE.search(v) and not INSTITUTION.search(v):
            candidates.append((LAB,key,raw,'explicit laboratory source or X-ray tube'))
    if len({c[0] for c in candidates}) > 1:
        return UNKNOWN,'','','conflicting source descriptions'
    if candidates:
        return candidates[0]
    return UNKNOWN,'','',('X-ray without a stated source' if xray else 'no diagnostic radiation or source tag')


def radiation(scan, model, record, allow_model=True):
    """Prefer the scan itself. Do not transfer an unrelated experiment between blocks."""
    axis_key = record.get('axis_tag','') if record.get('axis_type')=='tof' else ''
    category,key,raw,reason = block_result(scan,axis_key)
    origin = 'profile'
    if category == UNKNOWN and allow_model and not reason.startswith('conflicting'):
        fallback = block_result(model)
        incompatible = reason.startswith('X-ray') and fallback[0] in {'neutron','electron','other'}
        if fallback[0] != UNKNOWN and not incompatible:
            category,key,raw,reason = fallback
            origin = 'structure'
        elif fallback[3].startswith('X-ray') and not incompatible:
            reason = fallback[3]
    if category == UNKNOWN:
        origin = ''
        evidence = 'not_reported'
    else:
        evidence = f'{origin} {key} = {raw}'
    return dict(radiation_source=category,radiation_source_evidence=evidence,
                radiation_origin=origin,radiation_tag=key,radiation_token=raw,
                radiation_reason=reason)


def linked_model(scan, model, single_block, same_block):
    if same_block:
        return False
    links = {s.casefold() for s in model.get('_pd_block_diffractogram_id',[]) if s}
    ids = {s.casefold() for s in scan.get('_pd_block_id',[]) if s}
    if ids and links:
        if len(links)!=1:
            return False
        if ids & links:
            return True
        # A pair of brackets around the scan ID is harmless when the CIF's
        # own block ID independently matches the measured block (COD 2108839).
        bare = {s[1:-1] for s in links if s.startswith('[') and s.endswith(']')}
        model_ids = {s.casefold() for s in model.get('_pd_block_id',[]) if s}
        if single_block and ids & bare & model_ids:
            return True
        # COD 2021792 has a stale CuSO4-PPD ID in the MnSO4 diffraction file.
        # Require agreement of both COD source blocks with the explicit link,
        # as well as the named MnSO4 profile file, before using the source.
        return (single_block and links == {'mnso4-ppd'} and ids == {'cuso4-ppd'}
                and scan.get('_cod_data_source_block') == model.get('_cod_data_source_block') == ['MnSO4-PPD']
                and scan.get('_cod_data_source_file') == ['lg3241MnSO4-PPDsup2.rtv']
                and model.get('_diffrn_source') == ['sealed X-ray tube'])
    return single_block and len(links)<=1


def for_profile(scan, model, record, single_block, same_block):
    return radiation(scan, model, record, linked_model(scan,model,single_block,same_block))

