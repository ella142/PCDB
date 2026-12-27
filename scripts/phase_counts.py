"""Evidence hierarchy for the number of reported crystalline phases per scan."""
import csv
import re
from functools import lru_cache
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
NAME = '_pd_phase_name'
ID = '_pd_phase_id'
BLOCK = '_pd_phase_block_id'
# The three reviewed pairs include the same measured block and diffractogram
# link in both CIFs. Each record supplies one phase of the same refinement.
PAIR = {
    '4105297': ('4105347', BLOCK), '4105347': ('4105297', BLOCK),
    '4110964': ('4110965', NAME), '4110965': ('4110964', NAME),
    '4117481': ('4117482', NAME), '4117482': ('4117481', NAME),
}
IGNORE_NAME = re.compile(
    r"^(?:from\s+.*|.*\.(?:cif|exp|cel|xtl)|\d+(?:\.\d+)?(?:\s*K)?|"
    r"all h's with updated water|magnetic peaks?|magnetic phase \d+|"
    r"unknown|unspecified|none|n/?a|[?.-]+)$", re.I)


def distinct(source, key):
    values = [' '.join(x.split()) for x in source.get(key, [])]
    if not values or any(v in ('', '?', '.') for v in values):
        return []
    if key == NAME and any(IGNORE_NAME.fullmatch(v) for v in values):
        return []
    # A label is one deposited value. Do not split a chemical name on punctuation.
    clean = {}
    for v in values:
        clean.setdefault(v.casefold() if key == NAME else v, v)
    return list(clean.values())


@lru_cache(maxsize=1)
def publication_records():
    with (ROOT / 'config/phase_publications.csv').open(encoding='utf-8-sig', newline='') as f:
        rows = list(csv.DictReader(f))
    by_key = {(r['cod_id'],r['block_name'],r['profile_source_file'],r['doi'].casefold()):r for r in rows}
    if len(by_key) != len(rows):
        raise ValueError('Duplicate publication evidence')
    for item in rows:
        if not (item['reference'].startswith('https://') and item['evidence'] and
                item['location'] and re.fullmatch('[1-9][0-9]*',item['phase_count'])):
            raise ValueError('Incomplete publication evidence')
    return by_key


def linked_pair(cid, model, scan, block_name, refs):
    if cid not in PAIR or len(refs) != 2:
        return None
    from profiles import fields, parse, get
    peer, key = PAIR[cid]
    other = ROOT / 'raw' / ('COD_' + peer)
    cif = parse(other / ('COD_' + peer + '.cif'))
    partner = fields(next((b for b in cif if b.name == peer), cif[0]))
    links = set(distinct(model,'_pd_block_diffractogram_id'))
    common = links.intersection(distinct(partner,'_pd_block_diffractogram_id'))
    if len(common) != 1 or not get(model,'_pd_block_id') or not get(partner,'_pd_block_id'):
        return None
    if get(model,'_pd_block_id') == get(partner,'_pd_block_id'):
        return None
    if get(scan,'_pd_block_id') and get(scan,'_pd_block_id') not in common:
        return None
    hkl = parse(other / ('COD_' + peer + '.hkl'))
    if not any(b.name == block_name for b in hkl):
        return None
    ids = distinct(model, key) + distinct(partner, key)
    if len(ids) == len(set(ids)) == 2:
        return key, sorted(ids), peer, next(iter(common))
    return None


def determine(model,scan,reflection,cid,block_name,filename,doi):
    """Count distinct measured phases. A formula or COD record is never counted."""
    refkey, refs = reflection
    result = dict(phase_count='',phase_class='',phase_source='not_reported',
                  count_tag='',phase_ids='',phase_origin='',phase_reason='',
                  phase_reference='',phase_reference_location='',
                  reflection_tag=refkey,reflection_ids=' | '.join(refs),
                  reported_phase_name=' | '.join(scan.get(NAME) or model.get(NAME) or []))
    def assign(n,source,origin,reason,key='',codes=()):
        if n < 1:
            raise ValueError('Nonpositive phase count')
        result.update(phase_count=n,phase_class='single' if n == 1 else 'multi',
                      phase_source=source,count_tag=key,phase_ids=' | '.join(codes),
                      phase_origin=origin,phase_reason=reason)
        return result

    choice = None
    for key in (ID,BLOCK,NAME):
        for origin, data in (('profile',scan),('structure',model)):
            labels = distinct(data,key)
            if labels:
                choice = key,labels,origin
                break
        if choice:
            break
    pair = linked_pair(cid, model, scan, block_name, refs)
    if pair and (not choice or len(choice[1]) < len(refs)):
        key,labels,other,link = pair
        return assign(len(labels),'cif','linked CIFs',
                      f'COD {cid} and {other} report distinct phases for diffractogram {link}.',
                      key,labels)
    conflict = False
    if choice:
        key,labels,origin = choice
        conflict = bool(refs) and (len(labels) != len(refs) or (key == ID and set(labels) != set(refs)))
        if not conflict:
            return assign(len(labels),'cif',origin,
                          f'{len(labels)} distinct phase identifier(s) in {key}.',key,labels)

    record = publication_records().get((cid,block_name,filename,doi.casefold()))
    if record and (not refs or int(record['phase_count']) == len(refs)):
        result.update(phase_reference=record['reference'],phase_reference_location=record['location'])
        return assign(int(record['phase_count']),'publication',record['location'],record['evidence'])
    if conflict or record:
        result['phase_reason'] = 'The phase list or publication conflicts with the scan reflection IDs. No unambiguous count.'
    elif refs:
        result['phase_reason'] = 'Reflection identifiers only. No qualifying phase list or sample-specific publication count.'
    elif result['reported_phase_name']:
        result['phase_reason'] = 'The phase name does not identify a crystalline phase. No sample-specific publication count.'
    else:
        result['phase_reason'] = 'No usable phase tags or explicit count for this scan in the checked publication metadata.'
    return result


def apply_decision(values,model,scan,reflection,cid,block_name,filename):
    result = determine(model,scan,reflection,cid,block_name,filename,values['doi'])
    origins = values['field_sources']
    for key in ('phase_count','phase_class','phase_source'):
        values[key] = result[key]
        origins.pop(key,None)
    origins['phase_source'] = ['evidence',result['phase_source']]
    if result['phase_count']:
        origins['phase_count'] = [result['phase_origin'],result['count_tag'] or result['phase_reference']]
        origins['phase_class'] = ['derived','phase_count']
    table = values['reported_phase_table']
    for key in (ID,BLOCK,NAME,'_pd_phase_mass_%'):
        if scan.get(key) or model.get(key):
            table[key] = scan.get(key) or model.get(key)
    if reflection[1]:
        table[reflection[0]] = reflection[1]
    return result

