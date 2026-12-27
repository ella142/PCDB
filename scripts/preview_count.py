import sys,collections,json
sys.path.insert(0,str(__import__('pathlib').Path(__file__).resolve().parent))
from finalize import *
from acquire import ids
candidates=lambda:ids('live_powder.tsv')|ids('extra_cifs.lst')
entries,excluded,bad=source_scan()
print(json.dumps(dict(accepted=len(entries),cod_ids=len({e['cod_id'] for e in entries}),excluded=len(excluded),parse_errors=len(bad),role=collections.Counter(e['role'] for e in entries),axis=collections.Counter(e['record']['axis_type'] for e in entries),raw_processed=collections.Counter(e['record']['observation_source'] for e in entries)),indent=2),flush=True)

