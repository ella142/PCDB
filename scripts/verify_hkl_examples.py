"""Check examples from the HKL mirror against fresh downloads from COD."""
from network import *
import re,json
from pathlib import Path
import gemmi
def compare():
    out=P/'database/hkl_checks'
    out.mkdir(exist_ok=True)
    checks=[]
    for i,key in enumerate(('1518798','2107284','4105040','4328355','4337040')):
        if i:time.sleep(10)
        url=BASE+key+'.hkl'
        existing=(P/'raw'/('COD_'+key)/('COD_'+key+'.hkl')).read_bytes()
        target=out/(key+'.hkl')
        s=dict(cod_id=key,source_url=url,mirror_sha256=sha(existing))
        try:
            if target.exists():b=target.read_bytes()
            else:
                r=requests.get(url,timeout=(15,35));r.raise_for_status()
                b=r.content
                assert re.search(rb'(?mi)^data_',b)
                gemmi.cif.read_string(b)
                target.write_bytes(b)
            getrev=lambda a:re.search(rb'\$Revision:\s*(\d+)',a[:1500])[1].decode()
            s.update(live_sha256=sha(b),download_time=datetime.datetime.fromtimestamp(target.stat().st_mtime,datetime.timezone.utc).isoformat(),file_size=len(b),revision=getrev(b),mirror_revision=getrev(existing),byte_match=b==existing,non_header_match=b[b.index(b'data_'):]==existing[existing.index(b'data_'):])
        except Exception as e:s['error']=str(e)
        checks.append(s);print(utc(),s,flush=True)
        (P/'reports/hkl_online_checks.json').write_text(json.dumps(checks,indent=2)+'\n',encoding='utf8')
if __name__=='__main__':compare()
