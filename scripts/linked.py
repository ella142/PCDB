from bulk import *
todo=sorted(ids('hkl_missing.lst'))
for n in range(4):
    todo=[i for i in todo if not (C/(i+'.cif')).exists()]
    if not todo:break
    transfer((n if n<3 else 405,todo))
linked={};absent=[]
for i in sorted(ids('hkl_missing.lst')):
    p=C/(i+'.cif')
    if p.exists():
        m=re.search(rb'(?mi)^_cod_(?:database_fobs_code|related_diffrn_file_code)\s+(\d+)',p.read_bytes())
        if m:
            k=m[1].decode()
            linked[i]=k
            if not (HKL/k[0]/k[1:3]/k[3:5]/(k+'.hkl')).exists():absent.append(k)
    else:print('missing',i)
print(len(linked),len(set(linked.values())),sorted(set(absent)))
(DB/'related_hkl.json').write_text(json.dumps(linked,indent=2))

