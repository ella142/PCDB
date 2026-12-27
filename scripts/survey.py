from acquire import *
import collections,gemmi
cifs={row['cod_id']:Path(row['local_path']) for row in csv.DictReader(open(SRC/'combined_inventory.csv',encoding='utf-8-sig'))}
for f in C.glob('*.cif'):cifs[f.stem]=f
hkls={p.stem:p for p in HKL.glob('*/*/*/*.hkl') if p.stem in ids('live_powder.tsv')} if False else {}
d=ids('live_powder.tsv')
for a in d:
    p=HKL/a[0]/a[1:3]/a[3:5]/(a+'.hkl')
    if p.exists():hkls[a]=p
print('total',len(cifs),len(hkls))
for files in (cifs,hkls):
    s=collections.Counter();y=collections.Counter();axis=collections.Counter();m=collections.Counter();found=set();multiple=[];links={};ty=collections.Counter()
    for k,p in sorted(files.items()):
        b=p.read_bytes()
        if b'_pd_' not in b.lower() and b'_pd.' not in b.lower():continue
        try:doc=gemmi.cif.read_string(b)
        except Exception as e:print(k,str(e)[:160]);continue
        for block in doc:
            for item in block:
                if item.pair:
                    a,v=item.pair;a=a.lower()
                    s[a]+=1
                    if 'fobs_code' in a or 'related_diffrn_file' in a:links[k]=v
                    if a in ('_diffrn_radiation_probe','_pd_instr_geometry','_pd_meas_geometry') and v not in ('.','?'):ty[a,v]+=1
                elif item.loop:
                    tags=tuple(t.lower() for t in item.loop.tags)
                    for a in tags:s[a]+=1
                    if any(t.startswith(('_pd_meas','_pd_proc')) and ('intens' in t or 'counts' in t) and 'bkg' not in t for t in tags):
                        y.update([t for t in tags if t.startswith('_pd')])
                        axis[tuple(t for t in tags if '2theta' in t or 'tof' in t or 'flight' in t or 'spacing' in t or 'recip' in t)]+=1
                        if k in found:multiple.append(k)
                        found.add(k)
                        if item.loop.length()<30:print('short',k,item.loop.length(),tags[:5])
                        if len(doc)>1:m[k]+=1
    print('files',len(found),'shared',len(found&set(hkls)),'multi',len(multiple),multiple[:6],'blocks',len(m),m.most_common(10))
    print('links',len(links),len([k for k in links if k!=links[k]]),list((k,v) for k,v in links.items() if v!=k)[:15])
    print('axis',axis,'types',ty.most_common(20));print('loop',y)
    print({k:v for k,v in s.items() if any(t in k for t in ['intens','counts','geometry','mode','_cod_related','fobs_code','_pd_phase_','class','_pd_instr_','_pd_proc_number','_pd_meas_number']) and not k.startswith('_refl')})
    if files==cifs:cf=found
    else:print('overlap',len(found&cf),'hkl only',len(found-cf))

