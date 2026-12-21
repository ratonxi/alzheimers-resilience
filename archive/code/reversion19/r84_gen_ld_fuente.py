"""Recupera solo asociaciones agregadas de Ensembl, sin genotipos particulares."""
from r84_gen_lectura import *
from datetime import datetime,timezone
import json,time,hashlib,requests,os
root=G/'ld'
root.mkdir(exist_ok=True)
prefix='https://rest.ensembl.org/'
pop='1000GENOMES:phase_3:EUR'
def ask(key,path,ids=None):
    assert re.fullmatch('[A-Za-z0-9_]+',key)
    file=root/(key+'.json')
    params=dict(url=prefix+path,ids=ids)
    if file.exists():
        t=json.loads(file.read_bytes())
        assert t['url']==params['url'] and t['ids']==ids
        return t['result']
    for i in range(4):
        try:
            time.sleep(.29)
            options=dict(headers={'Accept':'application/json','Content-Type':'application/json'},timeout=(15,68))
            if ids is None:r=requests.get(prefix+path,**options)
            else:
                assert len(ids)<=200 and all(re.fullmatch(r'rs\d+',a) for a in ids)
                r=requests.post(prefix+path,json={'ids':ids},**options)
            if r.status_code==429:
                time.sleep(float(r.headers.get('Retry-After',10))+1); continue
            if r.status_code not in (400,404):r.raise_for_status()
            obj=r.json()
            if r.status_code in (400,404):obj={'error':str(obj.get('error',r.status_code))[:140]}
            meta=dict(**params,result=obj,fecha=datetime.now(timezone.utc).isoformat(),http=int(r.status_code),sha_cuerpo=hashlib.sha256(r.content).hexdigest())
            tmp=file.with_suffix('.tmp')
            tmp.write_text(json.dumps(meta,ensure_ascii=False,separators=(',',':')),encoding='utf8')
            tmp.replace(file)
            return obj
        except (ValueError,requests.RequestException) as e:
            print('Conexión',key,type(e).__name__,i,flush=True)
            if i>=3:raise
            time.sleep(2+4*i)
    raise RuntimeError(key)
def select(label):
    src=tabla(OUT/'r84_gen_panel_cis.tsv')
    u=src[(src.prueba=='COGRES')&src.prioritario].copy()
    assert len(u)==312
    focus=(u.trio if label=='trio'else ~u.trio)
    d=u[focus&u.feature.notna()&u.p.isna()]
    ids=sorted(set(d.variant_id))
    assert all(re.fullmatch(r'rs\d+',i) for i in ids)
    return ids
def download(label):
    assert label in ['trio','resto']
    print(ask('ens_release','info/data'),ask('ens_rest','info/rest'),flush=True)
    tag='ld/human/{}/'+pop+'?r2={};window_size=500'
    test=ask('control_1042779',tag.format('rs1042779','0.8'))
    assert len(test)>5 and isinstance(test,list)and any(float(t['r2'])>.8 for t in test)
    print('Control positivo',len(test),flush=True)
    refs=select(label)
    cut='0.5' if label=='trio' else'0.8'
    ids=set(refs);fail=[];emp=0
    for j,key in enumerate(refs):
        nm='ld_'+label+'_'+key
        pairs=ask(nm,tag.format(key,cut))
        if not isinstance(pairs,list):
            print(key,'sin respuesta LD',str(pairs)[:99],flush=True);fail.append(key);continue
        emp+=int(not len(pairs))
        for p in pairs:
            assert p['population_name']==pop and float(p['r2'])>=float(cut)-1.e-6
            assert key in [p['variation1'],p['variation2']]
            ids.update([t for t in [p['variation1'],p['variation2']]if re.fullmatch(r'rs\d+',t)])
        if j%10==0 or label=='trio':print(label,j,key,len(pairs),len(ids),flush=True)
    print(label,'Consultas',len(refs),'vacías',emp,'con error',len(fail),'marcadores',len(ids),flush=True)
    ids=sorted(ids)
    for i in range(0,len(ids),160):
        page=ids[i:i+160]
        key=hashlib.sha256(' '.join(page).encode()).hexdigest()[:16]
        result=ask('tabla_'+label+'_'+key,'variation/human/',page)
        assert not 'error'in result and len(result)>0
        if not i:
            oi=next(iter(result))
            print('Ejemplo de referencia',oi,str(result[oi].get('mappings'))[:192],flush=True)
        if i%800==0:print('Posiciones',i+len(page),flush=True)
    print('Listo',label,flush=True)
if __name__=='__main__':
    for s in sys.argv[1:]:download(s)
