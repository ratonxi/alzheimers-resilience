"""Chicago. Preparación reproducible a partir de los datos descargados el 16."""
from pathlib import Path
import sys, csv, hashlib, collections, re, statistics
base=Path(__file__).resolve().parent
b=base.parents[1]/'datos16'
sys.path.insert(0,str(b/'vendor'))
import numpy as np
from scipy import stats

XLS=b.parent/'pentraxin'/'NRN1_mmc11.xlsx'
TAB=b/'integrado'/'proteinas_BA6_BA37.tsv'
chi=b/'chicago'
YU=chi/'yu2020_8.tsv'
Z24=chi/'zammit2024_tmt_dominios.tsv'
Z22=chi/'zammit2022_52.tsv'
Z25=chi/'zammit2025_40.tsv'
Z25T=chi/'zammit2025_tabla2_17.tsv'
def leer(p):
    with p.open(encoding='utf-8-sig',newline='') as f:
        return list(csv.DictReader(f,delimiter='\t'))
def escribir(p,rows,keys=None):
    if not keys:keys=list(rows[0])
    with (base/p).open('w',encoding='utf-8',newline='') as f:
        w=csv.DictWriter(f,fieldnames=keys,delimiter='\t',lineterminator='\n',extrasaction='ignore')
        w.writeheader();w.writerows(rows)
def entra(p):
    return {'archivo':p.relative_to(b.parent).as_posix(),'bytes':p.stat().st_size,
            'sha256':hashlib.sha256(p.read_bytes()).hexdigest()}
def norm(s):
    return s.strip().upper()
def signo(x):
    return '+' if float(x)>0 else '-' if float(x)<0 else '0'
def comprobar_libro(wb,ix,df):
    sheet=wb.worksheets[ix]
    stream=sheet.iter_rows(min_row=3,values_only=True)
    names=next(stream)
    for i,(r,excel) in enumerate(zip(df,stream,strict=True),start=4):
        for k,value in zip(names,excel,strict=True):
            if k not in ('NETcolors','ProteinID'):
                assert np.isclose(float(r[k]),float(value),atol=1e-14,rtol=1e-12), (i,k)
            else:assert r[k]==str(value), (i,k,r[k],value)
        assert r['gen']==r['ProteinID'].partition('|')[0]
        r['fila']=i
def auditar(reg,df,n):
    # ANOVA de una vía, medias relativas a AD. Se toman filas compatibles con
    # los tres tamaños nominales. Las demás pueden tener observaciones ausentes.
    F,p,d,c,ca,pt=np.array([[float(r[key]) for key in ['F-Value','Pr(>F)','diff AsymAD-AD','diff Control-AD','diff Control-AsymAD','AsymAD-AD']]for r in df]).T
    assert np.isfinite(np.array([F,p,d,c,ca,pt])).all() and (pt>=0).all() and (pt<=1).all()
    assert np.max(np.abs(d+ca-c))<1e-12
    n=np.asarray(n);dfres=n.sum()-3
    assert dfres==106
    full=np.where(np.isclose(p,stats.f.sf(F,2,dfres),rtol=1e-9,atol=1e-13))[0]
    ii=sorted(set(full[np.linspace(0,len(full)-1,21,dtype=int)])|
              {j for j in full if df[j]['gen'] in ('NRN1','APP')})
    out=[]
    for i in ii:
        mu=np.array([0,d[i],c[i]])
        mse=np.sum(n*(mu-np.average(mu,weights=n))**2)/(2*F[i])
        se=np.sqrt(mse*(1/n[0]+1/n[1]))
        tk=stats.studentized_range.sf(np.sqrt(2)*abs(d[i])/se,3,dfres)
        ts=[abs(mu[j]-mu[k])/np.sqrt(mse*(1/n[j]+1/n[k])) for j,k in [(0,1),(0,2),(1,2)]]
        raw_p=stats.t.sf(ts,dfres)*2
        order=np.argsort(raw_p)
        holm=min(1,np.maximum.accumulate(raw_p[order]*[3,2,1])[np.argsort(order)[0]])
        out.append(dict(region=reg,fila=df[i]['fila'],ProteinID=df[i]['ProteinID'],
                        p_original=pt[i],p_tukey_reconstruida=tk,p_holm_3_reconstruida=holm,
                        error_abs_tukey=abs(tk-pt[i]),error_abs_holm=abs(holm-pt[i])))
    print(reg,'Tukey control',len(out),'error máx.',max(r['error_abs_tukey'] for r in out))
    assert max(r['error_abs_tukey'] for r in out)<1e-6
    bh=stats.false_discovery_control(pt,method='bh')
    for r,q in zip(df,bh,strict=True):r['q']=float(q)
    print(reg,'p<0,05',int((pt<.05).sum()),'BH<0,05',int((bh<.05).sum()))
    return out

def publicaciones():
    # Cada estudio se conserva por separado. Sin extrapolar a proteínas no listadas.
    pub=collections.defaultdict(dict)
    for r in leer(YU):
        g=norm(r['simbolo'])
        assert 'b_yu' not in pub[g]
        pub[g].update(b_yu=r['estimacion'],se_yu=r['SE'],p_yu=r['p'])
    z24=leer(Z24)
    assert sum(r['dominio']=='global' for r in z24)==42
    for r in z24:
        if r['dominio']!='global':continue
        g=norm(r['etiqueta_original'])
        assert 'b_zammit' not in pub[g]
        v=r['p_original']
        p=v.replace('x10-','e-') if re.fullmatch(r'\d+(\.\d+)?x10-\d+',v) else ''
        pub[g].update(b_zammit=r['estimacion'],se_zammit=r['SE'],p_zammit=p,
                      orden_zammit=r['orden'],revisar_zammit=r['revisar'])
    nonlin={r['etiqueta']:r for r in leer(Z25T)}
    srmlist=[]
    for year,path in [(2022,Z22),(2025,Z25)]:
        signs=collections.defaultdict(list)
        for r in leer(path):
            label=r['etiqueta']
            sym=label.partition('_')[0]
            # Los péptidos de tau se conservan sin asignarlos a una entrada MAPT total.
            g='' if sym=='TAU' else sym
            value=r['estimacion'] if year==2022 else r['estimacion_aprox_figura']
            tab=nonlin.get(label,{}) if year==2025 else {}
            srmlist.append(dict(anio=year,orden=r['orden'],gen=g,peptido=label,
                      signo=signo(value),estimacion=value,aprox='si' if year==2025 else 'no',
                      se=r['SE'] if year==2022 else r['SE_figura'],
                      p_impresa=r['p_impresa_FDR'] if year==2022 else r['p_impresa_figura'],
                      pendiente_tabla2=tab.get('estimacion',''),p_lineal_tabla2=tab.get('p_lineal_impresa',''),
                      aviso=r.get('revisar','')))
            if g:signs[g].append(signo(value))
        for g,dirs in signs.items():
            pub[g]['srm'+str(year)]=dirs[0] if len(set(dirs))==1 else 'mixto'
            pub[g]['n_srm'+str(year)]=len(dirs)
    assert len(srmlist)==92
    escribir('srm_peptidos.tsv',srmlist)
    return pub

def preparar():
    import openpyxl
    escribir('fuentes.tsv',[entra(p)for p in (XLS,TAB,YU,Z24,Z22,Z25,Z25T)])
    pub=publicaciones()
    prot=leer(TAB)
    wb=openpyxl.load_workbook(XLS,read_only=True,data_only=True)
    by_region={};audit=[];extra=[]
    for k,(region,ns) in enumerate([('BA6',[32,53,24]),('BA37',[33,52,24])],start=1):
        block=[r for r in prot if r['region']==region]
        assert len(block)==7788 and len({r['ProteinID'] for r in block})==7787
        comprobar_libro(wb,k,block)
        audit.extend(auditar(region,block,ns))
        data=collections.defaultdict(list)
        for r in block:data[norm(r['gen'])].append(r)
        assert len(data['0'])==23 and not any(g=='' for g in data)
        for g,rows in data.items():
            if len(rows)>1 or g=='0':
                for r in rows:
                    extra.append(dict(region=region,fila=r['fila'],gen=g,
                                      ProteinID=r['ProteinID'],d=r['diff AsymAD-AD'],p=r['AsymAD-AD'],bh=r['q']))
        del data['0']
        by_region[region]=data
        print(region,len(data),'símbolos',sum(len(v)==1 for v in data.values()),'con entrada única')
    wb.close()
    escribir('control_tukey.tsv',audit)
    escribir('entradas_multiples.tsv',extra)
    a,z=by_region.values()
    assert a.keys()==z.keys() and all([x['ProteinID'] for x in a[g]]==[x['ProteinID'] for x in z[g]] for g in a)
    fields=('gen d6 p6 d37 p37 b_yu b_zammit q6 q37 n_BA proteinID_unico fila_xlsx med6 med37 '
            'se_yu p_yu se_zammit p_zammit orden_zammit revisar_zammit srm2022 n_srm2022 srm2025 n_srm2025').split()
    output=[]
    for g in sorted(set(a)|set(pub)):
        aa=a.get(g,[]);zz=z.get(g,[])
        x=dict(gen=g,n_BA=len(aa),**pub.get(g,{}))
        if aa:
            if len(aa)==1:
                x.update(proteinID_unico=aa[0]['ProteinID'],fila_xlsx=aa[0]['fila'])
                assert aa[0]['fila']==zz[0]['fila']
            for name,rows in [('6',aa),('37',zz)]:
                if len(rows)==1:
                    x['d'+name]=rows[0]['diff AsymAD-AD']
                    x['p'+name]=rows[0]['AsymAD-AD']
                    x['q'+name]=format(rows[0]['q'],'.10g')
                else:x['med'+name]=statistics.median(float(r['diff AsymAD-AD']) for r in rows)
        output.append(x)
    assert len(output)==len({r['gen'] for r in output})
    escribir('proteinas.tsv',output,fields)
    escribir('dlpfc.tsv',[r for r in output if r['gen'] in pub],fields)
    print('Filas unificadas',len(output),'DLPFC',len(pub),'sin BA',len(set(pub)-set(a)))
    print('NRN1',next(r for r in output if r['gen']=='NRN1'))
if __name__=='__main__':preparar()
