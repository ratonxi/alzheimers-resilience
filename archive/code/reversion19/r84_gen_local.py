"""Asociaciones locales de SingleBrain y NG00156. No se estiman efectos genéticos individuales."""
from r84_gen_cruce import join,tabla,G,SRC,OUT,GW,emit,holm,hash0
from r84_gen_bloques import ROOT,bounds,body
from pathlib import Path
import pandas as pd,numpy as np,sys,json,io
from scipy import stats
SETS={'ext18':('Ext5','NEDD4L','rs2571221',57796850,'GLOBALRES_NC','rs2571244'),
      'in12':('IN4','FMNL3','rs12306481',49730293,'COGRES_NC','rs56737983'),
      'in7':('IN4','VGF','rs62466344',101700466,'COGRES',''),
      'in6':('IN4','RUNX2','rs76415069',44461038,'COGRES',''),
      'in2':('IN4','SCG2','rs17182821',223763613,'COGRES','')}
CORE={'ext18':['NEDD4L','ATP8B1'],'in12':['FMNL3','FAIM2','KMT2D','TMBIM6'],'in7':['VGF'],'in6':['RUNX2'],'in2':['SCG2']}
def read_chunk(key):
    sd,gen,rs,pos,w,leader=SETS[key]
    meta=json.loads((ROOT/(key+'.json')).read_text())
    assert meta['serie']==sd and meta['objetivo']==key
    raw=ROOT/sd/meta['bloque']
    assert hash0(raw,'sha256')==meta['sha256']
    a,b,p=body(raw)
    assert a==meta['primer'] and b==meta['ultimo']
    head=body(ROOT/sd/'0_131072.bgzf')[2].split(b'\n',1)[0]
    # Quitar únicamente bordes de línea que puedan estar incompletos.
    data=head+b'\n'+p.split(b'\n',1)[1].rsplit(b'\n',1)[0]+b'\n'
    d=pd.read_csv(io.BytesIO(data),sep='\t',low_memory=False)
    assert len(d)+1==data.count(b'\n')
    assert d['chr'].eq('chr'+str(meta['c'])).all()and d.pos.is_monotonic_increasing,(key,len(d),d['chr'].value_counts(),int((d.pos.diff()<0).sum()))
    assert d.pos.min()<meta['desde']<meta['hasta']<d.pos.max()
    d=d[d.pos.between(meta['desde'],meta['hasta'])].copy().reset_index(drop=True)
    d['ENSG']=d.feature.str.split('.',regex=False).str[0]
    name=tabla(G/'genes_grch37.tsv').set_index('ENSG').gen
    d['gen']=d.ENSG.map(name).fillna(d.ENSG)
    assert d.pos.notna().all()
    top=pd.read_csv(SRC/'cis'/(sd+'_eqtl_top_assoc.tsv.gz'),sep='\t',low_memory=False)
    top['ENSG']=top.feature.str.split('.',regex=False).str[0]
    assert top.ENSG.is_unique
    t=top[top.chr.eq('chr'+str(meta['c']))&top.pos.between(meta['desde'],meta['hasta'])].copy()
    checkcols=['feature','variant_id','pos','chr','ref','alt','Allele']
    comp=t.merge(d,on=checkcols,how='left',validate='one_to_many',suffixes=['_indice','_local'])
    assert len(t)==len(comp)and len(t)>0
    for se in ['Random_P','Random_Z']:
        np.testing.assert_allclose(comp[se+'_indice'],comp[se+'_local'],rtol=.0002,atol=1.e-280,equal_nan=True)
    lead=d[d.gen.eq(gen)&d.variant_id.eq(rs)]
    assert len(lead)==1 and lead.pos.iloc[0]==pos,(gen,rs,len(lead))
    d['principal']=d.variant_id.eq(d.ENSG.map(top.set_index('ENSG').variant_id))
    # qval pertenece solo a la asociación principal.
    d['qval']=d.ENSG.map(top.set_index('ENSG').qval).where(d.principal)
    # Muchas variantes por gen en la tabla completa. La clave abarca gen, marcador y alelos.
    d['duplicado']=d.duplicated(checkcols,keep=False)
    d=join(d)
    zz=d.Random_Z.to_numpy(float);pp=d.Random_P.to_numpy(float)
    nominal=2*stats.norm.sf(np.abs(zz))
    ok=np.isfinite(zz)&np.isfinite(pp)&(pp>0)&(nominal>0)
    error=abs(np.log10(pp[ok])-np.log10(nominal[ok]))
    ok2=np.column_stack([d['sd_tissue_'+str(i)].to_numpy(float)>0 for i in range(4)])
    zb=np.column_stack([d['z_tissue_'+str(i)].to_numpy(float) for i in range(4)])
    d['n_fuentes']=ok2.sum(1)
    d['mismo_signo']=((zz[:,None]*zb>0)&ok2).sum(1)
    d['discordante']=((zz[:,None]*zb<0)&ok2).sum(1)
    d['principal_clinica']=d.variant_id.eq(leader)
    d['seleccion']=d.gen.isin(CORE[key])
    meta.update(total=len(d),variantes=d.variant_id.nunique(),posiciones=d.pos.nunique(),genes=d.ENSG.nunique(),
      indices=len(comp),z_p_comparables=ok.sum(),z_p_dif_mayor001=(error>.001).sum(),max_error_log10=error.max(),mediana_error= np.median(error),
      dup_pos=d.duplicated(['pos','ENSG'],keep=False).sum(),cruces=d.recuperado.sum(),duplicado_comun=d[d.recuperado].duplicated(['chr37','b37','ENSG'],keep=False).sum())
    dest=G/'local';dest.mkdir(parents=True,exist_ok=True)
    d.to_parquet(dest/(key+'.parquet'))
    print(key,'datos',meta['total'],meta['variantes'],meta['genes'],meta['indices'],meta['max_error_log10'],meta['duplicado_comun'],flush=True)
    sel=(d.principal|d.principal_clinica|d.variant_id.eq(rs))&d.seleccion
    print(d.loc[sel,['gen','variant_id','pos','Random_P','Random_Z','qval','recuperado',w,'n_fuentes','mismo_signo']].to_string(index=False),flush=True)
    return meta,d
def collect(keys):
    meta=[];brief=[];summ=[]
    for key in keys:
        desc,z=read_chunk(key)
        meta.append(desc)
        sd,gen,rs,pos,w,leader=SETS[key]
        special=z[z.principal|z.principal_clinica|z.variant_id.eq(rs)].copy()
        special.insert(0,'bloque',key)
        brief.append(special)
        for g in sorted(set(z.gen)|set(CORE[key])):
            d=z[z.gen.eq(g)]
            a=d[d.recuperado];b=d[d.principal]
            summ.append(dict(bloque=key,serie=sd,gen=g,previsto=g in CORE[key],n=len(d),medidos=len(a),mapeos_unicos=a.b37.nunique(),
                no_palindromicos=(a.estricto&~a.palindromo).sum(),p_min=d.Random_P.min(),p_compartido=a.Random_P.min(),principal=len(b),
                recuperado_principal=int(b.recuperado.sum()),P_indice=b.Random_P.min(),q_indice=b.qval.min(),expresion_en_lider=d.loc[d.principal_clinica,'Random_P'].min()))
    tag='_'.join(keys)
    for k,out in [('origen',meta),('censo',summ),('referencias',pd.concat(brief,ignore_index=True))]:
        emit(OUT,'local_'+tag+'_'+k,pd.DataFrame(out))
if __name__=='__main__':collect(sys.argv[1:])
