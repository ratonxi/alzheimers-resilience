"""Control aritmético sin acceso a los archivos individuales. Ejecutar sin -O."""
from pathlib import Path
import argparse,hashlib,itertools
import numpy as np
import pandas as pd
from scipy import stats
BASE='gr_ves'
P='VGF_SCG'
ROOT=Path(__file__).resolve().parent
def checkhash():
 path=ROOT/'SHA256.txt'
 if not path.is_file():return
 lines=path.read_text(encoding='utf8').splitlines()
 for l in lines:
  key,file=l.split('  ',1)
  f=(ROOT/file).resolve()
  assert f.is_relative_to(ROOT) and f.is_file()and hashlib.sha256(f.read_bytes()).hexdigest()==key,file
 print('Huellas verificadas',len(lines))
def holm(p):
 q=np.array(p);i=np.argsort(q);r=q[i]*np.arange(len(q),0,-1)
 return np.minimum(1,np.maximum.accumulate(r)[np.argsort(i)])
def compare(x,y):
 assert np.allclose(x,y,rtol=1.e-6,atol=2.e-8,equal_nan=False),np.max(abs(np.asarray(x)-np.asarray(y)))
def run(path,orig):
 def table(n):return pd.read_csv(path/('r6_'+n+'.tsv'),sep='\t',low_memory=False)
 a=table('granulos_datos')
 d=a[(a.version=='base')&a.senal.eq(BASE)].copy()
 s=table('gran_perm_quita')
 v=d.merge(s,on=['serie','bloque','n','clase'],validate='one_to_one',suffixes=['','_hc'])
 assert len(d)==len(v)
 compare(v.b,v.b_hc)
 compare(v.cambio,100*np.expm1(np.log(2)*v.rango_exposicion*v.b))
 compare(v.p,2*stats.t.sf(abs(v.r)*np.sqrt(v.df/np.maximum(1.-v.r**2,1.e-14)),v.df))
 compare(v.p_hc,2*stats.t.sf(abs(v.b/v.se),v.df))
 compare(v.li,v.b-stats.t.ppf(.975,v.df)*v.se)
 compare(v.ls,v.b+stats.t.ppf(.975,v.df)*v.se)
 v['z0']=np.sign(v.r)*stats.norm.isf(v.p/2.)
 compare(v.z,v.z0)
 main=v[v.clase.eq('S-E')]
 assert len(main)==10 and (main.omite_max<0).all()and(main.r<0).all()
 print('Sst menos L2/3, series con signo negativo y sin inversión al retirar una persona',len(main))
 print('Registros de persona por serie',main.n.sum(),'completos',main.completas.sum())
 m=table('granulos_meta')
 for (cl,b),u in v.groupby(['clase','bloque']):
  rec=m[(m.version=='base')&m.senal.eq(BASE)&m.clase.eq(cl)&m.bloque.eq(b)].iloc[0]
  z=np.sqrt(u.n)@u.z0/np.sqrt(u.n.sum())
  compare(z,rec.z)
  compare(2*stats.norm.sf(abs(z)),rec.p)
 old=table('gran_origen')
 f=old[old.senal.eq(BASE)]
 for row in f.itertuples():
  sub=v[v.clase.eq(row.clase)].set_index('serie').loc[row.orden.split()]
  w=np.sqrt(sub.n);vals=w*sub.z0
  z=vals.sum()/np.sqrt(sub.n.sum())
  rest=(vals.sum()-vals)/np.sqrt(sub.n.sum()-sub.n)
  compare(z,row.z);compare(max(rest),row.sin_una)
 families=[['GSE263468','GSE129308'],['GSE157827','297004'],['GSE147528','Rexach','243292'],['GSE188545'],['272082'],['222494']]
 tmp=f[f.conjunto.eq('seis')&f.clase.eq('S-E')]
 assert set(tmp.orden)=={' '.join(p)for p in itertools.product(*families)} and len(tmp)==12
 print('Rango de z en las doce selecciones',round(tmp.z.min(),5),round(tmp.z.max(),5))
 zero=table('gran_ceros_detalle')
 for met in ['miembros','suma_directa']:
  q=zero[(zero.clase=='S-E')&zero.metodo.eq(met)]
  assert len(q)==10 and (q.b<0).all()and(q.r<0).all()
 mc=table('gran_perm_montecarlo')
 compare(mc.p,(mc.iguales_o_mas+1)/(mc.permutaciones+1))
 for marks,x in mc.dropna(subset=['holm4']).groupby(['bloque','modo']):
  assert len(x)==4
  compare(holm(x.p.values),x.holm4)
 sea=table('diez_sea')
 for k,n in [('holm24',24),('holm18',18)]:
  z=sea.dropna(subset=[k]);assert len(z)==n
  compare(z.p,2*stats.t.sf(abs(z.b/z.se),z.gl))
  compare(holm(z.p),z[k])
  print('Asociaciones con',k,'menor que 0,05',int((z[k]<.05).sum()))
 q=sea[(sea.clase=='S-E')&sea.senal.eq(BASE)&sea.area.eq('MTG+DFC')&sea.tec.eq('10Xv3.1')&sea.y.eq('tau_r')&sea.modelo.eq('base')].set_index('version')
 compare(q.at['directa','b'],q.at['subtipo_fuera','b']+q.at['esperada_fuera','b'])
 fp=table('gran_trio_prot')
 for h,k in [('holm5',5),('holm40',40)]:
  t=fp.dropna(subset=[h]);assert len(t)==k
  compare(t.p,2*stats.t.sf(abs(t.b/t.se),t.gl))
  compare(holm(t.p),t[h])
  compare(100*np.expm1(np.log(2)*t.b),t.cambio)
 for label,frame,dims in [('proteína',fp,['area','modelo','variable','version']),('ARN',table('gran_trio_geo'),['serie','clase']),('Seattle',table('gran_trio_sea').query("y=='tau_r' and modelo=='base'"),['area','tec','clase'])]:
  t=frame[frame.senal.isin([BASE,'quita_VGF',P])].pivot(index=dims,columns='senal',values='b').dropna()
  compare(t[BASE],t.quita_VGF+t[P]/3.)
  print('Descomposiciones de pendientes verificadas',label,len(t))
 a=table('gran_trio_auc_pares')
 compare(a.dif_vgf,(a.mas-a.menos)/a.pares)
 b=table('gran_trio_tejido')
 c=table('gran_pep')
 z=pd.read_csv(orig,sep='\t')if orig else table('gran_fuentes')
 if orig is None:assert len(z)==20
 for row in z.itertuples():
  if row.fuente=='Podvin':t=c[c.senal.eq(row.senal)&c.metodo.eq('suma')&c.pc.eq(.5)]
  elif row.fuente=='ROSMAP_ARN':
   t=b[b.senal.eq(row.senal)&b.tabla.eq(19)&b.conjunto.eq('iguales')&b.grupo.eq('AsymAD')&b.ref.eq('AD')]
   assert t.n1.item()+t.n0.item()==row.n
  else:
   t=fp[fp.senal.eq(row.senal)&fp.area.eq(row.fuente)&fp.principal]
   assert t.n.item()==row.n
  assert len(t)==1
  compare(row.b,t.b.item());compare(row.p,t.p.item())
 print('Comprobaciones con segundo lector de los suplementos',len(z))
 print('OK')
if __name__=='__main__':
 if not __debug__:raise RuntimeError('No utilizar python -O')
 parser=argparse.ArgumentParser(description=__doc__)
 parser.add_argument('--tablas',type=Path,default=ROOT/'resultados')
 parser.add_argument('--fuentes',type=Path)
 opts=parser.parse_args()
 checkhash();run(opts.tablas,opts.fuentes)
