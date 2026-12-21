from base import *
from ct_perfiles import SEL,PIECES,PRE,V0,V1
from nrn_efecto import hcop,removegenes
from fuentes_extra import new
from functools import lru_cache
EXTRA_CT=set(SEL+PRE+V0+V1+['RAB3A'])|set(removegenes())
@lru_cache(None)
def mouse():
 w=new('7414858',5)
 t=hcop('mouse',3)
 data={}
 for k,n in [(1,'local'),(2,'germinal')]:
  a=w.get_sheet_by_index(k).to_python()
  assert a[7]==['geneName','logFC','FDR (BH)']
  d=pd.DataFrame(a[8:],columns=['gen','logFC','FDR'])
  assert d.FDR.between(0.,1.).all() and d.FDR.is_monotonic_increasing and np.isfinite(d.logFC).all()
  d['simbolo']=d.gen.str.upper()
  d['homologo']=d.simbolo.map(t.humano)
  d['unico']=d.simbolo.notna()&d.simbolo.ne('')&~d.simbolo.duplicated(keep=False)
  d['firme']=d.homologo.notna()&d.unico&~d.homologo.duplicated(keep=False)
  d['fuera']=d.homologo.isin(EXTRA_CT)
  d['efecto']=(-1 if k==1 else 1)*d.logFC
  assert d.loc[d.gen=='Vgf','logFC'].item()<0.
  data[n]=d
 return data
def ct_weights():
 data=mouse()
 o={}
 for k,d in data.items():
  o['VGF_'+k]=d[d.firme&~d.fuera].set_index('homologo').efecto
 y=tab('nrn_pesos').set_index('gen').hcop
 o['NRN1']=y[y.abs()>1.e-14]
 pu=tab('pv_sub_union_genes').set_index('gen')
 hcopmouse=hcop('mouse').humano
 t=pu.assign(h=pu.index.map(hcopmouse)).dropna(subset=['h'])
 t=t[~t.h.isin(EXTRA_CT)].set_index('h')
 o['placa']=t.b
 m=tab('pv_sub_placas_lista')
 nine=m[m.grupo50&m.en_fuente].groupby('humano').size()
 nine=nine.index[nine.eq(3)]
 assert len(nine)==9
 assert set(nine)<=set(t.index)
 o['nueve']=pd.Series(t.index.isin(nine).astype(float),index=t.index)
 p=pd.concat(o,axis=1).sort_index()
 assert p.index.is_unique and p.notna().any(axis=1).all()
 p=p.loc[~p.index.isin(EXTRA_CT)]
 p.index.name='gen'
 save(p.reset_index(),'ct_vectores')
 print('pesos',p.count().to_dict(),flush=True)
 return p
if __name__=='__main__':
 from ct_perfiles import profiles,nested
 from ct_interaccion import fpkm
 d,x=fpkm()
 p=ct_weights()
 out=profiles(d,p,R)
 s=nested(d,R)
 print(out.query("eps==.5 and familia=='min1'and metodo in ['principal','directo']").pivot(index='panel',columns='contraste',values='media').round(5).to_string())
 print(s.query("eps==.5 and escala=='log2'and metodo=='entrena'").round(5).to_string(index=False))
