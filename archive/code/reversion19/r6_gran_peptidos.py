from r6_granulos import *
from fuentes_extra import new
from gvd_cognicion import accessions
from itertools import combinations
CG=['CHGA','CHGB','SCG5']
def take(j,k):
 raw=new(9264367,j).get_sheet_by_index(k).to_python()
 return pd.DataFrame(raw[1:],columns=raw[0])
def ingest():
 p=take(0,0);q=take(1,2)
 cells=['#Spec '+group+str(j)+'_'+str(u) for group in ['C','AD']for j in range(1,5)for u in [1,2]]
 assert np.array_equal(p[cells].sum(axis=1),p['#Spec'])
 assert not p[cells].isna().any().any()
 p=p[~p['Protein Accession'].str.contains('#')].copy()
 p['ac']=p['Protein Accession'].str.split('|',regex=False).str[0]
 p['gen']=p.ac.map(accessions())
 p['iso']=p.Peptide.str.replace(r'^[A-Z-]\.','',regex=True).str.replace(r'\.[A-Z-]$','',regex=True)
 p['sinmod']=p.iso.str.replace(r'\([^)]*\)','',regex=True)
 # Evitar duplicados de rangos de escisión y asignaciones a más de un precursor humano.
 v=p[p.Unique.eq('Y')&p.gen.notna()].copy()
 v=v[v.groupby('iso').gen.transform('nunique')==1]
 assert v.groupby('Peptide')[cells].nunique().max().max()==1
 v=v.drop_duplicates('Peptide')
 assert set(G+V+CG+['SST','CCK'])<=set(v.gen)
 assert np.array_equal(v['#Spec'],v[cells].sum(axis=1))
 m=take(0,1);m=m[~m['Protein Accession'].str.contains('#')]
 summary=[]
 for g in sorted(set(G+V+CG+['SST','CCK','NPY','PENK','TAC3','RPH3A','MAPT','NPTXR'])):
  a=p[p.gen.eq(g)]
  b=v[v.gen.eq(g)]
  y=q[q['Gene name'].eq(g)]
  x=b[cells].to_numpy().reshape(len(b),8,2).sum(axis=2)
  rep=(x>0).astype(int).reshape(len(x),2,4).sum(axis=2).max(axis=1)>=3 if len(x)else np.zeros(0,bool)
  zz=q[q['Gene name'].eq(g)].merge(b,left_on=['Peptide','Accession'],right_on=['iso','ac'],suffixes=('_supl','_bruto'))
  match=np.array_equal(zz[[j+'_supl'for j in cells]].values,zz[[j+'_bruto'for j in cells]].values)
  summary.append(dict(gen=g,totales=len(a),seleccionadas=len(b),sinmod=b.sinmod.nunique(),repetidas3=int(rep.sum()),tabla3=len(y),coinciden=len(zz),recuentos=int(match)if len(zz)>0 else np.nan,detectan=(x.sum(axis=0)>0).sum(),minimo=x.sum(axis=0).min(),control=x[:,:4].sum(),ad=x[:,4:].sum()))
 m=pd.DataFrame(summary)
 print(len(v),v.gen.nunique(),v.sinmod.nunique(),flush=True)
 save(m,'r6_gran_pep_mapa')
 print(report(m[m.gen.isin(G+V+CG+['SST','CCK'])],'gen totales seleccionadas sinmod repetidas3 tabla3 coinciden recuentos detectan minimo control ad',2))
 return v,cells
def data(v,cells):
 g=v.gen
 x=v[cells].to_numpy(float).reshape(len(v),8,2)
 meta=[]
 for way in ['suma','tecnica1','tecnica2','dos','alguna','sinmod','tres']:
  score=x.sum(2)
  if way=='tecnica1':score=x[:,:,0]
  elif way=='tecnica2':score=x[:,:,1]
  elif way=='dos':score=(x>0).all(axis=2)*1.
  elif way=='alguna':score=(score>0)*1.
  elif way=='tres':score*=((score>0).reshape(len(x),2,4).sum(2).max(1)>=3)[:,None]
  w=pd.DataFrame(score,index=v.index)
  if way=='sinmod':
   y=w.groupby([g,v.sinmod]).sum().gt(0).groupby(level=0).sum().T
  else:y=w.groupby(g).sum().T
  a=y[G+V+CG+['SST','CCK','PENK','MAPT']]
  d=y.sum(axis=1)
  pos=y.gt(0).sum(axis=1);tot=a.sum(axis=1)
  for tag,val in [('total',d),('genes',pos),('panel',tot),('SCG',a[G].sum(axis=1)),('ves',a[V].sum(axis=1))]:
   meta.append(dict(metodo=way,grupo=tag,control=val.iloc[:4].mean(),ad=val.iloc[4:].mean(),minimo=val.min(),maximo=val.max()))
  for pc in ([.5,.1,1.]if way=='suma'else [.5]):
   z=np.log2((a+pc).div(d,axis=0)*1.e6)
   z['gr']=z[G].mean(axis=1);z['ves']=z[V].mean(axis=1)
   z[BASE]=z.gr-z.ves
   z['otras_ves']=z[CG].mean(axis=1)-z.ves
   z['quita_VGF']=z[G[1:]].mean(axis=1)-z.ves
   z['VGF_SCG']=z.VGF-z[G[1:]].mean(axis=1)
   z['VGF_SCG2']=z.VGF-z.SCG2
   z['VGF_ves']=z.VGF-z.ves
   z['SCG2_ves']=z.SCG2-z.ves
   z['SCG3_ves']=z.SCG3-z.ves
   z['suma']=np.log2((a[G].sum(axis=1)+pc)/(a[V].sum(axis=1)+pc))
   z['SST_ves']=z.SST-z.ves
   yield way,pc,z
 save(meta,'r6_gran_pep_grupos')
def run():
 v,c=ingest();out=[]
 H=np.array([[.25 if i in row else -.25 for i in range(8)]for row in combinations(range(8),4)])
 assert len(H)==70
 for way,pc,z in data(v,c):
  scores=H@z
  b=z.iloc[4:].mean()-z.iloc[:4].mean()
  assert np.allclose(scores.iloc[-1],b)
  vals=z.values
  d=np.vstack([np.delete(vals[4:],i,axis=0).mean(axis=0)-vals[:4].mean(axis=0)for i in range(4)]+[vals[4:].mean(axis=0)-np.delete(vals[:4],i,axis=0).mean(axis=0)for i in range(4)])
  pv=(np.abs(scores)>=np.abs(b.values)-1.e-9).mean(axis=0)
  p=pd.DataFrame(dict(senal=z.columns,b=b.values,cambio=100*np.expm1(b.values*np.log(2)),p=pv.values,metodo=way,pc=pc,omitir_min=d.min(0),omitir_max=d.max(0)))
  p['holm']=holm(p.p)
  out.append(p)
 o=pd.concat(out,ignore_index=True);save(o,'r6_gran_pep')
 print(report(o[o.metodo.eq('suma')&o.pc.eq(.5)&o.senal.isin(['VGF_SCG','VGF_ves','quita_VGF','otras_ves',BASE,'suma','gr','ves','SST','MAPT']+G)],'senal b cambio p omitir_min omitir_max',4))
if __name__=='__main__':run()
