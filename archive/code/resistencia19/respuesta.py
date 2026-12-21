from estadistica import *
from programas import *
import warnings
GD=read(I/'genes.tsv');gg=GD.simbolo.to_numpy();ix=GD.set_index('simbolo').columna_0
meta=read(D.parent/'neuronas17/matrices/cobertura.tsv');inter=read(I/'expresion_panel.tsv.gz',usecols=['id','Brain Region','Subclass','nucleos','suma_X','matriz','fila_npz_0'])
am=read(D.parent/'neuronas17/auditoria/control_donantes.tsv').set_index('id')
PANEL['tiempo_160']=' '.join(read(OTH/'origen_genes_tiempo.tsv').query('interseccion==True').simbolo.to_list())
ad=read(R/'particiones.tsv').set_index('id')
def load(typ,location='MTGsolo'):
 if location=='MTGsolo':
  h=meta[meta.subclase==typ].set_index('id')
  X=np.load(D.parent/'neuronas17/matrices'/(h.archivo.iloc[0]+'.npz'))['X']
  assert (X.sum(axis=1)==h.UMI.values).all()
  return h.index,X,h.nuc
 p=inter[(inter.Subclass==typ)&(inter['Brain Region']==location)].set_index('id')
 X=np.load(I/'matrices'/p.matriz.iloc[0])['X'][p.fila_npz_0.to_numpy(dtype=int)]
 assert (X.sum(axis=1)==p.suma_X.values).all()
 return p.index,X,p.nucleos
def programs():
 defs=[];res=[]
 for name,w in PANEL.items():
  g=w.split()
  d=GD[GD.simbolo.isin(g)]
  defs.append([name,len(g),len(d),','.join(d.simbolo),','.join(set(g)-set(d.simbolo))])
 save(pd.DataFrame(defs,columns=['programa','buscados','medidos','genes','faltan']),'programas')
 for location in ('MTGsolo','MTG','DFC','MEC','STG','ITG','HIP','AnG','V1C','LEC','FI'):
  for typ in PRIMARY:
   if location!='MTGsolo' and not ((inter.Subclass==typ)&(inter['Brain Region']==location)).any():continue
   idd,X,n=load(typ,location);lib=X.sum(1)
   for name,g in PANEL.items():
    jj=GD.index[GD.simbolo.isin(g.split())];s=X[:,jj].sum(axis=1)
    w=pd.DataFrame({'id':idd,'region':location,'tipo':typ,'programa':name,'fijado':name in PRIMARY[typ],'n':n.to_numpy(),'total':lib,'suma':s,'activos':(X[:,jj]>0).sum(axis=1),'valor':np.log2(.5+1e6*s/lib),'por_gen':np.log2(.5+1e6*X[:,jj]/lib[:,None]).mean(axis=1)})
    res.append(w)
  print('leido',location)
 r=pd.concat(res,ignore_index=True);r.to_parquet(DATA/'programas.parquet',index=False)
 return r
def ctrl(t):
 return t[t.fijado|t.programa.isin(['actividad','estres','controles','tiempo_160'])]
def correct(x):
 return np.maximum(bh(x.p_union),0)
def examine(d,variants):
 allr=[]
 for name,location,central,idx,cov,form in variants:
  dat=ctrl(d[d.region==location])
  cv=P.loc[idx,cov].copy()
  for (typ,prog),g in dat.groupby(['tipo','programa'],observed=True):
   q=g.set_index('id')
   jj=idx.intersection(q.index[q.n>=10]).intersection(central.dropna().index)
   if len(jj)<len(cov)+7:continue
   v=q.loc[jj,form];num=q.loc[jj,'suma']
   pos=num.ge(10).mean()
   x=-central.loc[jj]
   c=cv.loc[jj].copy()
   if name=='rendimiento':
    c['umi']=np.log(q.loc[jj,'total']/q.loc[jj,'n'])
   if name=='composicion':
    cl=meta[meta.subclase==typ].archivo.iloc[0]
    w=read(D.parent/'neuronas17/matrices'/(cl+'_tipos.tsv')).set_index('id').loc[jj]
    w=np.sqrt((w+.5).div(w.sum(axis=1)+.5*w.shape[1],axis=0))
    u,s,_=np.linalg.svd(w.values-w.values.mean(0),full_matrices=False)
    for k in range(min(2,len(s)-1)):c['mix'+str(k)]=u[:,k]*s[k]
   y=P.loc[jj,'casi']
   _,r1,p1,l1,h1,b1=pr(x,v,c,True)
   _,r2,p2,l2,h2,b2=pr(v,y,np.c_[c,x],True)
   p1=p1/2 if r1>=0 else 1-p1/2
   p2=p2/2 if r2>=0 else 1-p2/2
   allr.append((name,typ,prog,prog in PRIMARY[typ],len(jj),pos,r1,l1,h1,p1,r2,l2,h2,p2,np.maximum(p1,p2),pr(v,y,c)))
 z=pd.DataFrame(allr,columns=['variante','tipo','programa','fijado','n','cobertura','r_escasez','lo1','hi1','p1','r_cognicion','lo2','hi2','p2','p_union','r_sin_abundancia'])
 z['q']=z.groupby(['variante','fijado']).p_union.transform(bh)
 return z
def variations():
 x=odds(mtg);st=read(R/'densidad_media.tsv').set_index('id')
 for key,expr,c,idx,frm in [
  ('principal',x,BASE,ids,'valor'),('por_gen',x,BASE,ids,'por_gen'),('calidad',x,BASE+Q,ids,'valor'),
  ('composicion',x,BASE,ids,'valor'),('rendimiento',x,BASE,ids,'valor'),('lesiones',x,BASE+CO,ids,'valor'),('tau_local',x,BASE+['tau_MTG','ab_MTG'],ids,'valor'),
  ('sin_graves',x,BASE,ids.intersection(am.index[am.grave==0]),'valor'),('solo_31',odds(totals(L[(L['Brain Region']=='MTG')&(L.method=='10Xv3.1')])),BASE,ids,'valor'),
  ('ATAC',read(R/'valores_ATAC.tsv').set_index('id').Sst,BASE,ids,'valor'),('GABA',odds(mtg,'Sst','I'),BASE,ids,'valor'),
  ('frente_glu',np.log((mtg.Sst+.5)/(mtg.E+.5)),BASE,ids,'valor')]:
  yield (key,'MTGsolo',expr,idx,c,frm)
 for reg,v in T.items():
  yield (reg,reg,odds(v),S.intersection(v.index[v.N>=1000]),BASE,'valor')
def main():
 d=programs() if not (DATA/'programas.parquet').exists() else pd.read_parquet(DATA/'programas.parquet')
 t=examine(d,list(variations()))
 save(t,'compensacion')
 z=t[t.variante=='principal'].sort_values('p_union')
 print(z[z.fijado].head(9)[['tipo','programa','n','cobertura','r_escasez','r_cognicion','p_union','q']].round(4).to_string(index=False))
 print('prog',z.fijado.sum(),'ambas',len(z[z.fijado&(z.r_escasez>0)&(z.r_cognicion>0)]),'baja cobertura',z[z.fijado&(z.cobertura<.5)].programa.to_list())
 print('controles',z[~z.fijado].head(4)[['tipo','programa','r_escasez','r_cognicion','p_union','q']].round(4).to_string(index=False))
if __name__=='__main__':main()
