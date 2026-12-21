from nrn_efecto import *
from puente_placas import tp,plprep,dofit,cv_all,geneview,gene_syn,syn_design
from arn_firma import mouse29,initial,many,recover
from elmkvist import extract as extract_elm
from itertools import combinations
def weights0(x):
 names=x.columns
 assert names.is_unique
 w=matrixw(names,perm=True)
 # Keep the original intersection and restrict to the measured genes, with the original scale per direction.
 c=tab('nrn_pesos').set_index('gen').principal
 z=c.loc[c.index.intersection(names)]
 z=z[z.ne(0)]
 if (z>0).sum()>10 and (z<0).sum()>10:
  z=z.where(z<0,z/z[z>0].sum()).where(z>0,z/-z[z<0].sum())
  assert abs(z.sum())<1.e-10
  w['fijo']=z.reindex(w.index,fill_value=0)
  assert abs(w.fijo.sum())<1.e-10
 return w
def signs(w):return {k:dict(n1prot=(w[k]>0).sum(),n0prot=(w[k]<0).sum()) for k in w}
def transfer():
 p=[];s=[];e=[];rna=[]
 for year in [2026,2025,2022]:
  d,x,y=plprep(year,'placas')
  u=x-y
  w=weights0(u);sv=signs(w)
  n=project(u,w)
  for key in ['todos']+sorted(set(d.dx)):
   j=n if key=='todos' else n.loc[d.dx.eq(key)]
   for col in j:
    p.append(dict(serie=year,grupo=key,senal=col,**sv[col],**tp(j[col].values)))
 print('placas',len(p),flush=True)
 a=pd.DataFrame(p);a['q']=bh(a.p.fillna(1))
 save(a,'nrn_placas')
 code,b0=syn_design()
 for nb in [3,5]:
  x,m=gene_syn(code,nb);z=geneview(x,m)
  w=weights0(z);sv=signs(w)
  scores=project(z,w)
  y,_,_=cv_all(z)
  b0=b0.assign(pre=y.marcador_pre,post=y.marcador_post if 'marcador_post' in y else np.nan)
  for key in ['alta','baja','total','int']:
   cond=b0.alta.eq(1) if key=='alta' else b0.alta.eq(0) if key=='baja' else b0.alta.notna()
   b=b0.loc[cond]
   adj0=['libre','alta'] if key=='int' else ['alta'] if key=='total' else []
   adj=['edad','mujer','educ','pmi','lesion']
   for how,cf0 in [('basico',adj),('pre',adj+['pre']),('mas',adj+['pre','post']),('lesiones',adj+['lewy','tdp','macro','micro'])]:
    for k in (['int'] if key=='int' else ['libre','cog']):
     for r in dofit(b,scores,sv,adj0+cf0,k):s.append(dict(tabla=nb,grupo=key,modelo=how,variable=k,**r))
  print('giro',nb,len(s),flush=True)
 t=pd.DataFrame(s);t['q']=bh(t.p.fillna(1));save(t,'nrn_angular')
 for k in [2,3,5,6]:
  x,m,gen=extract_elm(k,'gen')
  w=weights0(x.T);sv=signs(w)
  v=project(x.T,w)
  assert len(m)==len(v)
  b=m.sum();n=len(m)
  val=v.to_numpy()
  mask=combinations(range(n),b)
  ids=np.array(list(mask),dtype=int)
  H=np.full((len(ids),n),-1/(n-b));H[np.arange(len(ids))[:,None],ids]=1/b
  test=stats.ttest_ind(val[m],val[~m],axis=0,equal_var=False)
  diff=val[m].mean(0)-val[~m].mean(0)
  null=H@val
  pp=(np.abs(null)>=np.abs(diff)-1.e-9).mean(0)
  for i,key in enumerate(v):e.append(dict(tabla=k,n=n,senal=key,b=diff[i],p=test.pvalue[i],p_perm=pp[i],**sv[key]))
 f=pd.DataFrame(e);f['q']=bh(f.p_perm)
 save(f,'nrn_elm')
 mx,cm,f0=mouse29(F,recover(C/'arn29'))
 for origin,nm in [('humano','estandar'),('humano','cuantiles'),('humano','solo_at'),('raton','dentro'),('raton','hom'),('raton','sin')]:
  if origin=='humano':r,g=initial(R,F,nm)
  else:r,g=mx[nm],cm
  w=weights0(r.T)
  uu=project(r.T,w)
  row=many(uu.T,g,nm,origin)
  row['nprot']=row.senal.map((w!=0).sum())
  rna.append(row)
 b=pd.concat(rna,ignore_index=True);b['q_total']=bh(b.perm)
 save(b,'nrn_arn')
 print(report(a[a.senal.eq('principal')&a.grupo.eq('todos')],'serie grupo n n1prot n0prot positivos b cambio p p_signo',5))
 print(report(t[t.senal.eq('principal')&t.variable.eq('libre')&t.tabla.eq(3)&t.modelo.isin(['basico','mas'])],'tabla grupo modelo n r b cambio p q',5))
 print(report(f[f.senal.eq('principal')],'tabla n b p p_perm q',5))
 print(report(b[b.senal.eq('principal')],'origen escala senal b p perm q_total',5))
if __name__=='__main__':transfer()
