from respuesta import *
from vgf_humano import linear,zscore,fields
def populations(reg):
 genes=['VGF','NPTX2'];cols=GD.set_index('simbolo').loc[genes,'columna_0'].to_numpy()
 assert len(cols)==2
 rr=[]
 for typ in INH+EXC:
  if not ((inter.Subclass==typ)&(inter['Brain Region']==reg)).any():continue
  ix,X,n=load(typ,reg)
  v=pd.DataFrame(X[:,cols].astype('int64'),index=ix,columns=genes)
  v['total']=X.sum(axis=1).astype('int64');v['n']=n;v['tipo']=typ
  rr.append(v)
  yield typ,v
 u=pd.concat(rr)
 for nm,include in [('neuronas',INH+EXC),('inhibidoras',INH),('excitadoras',EXC)]:
  yield nm,u[u.tipo.isin(include)].drop(columns='tipo').groupby(level=0).sum()
def test(reg,name,v):
 limit=1000 if name=='neuronas' else 20
 w=v[v.n>=limit];out=[]
 for pop,g in [('atlas',w),('ACT',w[w.index.isin(S)])]:
  if len(g)<15:continue
  x=np.log2(.5+1e6*g[['NPTX2','VGF']].div(g.total,axis=0))
  minimum=min((g.VGF>0).mean(),(g.NPTX2>0).mean())
  if minimum<.5:continue
  x=(x-x.mean())/x.std(ddof=0)
  x['promedio']=.5*(x.VGF+x.NPTX2)
  p=P.loc[g.index]
  for mode in ['base','calidad']:
   c=p[BASE].copy()
   if mode=='calidad':
    c=p[BASE+Q].copy();c['log_umi']=np.log(g.total/g.n)
   if len(g)<=len(c.columns)+7:continue
   cases=[('VGF','NPTX2',x.VGF)]
   if pop=='ACT':cases.extend([(target,signal,p[target]) for target in ['casi','memoria'] for signal in ['VGF','NPTX2','promedio']])
   for target,signal,y in cases:
    if np.isfinite(np.c_[y,x[signal],c]).all(axis=1).sum()<=len(c.columns)+7:continue
    values=linear(zscore(x[signal].to_numpy()),y,c)
    out.append([reg,name,pop,mode,target,signal,minimum,g.n.sum(),*values])
 return out
if __name__=='__main__':
 results=[]
 for reg in ['MTG','DFC','AnG','MEC','LEC','HIP','FI','V1C','ITG','STG']:
  for k,v in populations(reg):results.extend(test(reg,k,v))
  print(reg,len(results),flush=True)
 a=pd.DataFrame(results,columns='region tipo muestra ajuste resultado senal presencia_minima nucleos'.split()+fields)
 a['q']=bh(a.p_hc3);a['q_por_respuesta']=a.groupby(['muestra','resultado']).p_hc3.transform(bh)
 save(a,'pareja_seattle')
 print(a.query("tipo=='neuronas' and region in ['AnG','MTG'] and ajuste=='base' and ((resultado=='VGF' and muestra=='atlas') or resultado=='casi')")[['region','resultado','senal','n','r','p_hc3','q']].round(5).to_string(index=False),flush=True)
 print(a[a.q<.05].groupby('resultado').size().to_dict(),flush=True)
