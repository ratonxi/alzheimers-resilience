from ovillos_proteina import *
MODF=['Original','Neuronal','Astrocytic','Combined']
FIXF=['congelado','fijado']
@lru_cache(None)
def weiner():
 w=CalamineWorkbook.from_path(str(public('weiner_2026.xlsx',SRCSPR)))
 tabs=[]
 for ff,j,h0 in zip(FIXF,[8,9],[1,5]):
  v=w.get_sheet_by_index(j).to_python()
  cmp=w.get_sheet_by_index(h0).to_python()
  t=pd.DataFrame(v[3:],columns=v[2])
  pure=pd.DataFrame(cmp[3:],columns=cmp[2])
  assert len(t)==len(pure)
  assert t.Accession.is_unique and pure.Accession.is_unique
  check=t.merge(pure,on='Accession')
  assert len(check)==len(t)
  for a,b in [('logFC','Original log2FC'),('P.Value','Original P value')]:
   d=pd.to_numeric(check[a],errors='coerce')-pd.to_numeric(check[b],errors='coerce')
   assert d.abs().max()<.003 and set(check.loc[d.abs()>=1.e-4,'Gene.Symbol'])==({'QPCT'} if ff=='fijado' else set()),(ff,a,d.abs().max())
  gn=t['Gene symbol(s)'].astype(str)
  keep=gn.str.fullmatch('[A-Za-z0-9._-]+')&(~gn.duplicated(keep=False))
  for mod in MODF:
   use=[mod+' '+k for k in ['log2FC','CI lower','CI upper','P value','FDR']]
   d=t.loc[keep,['n control','n tangle']+use].apply(pd.to_numeric,errors='coerce').assign(gen=gn.loc[keep])
   d.columns=['n_ref','n_at','b','li','ls','p','q','gen']
   assert (d.li.dropna()<=d.b.reindex(d.li.dropna().index)).all()
   d['tejido']=ff;d['modelo']=mod
   tabs.append(d)
 return pd.concat(tabs,ignore_index=True)
def swide():
 t=weiner()
 return {(f,m):u.set_index('gen').b.dropna() for (f,m),u in t.groupby(['tejido','modelo'])}
def refs():
 h=swide()
 return {a+'_'+m:h[a,m] for a in FIXF for m in ['Original','Combined']}
def co(x,y):
 d=pd.concat([x,y],axis=1).dropna()
 a,b=d.iloc[:,0],d.iloc[:,1]
 return dict(genes=len(d),r=a.corr(b),rho=stats.spearmanr(a,b).statistic,iguales=(a*b>0).sum(),coseno=a@b/np.linalg.norm(a)/np.linalg.norm(b))
def pairedRNA():
 bx=next(soma_views())[1];ec=next(ent_views())[1]
 db=sigsets()
 return {'BA9':delta(bx[db['BA9'].index]),'EC':delta(ec[db['EC'].index])}
def projections(w):
 s=sigsets()
 hs=part0()[0]
 x,y=hs['AD'];mat=(x-y).dropna(axis=1)
 genes=mat.columns
 for a in w.values():genes=genes.intersection(a.index)
 vecs=pairedRNA();al=[];links=[]
 for m in MODF:
  for f in FIXF:
   coef=w[f,m]
   for tag,vals in s.items():
    for how in ['comunes','maximo']:
     cc=coef.reindex(genes) if how=='comunes' else coef
     links.append(dict(tejido=f,modelo=m,tipo=how,firma=tag,**co(cc,vals)))
   for z in [s0 for s0 in FIXF if s0!=f]:
    links.append(dict(tejido=f,modelo=m,tipo='maximo',firma=z,**co(w[z,m],coef)))
   for r,mx in list(vecs.items())+[('AD',mat)]:
    for how in ['comunes','maximo']:
     mx0=mx[mx.columns.intersection(genes)] if how=='comunes' else mx
     v,info=proj(mx0,coef)
     al.append(dict(tejido=f,modelo=m,tipo=how,firma=r,**info,**scalar(v)))
 for tag,vals in s.items():
  for how in ['comunes','maximo']:
   cc=mat[genes] if how=='comunes' else mat
   v,info=proj(cc,vals)
   al.append(dict(tejido='hipocampo',modelo='propio',tipo=how,firma=tag,**info,**scalar(v)))
   links.append(dict(tejido='hipocampo',modelo='propio',tipo=how,firma=tag,**co(cc.mean(),vals)))
 a,b=pd.DataFrame(al),pd.DataFrame(links)
 a['holm_todo']=holm(a.p);a['q_expl']=bh(a.p)
 return a,b
def run():
 t=weiner()
 head=t[(t.modelo=='Original')&t.gen.isin(['PRKCG','MAP1B'])].copy()
 assert len(head)==4
 head['holm4']=holm(head.p)
 save(head,'hipo_tejido4');save(t,'hipo_fijacion')
 p,z=projections(swide())
 save(p,'hipo_proyeccion');save(z,'hipo_coef')
 print(report(head,'tejido gen b li ls p holm4'))
 print(report(z[(z.firma.isin(['soma','BA9','EC','L5']))&(z.modelo.isin(['Original','Combined','propio']))&(z.tipo=='comunes')],'tejido modelo firma genes r rho',4))
 print(report(p[p.firma.isin(['BA9','EC','AD'])&p.modelo.isin(['Original','Combined'])&(p.tipo=='maximo')],'tejido modelo firma n positivos genes r p q_expl',4))
if __name__=='__main__':run()
