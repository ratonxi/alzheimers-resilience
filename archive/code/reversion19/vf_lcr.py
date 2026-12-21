from vf_pep_persona import *
from vf_comprobar import alltests
def loadcs(src):
 def read(f,k):
  return pd.DataFrame(CalamineWorkbook.from_path(str(src/f)).get_sheet_by_index(k).to_python())
 g,t=read(Q3,0),read(Q12,1)
 assert g.iloc[0].to_list()==['SubjectID','Age','Gender','reclass','ABRatio','pTau(181)','tTau']
 h=g.iloc[1:].copy()
 assert h[0].is_unique
 a=t.loc[0,t.loc[0].isin(h[0])]
 assert len(a)==len(h)==165 and a.is_unique and t.shape[0]==191
 cols=pd.Series(a.index,index=a.values).loc[h[0]].values
 assert np.array_equal(t.loc[3,cols].to_numpy(float),h[1].to_numpy(float))and np.array_equal(t.loc[4,cols].values,h[2].values)
 m=h.iloc[:,1:].reset_index(drop=True)
 m.columns=['edad','sexo','corregida','ab','ptau','ttau']
 for k in ['edad','ab','ptau','ttau']:m[k]=pd.to_numeric(m[k],errors='coerce')
 m['mujer']=m.sexo.eq('f').astype(float)
 m['lote']=t.loc[1,cols].values;m['previa']=t.loc[2,cols].values
 assert m.lote.nunique()==13 and m.corregida.ne(m.previa).sum()==7
 x=t.loc[8:,cols].T.reset_index(drop=True).apply(pd.to_numeric,errors='coerce')
 gn=t.loc[8:,1].str.removeprefix('GN_')
 assert set(gn)=={'VGF','CHGA','CHGB','SCG2','SCG3','SCG5'}
 return m,x,gn
def csfpos(y,q):
 p=y.loc[:,y.notna().mean(axis=0).ge(q)].T
 if len(p)<1:raise Exception('Error de completitud')
 return p
def agg(x,gn,sc):
 y=csfpos(x,.8 if '80'in sc else 1.)
 v=y.groupby(gn)
 z=v.median().T if 'mediana'in sc else v.mean().T
 assert z.notna().all().all()
 z['SCG']=(z.SCG2+z.SCG3)*.5
 for k in ['SCG','CHGB','CHGA','SCG2','SCG3','SCG5']:z['VGF_'+k]=z.VGF-z[k]
 return z
def evaluate(m,x,which='corregida'):
 out=[]
 for a,b in [('AD-Resilient','AD_DEM'),('AD-Resilient','AD_MCI'),('AD-Resilient','HC'),('AD_MCI','AD_DEM'),('HC','AD_DEM')]:
  for label,extra in [('base',[]),('lesiones',['ab','ptau'])]:
   s=m.loc[m[which].isin([a,b])].dropna(subset=extra).copy()
   ss=s.groupby('lote')[which].transform('nunique')>1
   for mode in ['todos','ambos']:
    u=s.loc[ss] if mode=='ambos' else s
    # Los lotes con un solo analizado se excluyen antes de HC3. Su peso en la diferencia es 0.
    z=u.loc[u.groupby('lote')[which].transform('size').gt(1)]
    cc=pd.concat([z[['mujer','edad']+extra],pd.get_dummies(z.lote,drop_first=True,dtype=float)],axis=1)
    if len(z)<=len(cc.columns)+6:continue
    A=np.c_[np.ones(len(z)),ze(cc)]
    X=z[which].eq(a).to_numpy(float);Y=x.loc[z.index].to_numpy(dtype=float)
    b0=rowstat(Y,*solve(X,A,Y))
    out.append(b0.assign(panel=x.columns,term=a+'_'+b,ajuste=label,clasificacion=which,lotes=mode,n1=X.sum(),partida=len(s),en_lotes_mixtos=int(ss.sum())))
 return pd.concat(out,ignore_index=True)
def run_csf(src,out):
 m,x,g=loadcs(src)
 pp=[]
 for sc in ['media','mediana','media80','mediana80']:
  y=agg(x,g,sc)
  for cl in ['corregida','previa']:
   pp.append(evaluate(m,y,cl).assign(escala=sc))
 tab=pd.concat(pp,ignore_index=True)
 md=tab.eval("clasificacion=='corregida'&lotes=='todos'&escala=='media'&ajuste=='base'",engine='python')
 tab.loc[md,'holm65']=holm(tab.loc[md,'p'])
 tab['bh_todo']=bh(tab.p)
 assert md.sum()==65
 save0(tab,out,'pep_lcr')
 cov=pd.DataFrame({'todas':g.value_counts(),'completas':g[x.notna().all(axis=0)].value_counts(),'umbral80':g[x.notna().mean(axis=0).ge(.8)].value_counts()})
 save0(cov.rename_axis('gen').reset_index(),out,'pep_lcr_medidas')
 save0(pd.crosstab(m.corregida,m.previa).reset_index(),out,'pep_lcr_grupos')
 return tab.loc[md]
if __name__=='__main__':
 t=run_csf(Path('../resistencia19/literatura'),Path('res'))
 print(t[t.panel.isin(['VGF','VGF_SCG','VGF_CHGB'])][['term','panel','n','n1','partida','en_lotes_mixtos','b','li','ls','p','holm65']].round(5).to_string(index=False))
