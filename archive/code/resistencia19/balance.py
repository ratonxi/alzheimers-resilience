from clinica_chicago import *
from vgf_lotes import trainz,ind,logreg
GR=['CHGA','CHGB','SCG2','SCG3']
SY=['SYT1','SYP','SNAP25','STXBP1','SYN1','SYN2']
def raw_panel(X,g,F):
 raw=sheet(13).iloc[10:]
 a={k:X.loc[:,g==k].to_numpy(float) for k in set(F.columns)|set(SY)}
 a['SST14']=X.loc[:,(g=='SST')&(raw.F.str.len()==14)].to_numpy(float)
 a['NAPP19']=X.loc[:,(g=='VGF')&(raw.F.str.len()==19)&raw.F.str.startswith('NAPP')].to_numpy(float)
 return a
def fluid():
 df=csf();s=sheet(10)
 hdr=s.columns[s.iloc[0].str.len()>0][1:]
 u=book(1);u.columns=u.iloc[0];u=u.iloc[1:].set_index('SubjectID')
 keep=s.loc[0,hdr].reset_index().set_index(0).loc[u.index]['index'].tolist()
 g=s[s.index>=8].copy()
 a={k:g.loc[g.B.eq('GN_'+k),keep].apply(pd.to_numeric,errors='coerce').dropna().to_numpy(float).T for k in GR+['SCG5','VGF']}
 a['NAPP19']=g.loc[g.B.eq('GN_VGF')&g.G.str.startswith('NAPP')&(g.G.str.len()==19),keep].to_numpy(float).T
 for k in GR+['VGF']:
  assert np.allclose(ind(a[k],np.arange(len(df))),df[k])
 return df,a
def balances(p,train):
 r={k:ind(a,train) for k,a in p.items() if k in set(GR+SY+['NAPP19','SST14','VGF','SCG5','TAC1'])}
 r['graninas']=ind(np.column_stack([r[k] for k in GR]),train)
 if 'SST14' in r:
  r['promedio']=(r['VGF']+r['SST14'])/2.
  r['sinapsis']=ind(np.column_stack([r[k] for k in SY]),train)
 for k in ['VGF','NAPP19','SST14','promedio','TAC1']:
  if k not in r:continue
  r[k+'_rel']=r[k]-r['graninas']
  if k in ['VGF','promedio']:
   for j in GR:
    r[k+'_sin_'+j]=r[k]-ind(np.column_stack([r[s] for s in GR if s!=j]),train)
 return {k:trainz(x,train) for k,x in r.items()}
def extra(df,A):
 n=len(df);out={}
 def gran(a):return np.median(np.column_stack([a[t] for t in GR]),axis=1)
 for lbl in ['original','rango','lote']:
  v={}
  for k in GR+['VGF','SST14','NAPP19']:
   if k not in A:continue
   x=A[k]
   if lbl=='original':v[k]=np.median(x,axis=1)
   if lbl=='rango':v[k]=stats.rankdata(np.median(stats.rankdata(x,axis=0),axis=1))
   if lbl=='lote':
    q=x.copy()
    for b in df.lote.unique():
     w=df.lote.to_numpy()==b;q[w]-=np.median(x[w],axis=0)
    v[k]=ind(q,np.arange(n))
  if 'SST14' in A:v['promedio']=(v['VGF']+v['SST14'])/2.
  for k in ['VGF','SST14','promedio','NAPP19']:
   if k in v:out[k+'_rel_'+lbl]=zscore(v[k]-gran(v))
 return out
def test_brain(t,F,X,g):
 A=raw_panel(X,g,F)
 r=balances(A,np.arange(len(t)));r.update(extra(t,A))
 for k in ['VGF','SST14','promedio','sinapsis','graninas','NAPP19']:assert np.allclose(r[k],t[k])
 # Restar por separado el nivel de los otros péptidos. Se excluyen todos los componentes del contraste.
 idx=~g.isin(GR+['SST','VGF'])
 level=index(X.loc[:,idx])
 outputs=[];other=[];block=[]
 for ss,d in systems(t):
  for key,sub,c in configs(d):
   if key not in ['original','otras','sinapsis']:continue
   q=[(key,c)]
   if key=='original':q.append(('nivel',c.assign(carga=level[sub.index])))
   if key=='otras':q.append(('otras_sinapsis',c.assign(sinapsis=sub.sinapsis)))
   for adj,Z in q:
    y=sub.cogn_global_lv
    for k,x in r.items():
     if k in SY or (adj=='sinapsis' or adj=='otras_sinapsis') and k=='sinapsis':continue
     if adj!='original' and k not in ['VGF_rel','SST14_rel','NAPP19_rel','promedio_rel','graninas','promedio']:continue
     outputs.append([ss,adj,k,*linear(x[sub.index],y,Z)])
    for k,x in [('promedio','graninas'),('graninas','promedio')]:
     outputs.append([ss,adj+'_mutuo',k,*linear(sub[k],y,Z.assign(segundo=sub[x]))])
   if key!='original':continue
   for denom in ['promedio_rel','VGF_rel','SST14_rel','NAPP19_rel']:
    for col in ['lote','esMAP']:
     a=sub[col]
     groups=a.unique()
     for j,v in enumerate(sorted(groups)):
      use=(a!=v) if col=='lote' else (a==v)
      blk=sub.loc[use]
      x=r[denom][blk.index]
      y=blk.cogn_global_lv;z=c.loc[use]
      if len(z)-np.linalg.matrix_rank(design(z))<6:continue
      block.append([ss,denom,col,j,*linear(x,y,z)])
   wide=F.assign(SST14=t.SST14)
   for k in wide:
    if k in GR:continue
    for lab,x in [('rel',zscore(wide[k].to_numpy()-t.graninas.to_numpy())),('cond',wide[k].to_numpy())]:
     Z=c if lab=='rel' else c.assign(graninas=sub.graninas)
     other.append([ss,k,lab,*linear(x[sub.index],sub.cogn_global_lv,Z)])
 a=pd.DataFrame(outputs,columns=['muestra','ajuste','senal']+fields);a['q']=bh(a.p_hc3)
 b=pd.DataFrame(other,columns=['muestra','senal','forma']+fields)
 b['q']=b.groupby(['muestra','forma']).p_hc3.transform(bh)
 b['q_todas']=bh(b.p_hc3);b['puesto']=b.groupby(['muestra','forma']).p_hc3.rank()
 w=pd.DataFrame(block,columns=['muestra','senal','division','i']+fields)
 save(a,'balance_tejido');save(b,'balance_ranking');save(w,'balance_influencia')
 print(a.query("muestra in ['todos','alta'] and ((ajuste=='original' and senal in ['VGF_rel','NAPP19_rel','SST14_rel','promedio_rel','graninas']) or (senal=='promedio_rel' and ajuste!='original'))")[['muestra','ajuste','senal','n','beta','li','ls','r','p_hc3','q']].round(5).to_string(index=False),flush=True)
 print(b.query("senal in ['SST14','VGF'] and forma=='rel'")[['muestra','senal','r','p_hc3','q','puesto']].round(5).to_string(index=False),flush=True)
def test_fluid():
 f,A=fluid();x=balances(A,np.arange(len(f)));x.update(extra(f,A))
 out=[]
 for label,w in [('positivo',f.grupo.isin(['AD-Resilient','AD_DEM'])),('con_MCI',f.grupo.isin(['AD-Resilient','AD_MCI'])),('MCI_DEM',f.grupo.isin(['AD_MCI','AD_DEM']))]:
  for key,extra0 in [('base',[]),('lesiones',['ab','ptau'])]:
   s=f[w].dropna(subset=extra0);adj=covars(s,extra0)
   y=(s.grupo==('AD_MCI' if label=='MCI_DEM' else 'AD-Resilient')).astype(float)
   for k,v in x.items():
    out.append([label,key,k,*linear(y,v[s.index],adj)])
   for k in ['VGF','NAPP19']:out.append([label,key+'_cond',k,*linear(y,x[k][s.index],adj.assign(graninas=x['graninas'][s.index]))])
 a=pd.DataFrame(out,columns=['muestra','ajuste','senal']+fields);a['q']=bh(a.p_hc3)
 save(a,'balance_liquido')
 print(a.query("muestra=='positivo' and senal in ['VGF','graninas','NAPP19','NAPP19_rel','VGF_rel']")[['ajuste','senal','n','beta','li','ls','p_hc3','q']].round(5).to_string(index=False),flush=True)
if __name__=='__main__':
 t,F,X,g=clinical()
 test_brain(t,F,X,g);test_fluid()
