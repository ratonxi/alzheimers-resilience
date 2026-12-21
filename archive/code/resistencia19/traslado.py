from respuesta import *
from vgf_humano import linear,zscore,fields
GR=['CHGA','CHGB','SCG2','SCG3']
GEN=GR+['VGF','SST','TAC1','NRN1','PCSK1','SNAP25','SYT1','STXBP1','SYP']
def aggregate(region):
 out=[]
 cols=GD.set_index('simbolo').loc[GEN,'columna_0'].to_numpy()
 assert len(cols)==len(GEN)
 available=meta.subclase.unique() if region=='MTGsolo' else inter.loc[inter['Brain Region']==region,'Subclass'].unique()
 for typ in CLASSES:
  if typ not in available:continue
  ix,x,n=load(typ,region)
  d=pd.DataFrame(x[:,cols].astype('int64'),index=ix,columns=GEN)
  d['n']=n;d['total']=x.sum(axis=1).astype('int64');d['tipo']=typ
  out.append(d)
 allz=pd.concat(out)
 neu=allz[allz.tipo.isin(INH+EXC)]
 assert not neu.n.isna().any()
 for name,z in [('neuronas',neu),('todas',allz),('Sst',neu[neu.tipo=='Sst'])]:
  g=z.drop(columns='tipo').groupby(level=0).sum()
  g['neuronas']=neu.groupby(level=0).n.sum()
  g['nsst']=neu[neu.tipo=='Sst'].groupby(level=0).n.sum().reindex(g.index,fill_value=0)
  g['inhibidoras']=neu[neu.tipo.isin(INH)].groupby(level=0).n.sum().reindex(g.index,fill_value=0)
  g['fsst']=np.log((g.nsst+.5)/(g.neuronas+1))
  g['finh']=np.log((g.inhibidoras+.5)/(g.neuronas+1))
  g['prof']=np.log((g.total+.5)/(g.n+.5))
  if region!='MTGsolo':
   v=T[region].reindex(g.index)
   # Pueden faltar otras clases en la lista cortical al interpretar hipocampo u otras áreas.
   assert (g.neuronas.fillna(0)<=v.N.fillna(0)).all()
   g['cobertura']=g.neuronas/v.N
  else:g['cobertura']=1
  yield name,g
def analyse(region,name,g):
 valid=g.index.isin(S)&((g.n>=20) if name=='Sst' else (g.neuronas>=1000))
 z=g.loc[valid].copy()
 if len(z)<10:return [],[]
 a=P.loc[z.index].copy()
 b=np.log2(.5+1e6*z[GEN].div(z.total,axis=0))
 X=(b-b.mean())/b.std(ddof=0)
 X['promedio']=(X.VGF+X.SST)/2
 X['trio']=(X.VGF+X.SST+X.TAC1)/3
 X['graninas']=zscore(X[GR].median(axis=1).to_numpy())
 X['sinapsis']=zscore(X[['SNAP25','SYT1','STXBP1','SYP']].median(axis=1).to_numpy())
 co={'original':a[BASE],'calidad':a[BASE+Q].join(z[['prof']]),'composicion':a[BASE].join(z[['fsst','finh']])}
 rows=[];cov=[]
 for k in GEN:
  cov.append([region,name,k,len(z),z.n.sum(),z.n.median(),z.cobertura.mean(),(z[k]>0).sum(),z[k].median(),b[k].std()])
 for ajuste,C in co.items():
  for trait in ['casi','memoria']:
   for signal in ['promedio','VGF','SST','trio','TAC1','graninas','sinapsis']:
    for variant in (['solo'] if signal=='graninas' else ['solo','rel','cond']):
     x=X[signal]-(X.graninas if variant=='rel' else 0.)
     if x.std()<1e-8:continue
     ctrl=C.assign(graninas=X.graninas) if variant=='cond' else C
     if np.isfinite(np.c_[x,a[trait],ctrl]).all(axis=1).sum()<=ctrl.shape[1]+6:continue
     res=linear(zscore(x.to_numpy()),a[trait].to_numpy(),ctrl)
     rows.append([region,name,ajuste,trait,signal,variant,*res])
 return rows,cov
def main():
 output=[];coverage=[]
 for region in ['AnG','MTG','MTGsolo','DFC','STG','ITG','MEC','LEC','HIP','FI','V1C']:
  for name,z in aggregate(region):
   a,b=analyse(region,name,z);output.extend(a);coverage.extend(b)
  print('completo',region,flush=True)
 a=pd.DataFrame(output,columns=['region','poblacion','ajuste','rasgo','senal','forma']+fields)
 cov=pd.DataFrame(coverage,columns='region poblacion gen n nucleos mediana proporcion disponibles lecturas std'.split())
 a['q']=bh(a.p_hc3)
 w=a.region.isin(['AnG','MTG'])&(a.poblacion=='neuronas')&(a.ajuste=='original')&(a.rasgo=='casi')&(a.senal=='promedio')&(a.forma=='cond')
 assert w.sum()==2
 a.loc[w,'p_dos']=np.minimum(2*a.loc[w,'p_hc3'],1.)
 save(a,'traslado');save(cov,'traslado_cobertura')
 print(a.query("poblacion=='neuronas' and ajuste=='original' and rasgo=='casi' and senal=='promedio' and forma=='cond'").round(5).to_string(index=False),flush=True)
 print('q < .05',int((a.q<.05).sum()),'total',len(a),flush=True)
if __name__=='__main__':main()
