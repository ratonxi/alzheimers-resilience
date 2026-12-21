from estadistica import *
from identidad import rare,build,raw
from extraer import getx
from programas import *
vul='Sst_23 Sst_2 Sst_25 Sst_20 Sst_19 Sst_3 Sst_11 Sst_22'.split()
def split_groups(x):
 x['supertipo']=np.where(x.truth==0,x.sup.astype(str),'otra')
 x['bloque']=np.where(x.supertipo.isin(vul),'vulnerable',np.where(x.supertipo=='otra','otra','resto'))
 x['prof']=np.searchsorted([5000,7000,10000,15000,20000,30000,50000],x.n).astype(str)
 x['mixto']=x.supertipo+'_'+x.prof
 x['dos']=x.TT.astype(int).astype(str)+'_'+x.prog.astype(int).astype(str)
 return x
def one(g,z,sel,co,nboot=3999):
 # Descomponer el cambio de la media. Se recalcula la referencia global al remuestrear a los donantes.
 st=g.groupby(['id',z],observed=True).u.agg(['sum','size'])
 num=st['sum'].unstack(fill_value=0).loc[sel].to_numpy();den=st['size'].unstack(fill_value=0).loc[sel].to_numpy()
 mix=den/den.sum(axis=1)[:,None]
 actual=num.sum(axis=1)/den.sum(axis=1)
 tau=P.loc[sel,'tau_MTG'].rank(pct=True)
 X=np.c_[np.ones(len(sel)),tau,P.loc[sel,co]]
 n=len(X);rng=np.random.default_rng(1287)
 ix=np.vstack([np.arange(n)[None,:],rng.integers(n,size=(nboot,n))])
 reps=np.zeros((len(ix),n));np.add.at(reps,(np.arange(len(ix))[:,None],ix),1)
 val=reps@num/np.maximum(reps@den,1)
 base=val@mix.T
 obs=np.linalg.pinv(X[ix])[:,1,:]*50
 total=(obs*actual[ix]).sum(axis=1);expected=(obs*np.take_along_axis(base,ix,axis=1)).sum(axis=1)
 arr=np.stack([total,expected,total-expected],axis=1)
 return arr[0],np.quantile(arr[1:],[.025,.975],axis=0),den.shape[1],actual.mean()
def core(t):
 r=t[(t.n>=4000)&~t.multi].copy();r=split_groups(r)
 out=[];types=[];program=[]
 for label,valid in [('modelo',r.accept&(r.pred==0)),('atlas',r.truth==0),('acuerdo',r.accept&(r.pred==0)&(r.truth==0))]:
  g=r[valid].copy()
  for nm,co in [('tau',AGE),('calidad',AGE+Q),('copatologia',AGE+CO)]:
   gg='RNA_pred' if label!='atlas' else 'RNA_atlas'
   a=read(R/'partes_valores_ARN.tsv');s=a[(a.grupo==gg)&(a.tipo=='Sst')].set_index('id')
   count=g.groupby('id').size();sel=s.index.intersection(count[count>=15].index).intersection(P[co].dropna().index)
   if label!='acuerdo':assert np.allclose(g.groupby('id').u.sum().loc[sel],s.loc[sel,'d4'])
   for f in ['bloque','supertipo','prof','mixto','dos']:
    est,ci,m,avg=one(g,f,sel,co)
    for j,k in enumerate(['observado','mezcla','dentro']):out.append([label,nm,f,m,k,len(sel),avg,est[j],*ci[:,j]])
  if label!='modelo':continue
  # Valor por supertipo. Se dejan fuera los bloques con una base mínima insuficiente.
  for z in ['supertipo','bloque']:
   for typ,x in g.groupby(z,observed=True):
    ag=x.groupby('id').agg(m=('u','size'),det=('u','sum'),a=('TRHDE','sum'),b=('THSD7B','sum'),pares=('TT','sum'),umi=('n','sum'))
    den=g.groupby('id').size();ag=ag.reindex(den.index).fillna(0)
    ag['f']=np.log((ag.m+.5)/(den+1));ag['e']=np.log((ag.det+.5)/(ag.m+1));ag.loc[ag.m<15,'e']=np.nan
    types.append([z,typ,len(x),int((ag.m>=15).sum()),x.u.mean(),ag.a.sum()/ag.umi.sum()*1e6,ag.b.sum()/ag.umi.sum()*1e6,(x.TT).mean()])
    for name in ['e','f']:
     for adj,co in [('tau',AGE),('calidad',AGE+Q)]:
      sel=ag.dropna(subset=[name]).index.intersection(den[den>=15].index)
      if len(sel)<15:continue
      res=pr(P.loc[sel,'tau_MTG'].rank(pct=True),ag.loc[sel,name],P.loc[sel,co],True)
      program.append([z,typ,name,adj,*res,100*np.expm1(res[-1]/2)])
 decomp=pd.DataFrame(out,columns=['ancla','ajuste','factor','estratos','parte','n','media','pp','li','ls'])
 save(decomp,'mezcla')
 x=pd.DataFrame(types,columns=['clase','tipo','celulas','donantes','detect','TRHDE','THSD7B','ambos_positivos'])
 save(x,'mezcla_tipos')
 zz=pd.DataFrame(program,columns=['clase','tipo','medida','ajuste','n','r','p','li','ls','beta','cambio'])
 zz['q']=bh(zz.p);save(zz,'mezcla_pruebas')
 print(decomp[(decomp.ancla=='modelo')&(decomp.ajuste.isin(['tau','calidad']))&(decomp.factor.isin(['supertipo','mixto','prof']))].round(4).to_string(index=False))
 print(x.nlargest(6,'ambos_positivos').round(4).to_string(index=False))
 print(zz[(zz.medida=='e')&(zz.ajuste=='tau')].round(4).to_string(index=False))

def background(t):
 t=t[~t.multi&t.accept].copy()
 t['inh']=t.pred<9;t['ex']=t.pred.between(9,17);t['glia']=t.pred>=18
 t['hit']=t.SST>0
 t['other']=t.pred.isin([0,7])==False
 groups={'Sst':t.pred==0,'otras_inhib':t.inh&t.other,'Pvalb':t.pred==1,'Vip':t.pred==2,'excitadoras':t.ex,'glia':t.glia,'no_neuronas_ni_Sst':t.glia|t.ex,'todas_las_otras':t.other}
 allr={};rows=[];other=[]
 for k,m in groups.items():
  g=t[m];z=g.groupby('id').agg(nt=('id','size'),mol=('SST','sum'),umi=('n','sum'),hits=('hit','sum'),det=('u','sum'),prof=('u','count'),gad=('GAD1','sum'))
  z['cpm']=(z.mol+.5)/(z.umi+1)*1e6
  z['det4']=(z.det+.5)/(z.prof+1)
  z['logc']=np.log(z.cpm);z['logd']=np.log(z.det4)
  z['rat']=np.log((z.mol+.5)/(z.gad+.5))
  z=z[(z.nt>=20)&(z.prof>=15)];allr[k]=z
  for param in ['logc','logd','rat']:
   res=pr(P.loc[z.index,'tau_MTG'].rank(pct=True),z[param],P.loc[z.index,AGE],True)
   rows.append([k,param,len(g),int(g.SST.sum()),z.cpm.median(),z.det4.median(),*res,100*np.expm1(res[-1]/2)])
 a=allr['Sst']
 for key in ['no_neuronas_ni_Sst','excitadoras','glia','otras_inhib','todas_las_otras']:
  b=allr[key];ii=a.index.intersection(b.index)
  for lab,co in [('tau',AGE),('calidad',AGE+Q)]:
   for target in ['logc','logd']:
    x=P.loc[ii,'tau_MTG'].rank(pct=True)
    bs=b.loc[ii,target];sub=a.loc[ii,target];c=P.loc[ii,co]
    for name,y,cv in [('directo',sub,c),('razon',sub-bs,c),('residuo',sub,np.c_[c,bs])]:
     res=pr(x,y,cv,True)
     other.append([key,target,lab,name,*res,100*np.expm1(res[-1]/2)])
 z=pd.DataFrame(rows,columns=['grupo','base','nuc','mol','cpm','p4','n','r','p','li','ls','beta','cambio']);z['q']=bh(z.p)
 save(z,'fondo');print(z[z.base=='logc'].round(4).to_string(index=False))
 h=pd.DataFrame(other,columns=['fondo','base','ajuste','modelo','n','r','p','li','ls','beta','cambio']);h['q']=bh(h.p)
 save(h,'fondo_control')
 print(h[(h.fondo=='excitadoras')&(h.base=='logc')].round(4).to_string(index=False))
if __name__=='__main__':
 t=build();d=raw()
 pan=read(R/'panel.tsv');xx=getx()
 for key in ['SST','GAD1','GAD2','LHX6','TRHDE','THSD7B']:
  t[key]=xx[:,pan.index[pan.simbolo==key][0]].toarray().ravel().astype(int)
 assert np.array_equal(d.SST,t.SST)
 t['u']=rare(t.n.to_numpy(),t.SST.to_numpy(),4000)
 t['TT']=(t.TRHDE>0)&(t.THSD7B>0)
 t['prog']=(t.GAD1>0)&(t.GAD2>0)&(t.LHX6>0)
 core(t);background(t)
