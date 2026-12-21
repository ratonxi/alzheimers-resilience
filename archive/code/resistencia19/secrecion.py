from vgf_humano import *
from vgf_validar import permutations_blocked
import hashlib
def boot(t,F):
 # Remuestreo pareado de personas dentro de lote. El índice por persona conserva la escala de la muestra completa.
 C=design(covars(t,[],True))
 Y=np.column_stack([t.SST14,F]);n=len(t)
 rng=np.random.default_rng(550123)
 groups=[np.flatnonzero(t.lote==i) for i in t.lote.unique()]
 def calc(W):
  X=W[:,None,:]*C.T
  Z=X@Y;M=np.linalg.pinv(X@C,hermitian=True)
  den=W@(Y**2)-np.sum(Z*(M@Z),axis=1)
  top=W@(Y[:,[0]]*Y)-((Z[:,:,[0]].swapaxes(1,2)@M)@Z)[:,0,:]
  ans=top/np.sqrt(np.maximum(den[:,[0]]*den,1.e-12))
  return ans[:,1:]
 chk=calc(np.ones((1,n)))[0]
 base=read(R/'vgf_familias.tsv').query("control=='grupo'").set_index('tipo').loc[F.columns]
 assert np.allclose(chk,base.r)
 W=np.zeros((9999,n))
 for g in groups:W[:,g]=rng.multinomial(len(g),np.ones(len(g))/len(g),len(W))
 arr=np.vstack([calc(x) for x in np.array_split(W,83)])
 assert np.isfinite(arr).all() and np.abs(arr).max()<=1.0001
 # Contrastar manualmente tres remuestreos reestimando todos los ajustes.
 for j in [0,70,2000]:
  ii=np.repeat(np.arange(n),W[j].astype(int))
  A=C[ii];Z0=Y[ii];Y0=unorm(Z0-A@np.linalg.lstsq(A,Z0,rcond=None)[0])
  assert np.allclose(Y0[:,0]@Y0[:,1:],arr[j])
 ranks=np.argsort(np.argsort(-arr,axis=1),axis=1)+1
 v=F.columns.get_loc('VGF')
 dif=arr[:,[v]]-arr
 a=pd.DataFrame({'gen':F.columns,'r':chk,'r_li':np.quantile(arr,.025,axis=0),'r_ls':np.quantile(arr,.975,axis=0),'primero':np.mean(ranks==1,axis=0),'primeros5':np.mean(ranks<=5,axis=0),'puesto_mediana':np.median(ranks,axis=0),'dif_VGF':chk[v]-chk,'dif_li':np.quantile(dif,.025,axis=0),'dif_ls':np.quantile(dif,.975,axis=0)})
 a=a.sort_values('r',ascending=False);save(a,'secrecion_orden')
 print('orden',a.iloc[:7].round(5).to_string(index=False),flush=True)
def shared(t,F):
 groups={
 'elemental':[],
 'TAC1':['TAC1'],
 'graninas':['CHGA','CHGB','SCG2','SCG3','SCG5'],
 'procesamiento':['PCSK1','PCSK2','PCSK1N','PAM'],
 'peptidos':['NPY','VIP','TAC1','PDYN']}
 groups['conjunto']=groups['graninas']+groups['procesamiento']+groups['peptidos']
 rows=[]
 for group,cols in groups.items():
  for k,y in [('VGF',t.VGF),('TAC1',F.TAC1),('CHGB',F.CHGB),('PCSK1',F.PCSK1)]:
   names=[i for i in cols if i!=k]
   C=pd.concat([covars(t,[],True),F[names]],axis=1)
   rows.append([group,k,len(names),*linear(t.SST14,y,C),permutations_blocked(t.SST14.to_numpy(),y.to_numpy(),C,t.lote.to_numpy(),491)])
 d=pd.DataFrame(rows,columns=['ajuste','gen','k']+fields+['p_lote']);d['q']=bh(d.p_lote);save(d,'secrecion_controles')
 print(d[d.gen=='VGF'][['ajuste','r','p_lote','q']].round(6).to_string(index=False),flush=True)
def groups(t,F):
 ix=t.lesion==1
 a=t[ix];x=a.cognicion
 T=F.loc[ix].assign(SST14=t.SST14[ix])
 out=[]
 for label,extra in [('base',[]),('sinapsis',['sinapsis']),('graninas',['graninas']),('completo',['sinapsis','graninas','estructura'])]:
  C=covars(a,extra)
  for k in T:
   # Al ajustar, evitar la asociación trivial con una variable usada para construir el control.
   if ('graninas' in extra and k in ['CHGA','CHGB','SCG2','SCG3']) or ('sinapsis' in extra and k in ['SYT1','SYP','SNAP25','STXBP1','SYN1','SYN2']) or ('estructura' in extra and k in ['MAP2','NEFL']):continue
   out.append([k,label,*linear(x,T[k],C)])
  for k,v in [('VGF','SST14'),('SST14','VGF')]:
   out.append([k,label+'_mutuo',*linear(x,T[k],C.assign(otro=T[v]))])
 d=pd.DataFrame(out,columns=['variable','ajuste']+fields)
 d['q']=d.groupby('ajuste').p_hc3.transform(bh);d['q_todas']=bh(d.p_hc3)
 d['puesto']=d.groupby('ajuste').p_hc3.rank()
 save(d,'secrecion_grupos')
 print(d[d.variable.isin(['SST14','VGF'])][['variable','ajuste','n','beta','li','ls','p_hc3','q','puesto']].round(5).to_string(index=False),flush=True)
def parts(t,X,f):
 b=sheet(13);d=sheet(10)
 h=b[b.C.eq('GN_VGF')].copy()
 s=d[d.B.eq('GN_VGF')].copy()
 
 ids=book(1).iloc[1:,0]
 # Los nombres de las columnas de muestra son únicos y se cruzan contra la hoja clínica.
 keep=d.loc[0,d.columns[d.loc[0].str.len()>0][1:]].reset_index().set_index(0).loc[ids]['index'].tolist()
 assert len(keep)==165 and np.array_equal(d.loc[3,keep].to_numpy(float),f.edad)
 assert h.F.is_unique and s.G.is_unique
 shared=set(h.F)&set(s.G);assert len(shared)==7
 B=X[h.index].copy();B.columns=h.F
 L=s[keep].apply(pd.to_numeric,errors='coerce').T.reset_index(drop=True);L.columns=s.G
 M=B.copy();N=L.dropna(axis=1)
 assert np.allclose(index(M),t.VGF) and np.allclose(index(N),f.VGF)
 for seq in shared:
  assert h.loc[h.F.eq(seq),'E'].item()==s.loc[s.G.eq(seq),'E'].item().replace('TMMpro','TMTpro')
 def code(z):return hashlib.sha256(z.encode()).hexdigest()[:14]
 def tag(z):return z[:4]+'-'+str(len(z))
 rows=[]
 for ref,Z,I,df,mask in [('BA39',B,M,t,t.lesion==1),('LCR',L,N,f,f.grupo.isin(['AD-Resilient','AD_DEM']))]:
  label=df.grupo.isin(['Resilient','AD-Resilient'])
  for seq in Z.columns:
   c=Z[seq];a=mask&label;b0=mask&~label
   frac1=c[a].notna().mean();frac0=c[b0].notna().mean()
   ok=min(frac0,frac1)>=.8
   for key in ['base','resto']:
    args=[ref,key,tag(seq),code(seq),seq in shared,frac1,frac0,ok]
    out=[np.nan]*len(fields)
    if ok:
     sub=mask&c.notna()
     y=zscore(c.to_numpy(float))[sub]
     A=covars(df[sub]);x=label[sub].astype(float)
     if key=='resto':A=A.assign(resto=index(I.loc[:,I.columns!=seq])[sub])
     out=linear(x,y,A)
    rows.append(args+out)
 a=pd.DataFrame(rows,columns=['fuente','ajuste','nombre','clave','comun','cob_mejor','cob_peor','apto']+fields)
 a['q']=a.groupby(['fuente','ajuste']).p_hc3.transform(bh);a['q_total']=bh(a.p_hc3)
 save(a,'secrecion_fragmentos')
 c=a[a.comun].copy()
 w=c[c.fuente.eq('BA39')].merge(c[c.fuente.eq('LCR')],on=['clave','nombre','ajuste'],suffixes=('_tejido','_lcr'),validate='1:1')
 w=w[['clave','nombre','ajuste','apto_lcr','n_lcr','beta_tejido','beta_lcr','p_hc3_tejido','p_hc3_lcr']].copy()
 w['p_conjunta']=np.maximum(w.p_hc3_tejido,w.p_hc3_lcr)
 w.loc[w.beta_tejido*w.beta_lcr<0,'p_conjunta']=1
 w['q_medidas']=w.groupby('ajuste').p_conjunta.transform(bh)
 w['q']=bh(w.p_conjunta)
 w['bonf_14']=np.minimum(14*w.p_conjunta,1.)
 save(w,'secrecion_cruce')
 print(w.drop(columns='clave').round(5).to_string(index=False),flush=True)
if __name__=='__main__':
 t,F,X,_,_=prepare();f=csf()
 boot(t,F);shared(t,F);groups(t,F);parts(t,X,f)
