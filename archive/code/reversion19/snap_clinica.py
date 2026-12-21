from lados_chicago import *
PAIR='SNAP25_CD47'
DPLUS='SNAP25'
DMINUS='CD47'
def panel(num):
 d,vals,bb,ww,meta,raw=chicago(num)
 v=unlog(vals,meta,raw)
 for key,value in cont(v).items():d[key]=value
 d['suma']=d.SNAP25+d.CD47
 d['alta2']=d.alta.astype(float)
 d['sano']=d.grupo.isin(['N','RES']).astype(float)
 d['int_ratio']=d[PAIR]*d.alta2
 d['logpre']=d[['SYN1','SYN2','SYT1','STXBP1']].mean(axis=1)
 d['A47']=d.CD47-d['logpre']
 d['A25']=d.SNAP25-d['logpre']
 return d,bb,meta,raw
def blocked(d,x,y,adj,N=19999,seed=182015):
 W=matrix(d,adj)
 M=np.eye(len(d))-W@np.linalg.pinv(W)
 a=M@d[x].to_numpy(float)
 b=M@d[y].to_numpy(float)
 ab=(a@b)**2/(b@b)
 ge=0;rng=np.random.default_rng(seed)
 blocks=[np.where(d.lote==v)[0] for v in d.lote.unique()]
 for i in range(0,N,1000):
  num=min(1000,N-i)
  u=np.zeros((num,len(d)))
  for k in blocks:u[:,k]=b[k][rng.random((num,len(k))).argsort(axis=1)]
  u=u@M
  ge+=np.sum((u@a)**2>=ab*(u*u).sum(1)-1.e-10)
 return (1.+ge)/(1+N)
def qfit(d,x,y,adj,N=0):
 f,cc,n0=clean_design(d,x,y,adj)
 if f[x].nunique()<2 or len(f)<len(cc)+5:return None
 w=regress(f,x,y,cc)
 if N:w['p_bloques']=blocked(f,x,y,cc,N)
 return dict(n0=n0,**w)
def variable_models(d,bb):
 r=[]
 for sample,mask in [('alta',d.alta),('baja',~d.alta),('todo',d.index>=0)]:
  td=d.loc[mask].copy()
  for mode in ['basico','rangos','mmse','corte','grupo','conBraak','sinapsis','completos','otras','sin_lote','lote_sin_lesion']:
   y='mmse' if mode=='mmse' else 'sano' if mode=='corte' else 'cog'
   f=td.dropna(subset=COPS).copy() if mode in ['otras','completos'] else td.copy()
   adj=adjust(f,bb)
   if mode=='sin_lote':adj=BASE
   if mode=='conBraak':adj=adj+['braak']
   if mode=='grupo':adj=adj+['sano']
   if mode=='sinapsis':adj=adj+['logpre']
   if mode=='otras':adj=adj+COPS
   if mode=='lote_sin_lesion':adj=[k for k in adj if k!='lesion']
   if mode=='rangos':
    for k in BASE+[PAIR,DPLUS,DMINUS,'cog','suma','A47','A25']:f[k]=f[k].rank()
   for key,x,more in [('diferencia',PAIR,[]),('S25',DPLUS,[]),('C47',DMINUS,[]),('C47_dado_S25',DMINUS,[DPLUS]),('S25_dado_C47',DPLUS,[DMINUS]),('dado_suma',PAIR,['suma']),('suma_dada_dif','suma',[PAIR]),('dado_control_doble',PAIR,['logpre','NCAM1']),('S25_pre','A25',[]),('C47_pre','A47',[])]:
    if mode=='rangos' and key in ['dado_suma','suma_dada_dif','dado_control_doble']:continue
    try:v=qfit(f,x,y,adj+more,19999 if sample=='alta' and mode=='basico' else 0)
    except (AssertionError,np.linalg.LinAlgError):continue
    if v:r.append(dict(muestra=sample,modelo=mode,senal=key,**v))
 return r
def interaction(d,bb):
 rows=[]
 for mode in ['simple','completo','otras','grupo','rango','mmse','sin_lote','diagnostico']:
  y='mmse' if mode=='mmse' else 'sano' if mode=='diagnostico' else 'cog'
  f=d.dropna(subset=COPS).copy() if mode=='otras' else d.copy()
  adj=adjust(f,bb) if mode!='sin_lote' else BASE
  if mode=='rango':
   for k in BASE+[PAIR,y]:f[k]=f[k].rank()
  if mode=='otras':adj+=COPS
  if mode=='grupo':adj+=['sano']
  mi=[]
  if mode!='simple':
   for k in adj:
    s=k+'INT';f[s]=f[k]*f.alta2;mi.append(s)
  f['int_ratio']=(f[PAIR]-f[PAIR].mean())*f.alta2
  v=qfit(f,'int_ratio',y,adj+mi+['alta2',PAIR],19999 if mode=='completo' else 0)
  if v:rows.append(dict(modelo=mode,**v))
 return rows
def pred(d,bb):
 models={'base':[],'S25':[DPLUS],'C47':[DMINUS],'diferencia':[PAIR],'dos':[DMINUS,DPLUS],'refer':['logpre'],'control':['NCAM1'],'rel_S25':['SNAP25_REFER']}
 out=[]
 for label,w in [('alta',d.alta),('baja',~d.alta),('todo',d.index>=0)]:
  for mode in ['crudo','centrado','indice']:
   t=d[w].copy()
   cols=sorted(set(['cog']+BASE+sum(models.values(),[])))
   if mode=='centrado':t[cols]=t[cols]-t.groupby('lote')[cols].transform('mean')
   if mode=='indice': # distinct contrast, leave-one-subject on a full fixed batch design
    training_id=np.arange(len(t));adj=BASE+bb
   else:training_id=t.lote.to_numpy();adj=BASE
   W={key:np.c_[np.ones(len(t)),t[adj+extra].to_numpy(float)] for key,extra in models.items()}
   errors={key:np.zeros(len(t)) for key in W}
   y=t.cog.to_numpy(float)
   for held in np.unique(training_id):
    test=training_id==held
    for m,h in W.items():
     pp=np.linalg.lstsq(h[~test],y[~test],rcond=None)[0]
     errors[m][test]=y[test]-h[test]@pp
   norm={k:np.linalg.norm(v) for k,v in errors.items()}
   for k,err in errors.items():
    by_lote=[np.linalg.norm(err[t.lote==l])<np.linalg.norm(errors['base'][t.lote==l]) for l in t.lote.unique()]
    out.append(dict(muestra=label,metodo=mode,senal=k,n=len(t),rmse=norm[k]/np.sqrt(len(t)),mejora=100*(1-norm[k]/norm['base']),vs_snap=100*(1-norm[k]/norm['S25']),
        mae=abs(err).mean(),mejora_mae=100*(1.-abs(err).sum()/abs(errors['base']).sum()),mejores_sujetos=int((abs(err)<abs(errors['base'])).sum()),
        mejores_lotes=sum(by_lote),lotes=len(by_lote)))
 return out
def main():
 a=[];b=[];c=[];qm=[]
 for num in (3,5):
  d,bb,meta,raw=panel(num)
  for s,r in [(a,variable_models(d,bb)),(b,interaction(d,bb)),(c,pred(d,bb))]:
   s.extend([dict(panel=num,**row) for row in r])
  for label,h in [('alta',d.alta),('baja',~d.alta)]:
   t=d[h].copy()
   for x in [PAIR,'CD47','SNAP25']:
    drops=[]
    for lot in t.lote.unique():
     u=t[t.lote!=lot]
     v=qfit(u,x,'cog',adjust(u,bb))
     drops.append(v['b'])
    qm.append(dict(panel=num,muestra=label,x=x,minimo=min(drops),maximo=max(drops),positivos=int((np.array(drops)>0).sum()),n=len(drops)))
 a=pd.DataFrame(a);b=pd.DataFrame(b);c=pd.DataFrame(c)
 p=a.query("panel==3 and modelo=='basico' and muestra=='alta' and senal in ['C47_dado_S25','S25_dado_C47']")
 q=b.query("panel==3 and modelo=='completo'").copy();q['senal']='interaccion'
 j=pd.concat([p,q],ignore_index=True);assert len(j)==3
 j['holm']=holm(j.p);j['holm_bloques']=holm(j.p_bloques)
 for s,n in [(j,'principal'),(a,'modelos'),(b,'interaccion'),(c,'prediccion'),(qm,'lotes')]:save(s,'snap_'+n)
 print(report(j,'senal n b r p holm p_bloques holm_bloques mejora'))
 print(report(c.query("panel==3 and muestra=='alta' and senal in ['S25','diferencia','dos']"),'metodo senal mejora vs_snap mejora_mae mejores_lotes'))
if __name__=='__main__':main()
