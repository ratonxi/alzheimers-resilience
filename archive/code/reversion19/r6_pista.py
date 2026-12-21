from r6_simula import *
from scipy.special import ndtri
from scipy.stats import rankdata
def additional(net,prm,proto,noise):
 z,w,atp=F['dyn'](net,prm,proto,noise,DEV)
 partial=proto=='partial_cue'
 cue=net['cue_partial' if partial else 'cue_lure']
 q=net['patterns']*(1-cue[:,None,:])
 out=[]
 for lab,i,j in [('r6',500,1200),('durante',300,800),('tras',800,1600),('inicial',800,1200),('tardia',1200,1600)]:
  hz=z[i:j].sum(0)/((j-i)*.0005);bg=hz.mean(1)
  other=(q@hz.unsqueeze(-1)).squeeze(-1)/q.sum(2).clamp(min=1)
  x=pd.DataFrame(other.numpy(),columns=['m'+str(i) for i in range(8)])
  out.append(x.assign(semilla=net['seeds'],ruido=noise,tiempo=lab,prueba=proto,fondo=bg.numpy()))
 return pd.concat(out,ignore_index=True)
def cases(original):
 for f,k,_ in anchors():
  if f in [0.,.183,.35,.50] and (k=='ref' or f!=0.):yield f,k,args(f,k)
 if not original:
  yield .35,'base',args(.35,'base')
  yield .35,'solo_sst',args(.35,'base')|dict(f_dormant=0.)
def trial2(first,noise):
 tag='pista'
 path=DIR/(tag+'_'+str(first)+'_'+str(noise)+'.parquet')
 trials=list(cases(noise<0))
 if path.exists():
  d=pd.read_parquet(path);assert set(d.regimen)==set(x[1] for x in trials) and len(d)==16*10*len(trials)
  return d
 net=draw(first)
 ans=[];tic=time.time()
 for ii,(f,k,prm) in enumerate(trials):
  idx=noise if noise>=0 else runs(f,k)
  for p in ['partial_cue','lure_cue']:
   a=additional(net,prm,p,idx)
   ans.append(a.assign(perdida=f,regimen=k,**prm))
  if ii%4==0:print(tag,first,noise,ii+1,len(trials),round(time.time()-tic,1),flush=True)
 d=pd.concat(ans,ignore_index=True)
 q=path.with_suffix('.partial');d.to_parquet(q,index=False);q.replace(path)
 return d
def calc_score(x):
 x=x.copy()
 a=x[['m'+str(i) for i in range(8)]].to_numpy(float)
 b=x.fondo.to_numpy(float)
 y=np.sort(a,axis=1)
 v,t=y[:,-1],y[:,-2]
 winner=a.argmax(axis=1)
 correct=(winner==0)&(a[:,0]==v)
 x['margen']=np.minimum(np.minimum(v-10.,v-1.35*t),v-b-4)
 x['ventaja']=v-t
 x['maximo']=v
 x['primero']=correct.astype(int)
 pos=(v>=10)&(v>np.maximum(1.35*t,b+4.))
 x['original']=np.where(x.prueba=='partial_cue',correct&pos,(v>=10)|(b>=12.)).astype(int)
 x['simetrica']=np.where(x.prueba=='partial_cue',correct&pos,pos).astype(int)
 x['bin_fondo']=(b>=12).astype(int)
 x['bin_alta']=(v>=10).astype(int)
 return x
def analyses(data,label):
 d=calc_score(data)
 cols='perdida regimen tiempo'.split()
 rows=[]
 for (f,k,ti),j in d.groupby(cols):
  a=j[j.prueba=='partial_cue'].set_index('semilla')
  b=j[j.prueba=='lure_cue'].set_index('semilla').reindex(a.index)
  assert len(a)==len(b) and a.index.is_unique and b.notna().all().all()
  n=len(a)
  out=dict(lote=label,perdida=f,regimen=k,tiempo=ti,n=n)
  for m in ['original','simetrica','bin_fondo','bin_alta']:
   h=a[m].sum();u=b[m].sum();out[m+'_h']=h;out[m+'_fa']=u
   out[m+'_d']=ndtri((h+.5)/(n+1))-ndtri((u+.5)/(n+1))
   out[m+'_pasa']=int((u/n<=.15) and (out[m+'_d']>=2.))
  for m in ['maximo','margen','ventaja','fondo']:
   xa=a[m].to_numpy(float);xb=b[m].to_numpy(float)
   out[m+'_h']=xa.mean();out[m+'_fa']=xb.mean()
   out[m+'_auc']=(rankdata(np.r_[xa,xb])[:n].sum()-n*(n+1)/2)/(n*n)
   out[m+'_par']=np.mean((xa>xb)+.5*(xa==xb))
  out['reconoce']=a.primero.mean()
  rows.append(out)
 return pd.DataFrame(rows)
def crosscheck(d,name):
 q=pd.read_parquet(DIR/(name+'.parquet'))
 keys=['semilla','ruido','tiempo','prueba','perdida','regimen']
 m=calc_score(d).merge(q[keys+['pasa','fondo']],on=keys,validate='1:1',suffixes=['','_antes'])
 assert len(m)==len(d) and np.array_equal(m.pasa,m.original) and np.allclose(m.fondo,m.fondo_antes)
def run(num=9):
 d=trial2(7200,-1); crosscheck(d,'original_7200_-1')
 r=analyses(d,'r6')
 print(r.query("tiempo in ['r6','tras']").iloc[:,:12].to_string(index=False),flush=True)
 save(r,'r6_pista_origen')
 more=[]
 for i in range(num):
  first=7200+16*i;noise=22 if i==0 else 2000+i
  x=trial2(first,noise)
  q=DIR/f'common_{first}_{noise}.parquet'
  if q.exists():crosscheck(x[~x.regimen.isin(['base','solo_sst'])],q.stem)
  if i==0:r=pd.concat([r,analyses(x,'ruido_igual')],ignore_index=True)
  else:more.append(x)
 if len(more):
  r=pd.concat([r,analyses(pd.concat(more,ignore_index=True),'nuevas')],ignore_index=True)
  print(r.query("lote=='nuevas' and tiempo in ['r6','tras']").iloc[:,:13].to_string(index=False),flush=True)
  save(r,'r6_pista')
if __name__=='__main__':run(int(sys.argv[1]))
