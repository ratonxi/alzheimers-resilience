"""Cross-fit rotations on disjoint cell and time halves. Compare scores in bits per event."""
from c74_calibrar import *
from c74_pruebas import contrast
MET=['cond_otra','cond','bruta','bruta_otra','cond_pob','pob','pob_cond']
PAIRS=('12','13','23','21','31','32')
def aggregate(x,keep,ix,kind='polar'):
 # Unit by region and unit by state counts. Exposures integrate the time around each sample.
 sq,loc,rot=spatial(x,kind)
 ss=np.digitize(x['speed'],[2,5])*2+(x['r']>=.8)
 w=np.bincount(sq[keep]+ss[keep]*36,weights=x['dt'][keep],minlength=216).reshape(6,36)
 w0=w.sum(0)/w.sum()
 w/=np.maximum(1.e-10,w.sum(1,keepdims=True))
 a=x['frame'];j=x['com'];k=keep[a];a=a[k];j=j[k]
 p=np.bincount(j*36+sq[a],minlength=x['n']*36).reshape(-1,36)[ix]
 h=np.bincount(j*6+ss[a],minlength=x['n']*6).reshape(-1,6)[ix]
 assert np.array_equal(p.sum(1),h.sum(1))
 return (w0,p,loc,rot),w,h
def response(train,test,w=.1,turn=True,unit=False):
 tr=train[0];dst,states_w,h=test
 g,n=model(tr)
 # LOO population rate from all events of the other components.
 pop=tr[1].sum(axis=0,keepdims=True)-tr[1]
 gp,_=model((tr[0],pop,tr[2],tr[3]))
 z,p=dst[:2];m=p.sum(1)
 y=(n>0)&(m>0);k=neighbors(n)
 a=p/np.maximum(1,m)[:,None];b=h/np.maximum(1,m)[:,None]
 def score(r):
  u=1+w*(r/(r@z)[:,None]-1)
  t=np.log2(u);l=np.log2(np.maximum(1.e-12,u@states_w.T))
  q=(t*a).sum(1);c=q-(l*b).sum(1)
  return q,c,t,l
 v=[]
 for i in range(12 if turn else 1):
  rot=(np.arange(36)//12)*12+(np.arange(36)+i)%12
  q,c,t,l=score(g[:,rot]);e,s,_,_=score(gp[:,rot])
  qa=(a*(k@t)).sum(1);ca=qa-(b*(k@l)).sum(1)
  v.append(np.stack((c-ca,c,q,q-qa,c-s,e,s),1))
 u=np.stack(v,axis=0)
 return (u,y)if unit else (u[:,y].mean(1),int(y.sum()))
def run():
 rows=[];flat=[];ref=[];arr=[]
 for meta,g,ids in groups():
  q,y,st=trial_set(g);ix=np.flatnonzero(st['tres'])
  v=np.random.default_rng(21654+meta['animal']).permutation(len(ix))%2
  halves={};r={}
  for k,x in enumerate(q,1):
   t=(np.floor((x['t']-5)/30).astype(int)%2)
   for a in range(2):
    for b in range(2):
     halves[str(k),a,b]=aggregate(x,t==b,ix[v==a])
   r[str(k)]=aggregate(x,np.ones(len(t),bool),ix)
  for tag in PAIRS:
   i,j=tag
   whole,n=response(r[i],r[j])
   assert n==len(ix)
   for t,d in enumerate(MET):
    flat.append(dict(**meta,par=tag,metrica=d,n=n,orientado=whole[0,t],media=whole[:,t].mean(),identidad=whole[0,t]-whole[:,t].mean(),maximo=whole[:,t].max()))
   vmap={}
   for a in range(2):
    for b in range(2):
     x,h=response(halves[i,a,b],halves[j,a,b]);assert h>0
     vmap[a,b]=x,h
   selected=[]
   for (a,b),(x,h)in vmap.items():
    u,_=vmap[1-a,1-b]
    sl=int(np.argmax(u[:,0]));over=int(np.argmax(x[:,0]))
    selected.append((x,h,sl,over))
    arr.append(dict(**meta,par=tag,mitad=a,periodo=b,k=sl,k_test=over,n=h))
   for z,met in enumerate(MET):
    fixed=np.mean([x[0,z]for x,h,k,t in selected])
    avg=np.mean([x[:,z].mean()for x,h,k,t in selected])
    heldout=np.mean([x[k,z]for x,h,k,t in selected])
    same=np.mean([x[t,z]for x,h,k,t in selected])
    rows.append(dict(**meta,par=tag,metrica=met,n=sum(h for x,h,k,t in selected),fijo=fixed,media=avg,ajeno=heldout,
       mejora=heldout-fixed,frente_media=heldout-avg,fijo_media=fixed-avg,optimista=same,reuso=same-heldout,
       ceros=sum(k==0 for x,h,k,t in selected),acuerdos=sum(t==k for x,h,k,t in selected)))
  print('giro',meta['animal']+1,flush=True)
 a,b=pd.DataFrame(rows),pd.DataFrame(flat);private(a,'giro');private(b,'giro_total');private(arr,'angulos')
 summary(a,b)
def summary(a,b):
 z=[]
 for sheet,h,fields in [('total',b,['orientado','media','identidad','maximo']),('partes',a,['fijo','media','ajeno','mejora','frente_media','fijo_media','optimista','reuso'])]:
  for (tag,met),t in h.groupby(['par','metrica']):
   for k in fields:
    z.append(dict(base=sheet,par=tag,metrica=met,medida=k,n=t.n.sum(),**fit(t[k],met=='cond_otra'and k in ('orientado','ajeno','frente_media','mejora'))))
 t=pd.DataFrame(z)
 keep=t.p_signos.notna()
 t.loc[keep,'holm']=holm(t.loc[keep,'p_signos'])
 out(t,'giros')
 print(t[(t.metrica=='cond_otra')&t.medida.isin(['orientado','fijo','ajeno','mejora','optimista'])].pivot(index='par',columns='medida',values='media').round(5).to_string(),flush=True)
 angles=private_read('angulos')
 out(angles.assign(dist=lambda o:np.minimum((o.k-o.k_test)%12,(o.k_test-o.k)%12)).groupby(['par','k'],as_index=False).agg(frecuencia=('n','size'),distancia=('dist','mean'),exactos=('dist',lambda x:sum(x==0))),'giros_angulos')
 deltas=[];groups0=[]
 for key,y,label in [('orientado',b,'total'),('ajeno',a,'partes')]:
  for met,w in y.groupby('metrica'):
   p=w.pivot(index=['animal','grupo','cond'],columns='par',values=key).reset_index()
   for c,d in [('23','13'),('23','12'),('32','31'),('13','12'),('32','21'),('31','21')]:
    p['d']=p[c]-p[d]
    head=dict(metrica=met,base=label,contraste=c+'-'+d)
    deltas.append(dict(**head,grupo='todos',cond='todos',**fit(p.d,met in ('cond_otra','cond','cond_pob'))))
    for (gen,arm),v in p.groupby(['grupo','cond']):deltas.append(dict(**head,grupo=gen,cond=arm,**fit(v.d,False)))
    if c=='23'and d=='13':
     for e in contrast(p,'d'):groups0.append(dict(**head,**e))
 t=pd.DataFrame(deltas);keep=t.p_signos.notna();t.loc[keep,'holm']=holm(t.loc[keep,'p_signos'])
 o=pd.DataFrame(groups0);o['holm']=holm(o.p_intercambio)
 out(t,'giros_diferencias');out(o,'giros_equipo')
 print(t.query("grupo=='todos'and metrica=='cond_otra'")[['base','contraste','media','li','ls','positivos','p_signos','holm']].round(5).to_string(index=False),flush=True)
if __name__=='__main__':run()
