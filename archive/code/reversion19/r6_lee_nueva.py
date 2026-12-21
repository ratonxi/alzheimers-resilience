"""Comprobación de pista aleatoria y máscara fija. No se necesitan Torch ni datos biológicos."""
from r6_red import DIR,bs,auc,stats,span,save,np,pd,binomtest
T=['regimen','tiempo','lectura']
def data():
 rows=[]
 for b in range(8):
  first=20285+16*b;id_noise=92011+b
  y=pd.read_parquet(DIR/f'distinta_{first}_{id_noise}.parquet')
  assert set(y.semilla)==set(range(first,first+16)) and y.ruido.eq(id_noise).all()
  rows.append(y)
 t=pd.concat(rows,ignore_index=True)
 assert not t.duplicated(T+['semilla','intensidad']).any()
 assert t.shape[0]==128*5*5*6*3
 assert t.groupby('semilla')[['objetivo','alternativo']].nunique().max().max()==1
 assert (t.objetivo!=t.alternativo).all()
 return t
def one(g):
 q=g.sort_values('semilla')
 n=len(q);assert n==128 and q.semilla.is_unique
 y=q[[f'm{j}' for j in range(8)]].to_numpy(float)
 a,b=np.sort(y,axis=1)[:,[-1,-2]].T
 x=y.argmax(axis=1);w=a>b
 u=q.objetivo.to_numpy();v=q.alternativo.to_numpy()
 ia=np.arange(n)
 f=q.fondo.to_numpy(float)
 va=y[ia,u];vb=y[ia,v]
 pos=np.where(w,x,-1)
 scores=dict(maximo=a,ventaja=a-b,fondo=f,exceso=a-f,segundo=b,dos=va+vb,desequilibrio=abs(va-vb))
 return scores,dict(gana=pos,primero=(pos==u),segundo=(pos==v),empate=~w,
  seleccion=(pos==u)|(pos==v),a=va,b=vb,resto=(y.sum(1)-va-vb)/6,
  decision=(a>=10)&(a>np.maximum(1.35*b,f+4)),señuelo=(a>=10)|(f>=12),
  sst=q.freq_sst.to_numpy(float),atp=q.deplecion.to_numpy(float))
def bound(x,n):
 a,b=binomtest(int(x),n).proportion_ci()
 return dict(ic_li=a,ic_ls=b)
def main():
 t=data()
 s=t[['semilla','objetivo','alternativo']].drop_duplicates()
 print(s.objetivo.value_counts().sort_index().tolist(),s.alternativo.value_counts().sort_index().tolist(),flush=True)
 W=bs(len(s));rows=[];curves=[];duos=[];dec=[];n=len(s)
 for k,g in t.groupby(T):
  d=dict(zip(T,k))
  u={i:one(q) for i,q in g.groupby('intensidad')}
  y,b=u[8]
  for i,(a,v) in u.items():
   r=dict(**d,intensidad=i)
   win=v['primero' if i>8 else 'segundo'] if i!=8 else v['seleccion']
   assert np.all(v['seleccion']==(v['primero']|v['segundo']))
   o=dict(**r,n=n,acierto=win.mean() if i!=8 else np.nan,uno_de_dos=v['seleccion'].mean(),gana_1=v['primero'].sum(),gana_2=v['segundo'].sum(),empates=v['empate'].sum(),otro=n-v['empate'].sum()-v['seleccion'].sum(),**bound(win.sum(),n),
    media_1=v['a'].mean(),media_2=v['b'].mean(),media_resto=v['resto'].mean(),sst=v['sst'].mean(),atp=v['atp'].mean(),**{k:g.mean() for k,g in a.items()})
   rows.append(o)
   if i==8:continue
   for lab,fa in [('asimetrica',b['señuelo']),('simetrica',b['decision'])]:
    dec.append(dict(**r,criterio=lab,**stats(win&v['decision'],fa,W)))
   for j in a:
    res=auc(a[j],y[j],W)
    if d['tiempo']=='antes' and d['lectura']!='segun_la_pista':assert res['auc']==res['par']==.5
    curves.append(dict(**r,medida=j,**res))
  j,z=u[16][1],u[0][1]
  p=j['primero']&z['segundo']
  q=(j['a']>j['b'])&(z['a']<z['b'])
  sign=(j['a']-j['b'])-(z['a']-z['b'])
  duos.append(dict(**d,n=n,ambos=p.sum(),ambos_par=q.sum(),mismo=((j['gana']==z['gana'])&(j['gana']!=-1)).sum(),uno=j['primero'].sum(),dos=z['segundo'].sum(),frac=p.mean(),**bound(p.sum(),n),delta=sign.mean(),**span(W@sign/n,'delta'),efecto_mayor=(sign>0).sum(),sin_diferencia=(sign==0).sum()))
 for name,l in [('pista',rows),('auc',curves),('dos',duos),('decision',dec)]:
  save(pd.DataFrame(l),'r6_nueva_'+name)
 a=pd.DataFrame(duos)
 b=pd.DataFrame(curves)
 x=b[(b.intensidad==16)&b.medida.isin(['maximo','ventaja','fondo','exceso'])].pivot(index=T,columns='medida',values='auc')
 print(a[a.lectura.eq('fija')].set_index(T)[['uno','dos','ambos','ambos_par','delta']].join(x).round(3).to_string())
if __name__=='__main__':main()
