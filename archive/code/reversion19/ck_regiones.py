from ck_funcion import *
import re
GEN=['CCK','CCK-BR','BDNF','GAD1','SLC1A2','SYN1']
AREAS=['Ent','AC','VC','HPC','PFC','MC']
def direct(X):
 # Las diferencias de log2 se interpretan sobre la escala relativa de cada gen.
 x=np.log2(X)
 a=measure(X)
 b=measure(x)
 y=dict(**a,log2=b['b'],p_log2=b['p_exacta'],cambio=(2**b['b']-1.)*100)
 return y
def scenario(x,y):
 # Sin constancia de la alineación de las columnas entre genes. Mostrar las dos varianzas extremas.
 x=np.log2(x);y=np.log2(y)
 gx=np.sort(x,axis=1);gy=np.sort(y,axis=1)
 w=gx-gy[:,::-1];best=gx-gy
 same=x-y
 err=lambda z:np.sqrt(np.var(z,axis=1,ddof=1).sum()/z.shape[1])
 v=err(w)
 stat=welch(*same)
 assert err(best)-1.e-10<=err(same)<=v+1.e-10
 crit=stats.t.ppf(.975,x.shape[1]-1)
 return dict(b=stat['b'],p_si_alineadas=exact(*same)['p_exacta'],se_min=err(best),se_max=v,li=stat['b']-crit*v,ls=stat['b']+crit*v,p_max_t=2*stats.t.sf(abs(stat['b'])/v,x.shape[1]-1))
def gene_story(src,out):
 e,w=books(src)
 t=read0(e,6,'Fig.4')
 x=read0(w,6,'Fig.4')
 se=read0(w,7,'Supp Fig.5')
 h=read0(w,1,'Fig.2')
 rows=[];pairs=[];head=[];check=[];r=[]
 for i,age in enumerate([7,12,18]):
  z={}
  for k,region in enumerate(AREAS):
   row=9*i;col=15*k;hn=x.iat[row,col]
   assert region+' ('+str(age)+'mo)'in hn
   assert x.iloc[row+2:row+8,col].tolist()==GEN
   label=hn.split(':')[0].split(' ')[0]
   # La letra del panel no siempre coincide entre la etiqueta de los datos y la de los estadísticos.
   h2=t.iat[2+18*k,8]
   head.append(dict(edad=age,region=region,rotulo=label,tabla=h2,coincide=label[-1]==h2.split()[1][-1]))
   A=x.iloc[row+2:row+8,col+1:col+13].to_numpy(dtype=float).reshape(6,2,6)
   c=(A-A.mean(axis=2,keepdims=True))
   pooled=np.sqrt(np.sum(c**2)/(6*2*5)*2/6)
   for g,gen in enumerate(GEN):
    j=2+18*k+6*i+g
    assert t.iat[j,10]==gen
    p=direct(A[g])
    cmp=min(1.,6*2*stats.t.sf(abs(p['b'])/pooled,60))
    val=t.iat[j,12]
    rows.append(dict(region=region,edad=age,gen=gen,p_papel=val,p_conjunto=cmp,**p))
    z[region,gen]=A[g]
   for g in range(1,len(GEN)):
    pairs.append(dict(modo='dentro_area',edad=age,referencia=GEN[g],region=region,**scenario(A[0],A[g])))
  for k in AREAS[1:]:
   for gn in ['CCK','CCK-BR']:
    pairs.append(dict(modo='entre_areas',edad=age,referencia=k,region=gn,**scenario(z['Ent',gn],z[k,gn])))
 for gen,offset in [('CCK',2),('CCK-BR',7)]:
  for i,t0 in enumerate([2,5]):
   assert se.iat[offset+i,0]==t0
   A=se.iloc[offset+i,1:7].to_numpy(float).reshape(2,3)
   r.append(dict(edad=t0,region='Ent',gen=gen,**direct(A)))
 for q,k in [('NeuN',0),('Slc17a7',22),('GAD1',22)]:
  off=10 if q=='GAD1'else 2
  for i,age in enumerate([2,5,7,12,18]):
   j=i+off
   assert h.iat[j,k]==age
   n=4 if q=='NeuN'else 6
   a=h.iloc[j,k+1:k+1+n*2].to_numpy(float).reshape(2,n)
   mu=a.mean(axis=1)
   rec=dict(marca=q,edad=age,n_ratones=4 if n==4 else 3,cortes_o_animales=n,ref=mu[0],tg=mu[1],porcentaje=100*(mu[1]/mu[0]-1.))
   if n==4:rec['p_exacta']=exact(*a)['p_exacta']
   else:
    # Pares de cortes por animal sin identificador.
    g=np.sort(a,axis=1).reshape(2,3,2).mean(axis=2)
    s=np.linalg.norm(g.std(axis=1,ddof=1))/np.sqrt(3.)
    rec['p_max_t']=2*stats.t.sf(abs(mu[1]-mu[0])/s,2)
   check.append(rec)
 b=pd.DataFrame(rows)
 for q in ['p_exacta','p_log2']:
  b[q+'_holm']=holm(b[q]);b[q+'_bh']=bh(b[q])
  b[q+'_holm6']=b.groupby(['region','edad'])[q].transform(holm)
  b[q+'_holm36']=b.groupby('edad')[q].transform(holm)
 p0=pd.DataFrame(pairs);p0['holm']=holm(p0.p_si_alineadas)
 for nm,a in [('regional',b),('regiones_razones',p0),('rotulos',pd.DataFrame(head)),('temprano',pd.DataFrame(r)),('neuronas',pd.DataFrame(check))]:save(a,out,nm)
 return b,p0
if __name__=='__main__':
 b,p=gene_story(Path('fuentes'),Path('res'))
 print(b[b.region.eq('Ent')&b.gen.isin(['CCK','CCK-BR','GAD1','SYN1'])][['edad','gen','cambio','p_papel','p_conjunto','p_exacta','p_exacta_holm6','p_exacta_holm']].round(5).to_string(index=False))
 print(p.query("modo=='entre_areas'and edad==7 and region=='CCK'")[['referencia','b','p_si_alineadas','p_max_t']].round(4).to_string(index=False))
