"""Localizar relaciones de los valores en Excel. Las coincidencias no determinan su causa."""
from ck_trazas import *
from verificar_curvas import obtener,extraer,abrir
from scipy.sparse.csgraph import connected_components
from scipy.sparse import coo_matrix
THRESH=1.e-6
def cells(z,s,t):
 n,tit,br,c,row,v=z
 return n+'!'+c+str(row+s)+':'+c+str(row+t-1)
def input0(folder):
 data=obtener(folder/B);z=extraer(abrir(data)[0])
 m=[];y=[]
 for t in z:
  nm=t[1].split('(')[-1].split(')')[0]
  key=nm+'_'+t[2]
  age=int(nm.split('-')[-1].removesuffix('mo'))if '-'in nm else 9
  m.append(dict(hoja=t[0],area='corteza'if 'Cortex'in nm else 'hipocampo',mes=age,brazo=t[2],etiqueta=key,primera=t[3]+str(t[4])))
  y.append(np.asarray(t[5],float))
 m=pd.DataFrame(m);y=np.array(y)
 assert y.shape==(224,60) and np.isfinite(y).all()
 return m,y,z
def fits(y,starts,t):
 # Todas las parejas, mismo instante. Filtrar por cota necesaria del error cuadrático.
 pairs=[]
 for l in starts:
  x=y[:,l:l+t]
  mn=x.mean(axis=1)
  a=x-mn[:,None]
  norm=np.linalg.norm(a,axis=1)
  assert norm.min()>1e-4
  b=a/norm[:,None]
  # El criterio de residuo máximo implica SSE <= n * tolerancia².
  choose=abs(b@b.T)>=1.-max(1e-10,t*(THRESH/norm.min())**2)
  i,j=np.where(np.triu(choose,1))
  if not len(i):continue
  sc=(a[i]*a[j]).sum(axis=1)/norm[i]**2
  offset=mn[j]-sc*mn[i]
  delta=np.abs(x[j]-sc[:,None]*x[i]-offset[:,None])
  error=delta.max(axis=1)
  # Exigir el límite en ambas direcciones.
  vs=[abs(sc)>1e-9,error<THRESH,error<THRESH*abs(sc)]
  ok=np.logical_and.reduce(vs)
  pairs.extend([(q,r,l,l+t,s,o,e,int(np.equal(y[q,l:l+t],y[r,l:l+t]).sum()))for q,r,s,o,e in zip(i[ok],j[ok],sc[ok],offset[ok],error[ok])])
 return pd.DataFrame(pairs,columns=['i','j','ini','fin','pendiente','constante','max_residuo','exactos'])
def extend(a,m,z):
 t=a.copy()
 for col in ['i','j']:
  t[col+'_rango']=[cells(z[r],s,e)for r,s,e in zip(a[col],a.ini,a.fin)]
  t[col+'_grupo']=m.etiqueta.loc[a[col]].values
 ix=m.iloc[a.i].reset_index(drop=True);jx=m.iloc[a.j].reset_index(drop=True)
 for k in ['area','hoja','mes','brazo','etiqueta']:
  t['distinta_'+k]=ix[k]!=jx[k]
 return t
def dependence(a,mask,m):
 rows=[]
 for col in mask:
  ix=a[a.i.eq(col)|a.j.eq(col)]
  other=ix.i.values+ix.j.values-col
  rows.append(dict(etiqueta=m.at[col,'etiqueta'],curvas=len(ix),otro_grupo=int(any(m.etiqueta.iloc[other].ne(m.at[col,'etiqueta'])))))
 return pd.DataFrame(rows)
def components(n,a):
 A=coo_matrix((np.ones(len(a)),(a.i,a.j)),shape=(n,n))
 return connected_components(A,directed=False)[1]
def summarize(a,m,code):
 b=a.drop_duplicates(['i','j'])
 z=components(len(m),b)
 hit=np.unique(np.r_[b.i,b.j]);other=b[b.distinta_etiqueta]
 groups=len(hit)-len(set(z[hit]))
 return dict(ventana=code,pares=len(b),tramos=len(a),columnas=len(hit),grupos=len(set(z[hit])),exceso=groups,distintas_etiquetas=len(other),columnas_entre=len(set(other.i)|set(other.j)),entre_hojas=b.distinta_hoja.sum(),entre_regiones=b.distinta_area.sum(),entre_edades=b.distinta_mes.sum(),entre_brazos=b.distinta_brazo.sum(),exactas=(b.exactos==b.fin-b.ini).sum(),max_error=b.max_residuo.max())
def choose_one(a,b,y,c):
 # Un representante de cada componente global. Sin inferencia, solo los extremos de la media por columna.
 pools=[];fixed=[[],[]]
 for v in sorted(set(c[a|b])):
  u=c==v
  opts=[]
  for j,mask in enumerate([a,b]):
   for t in y[mask&u]:opts.append((1-j,j,float(t)))
  if (~(a|b)&u).any():opts.append((0,0,0.))
  if len(opts)==1:fixed[opts[0][1]].append(opts[0][2])
  else:pools.append(opts)
 x0,x1=map(len,fixed)
 assert x0+x1 or pools
 states={}
 for t0 in range(max(x0,1),int(a.sum())+1):
  for t1 in range(max(x1,1),int(b.sum())+1):
   q=sum(fixed[1])/t1-sum(fixed[0])/t0
   current={(x0,x1):(q,q)}
   for block in pools:
    next0={}
    for (n0,n1),(low,high)in current.items():
     for k,l,v in block:
      key=n0+k,n1+l
      if key[0]>t0 or key[1]>t1:continue
      z=next0.get(key,(np.inf,-np.inf))
      contribution=(l/t1-k/t0)*v
      next0[key]=(min(z[0],low+contribution),max(z[1],high+contribution))
    current=next0
   if (t0,t1)in current:states[(t0,t1)]=current[t0,t1]
 assert len(states)>0
 return dict(n0_min=min(k[0]for k in states),n0_max=max(k[0]for k in states),n1_min=min(k[1]for k in states),n1_max=max(k[1]for k in states),b_inf=min(k[0]for k in states.values()),b_sup=max(k[1]for k in states.values()))
def sensitivity(m,y,a,code):
 groups=components(len(m),a)
 degree=np.bincount(groups)[groups]
 rows=[]
 for (area,mes),v in m.groupby(['area','mes']):
  sub= (m.area==area)&(m.mes==mes)
  g=(sub&m.brazo.eq('VEH')).to_numpy();t=(sub&~m.brazo.eq('VEH')).to_numpy()
  h=g&(degree==1);k=t&(degree==1)
  change=(y[k].mean()-y[h].mean()) if k.sum()and h.sum()else np.nan
  result=choose_one(g,t,y,groups)
  assert result['b_inf']<=result['b_sup']
  rows.append(dict(area=area,edad=mes,filtro=code,n0=g.sum(),n1=t.sum(),b_todas=y[t].mean()-y[g].mean(),n0_quedan=h.sum(),n1_quedan=k.sum(),b_sin=change,**result))
 return pd.DataFrame(rows)
def other_scores(src):
 w=books(src)[1];g=read0(w,8,'Fig.5');s=read0(w,9,'Supp Fig.6');h=read0(w,12,'Fig.7')
 data=[]
 def add(z,r,c,n):
  v=series(z,r,c)
  for j,u in enumerate(v):data.append((n+'_'+str(j),u))
 for tag,tab,i,n,c in [('lp',g,2,5,1),('rec',g,10,5,1),('lpa',g,2,3,24),('reca',g,8,3,24),('inicio',s,2,5,24),('test',s,2,5,47),('inicio2',s,2,3,93),('test2',s,2,3,116),('lpc',h,2,2,24),('recc',h,7,2,24)]:
  for j in range(n):add(tab,i+j,c,tag+'_'+str(i+j))
 a=np.stack([u for _,u in data])
 tests=[]
 for meth,x in [('por_fila',a),('por_orden',np.sort(a,axis=1))]:
  for i,j in itertools.combinations(range(len(data)),2):
   p=x[i];q=x[j]
   w=np.column_stack([p,np.ones(len(p))]);s,b=np.linalg.lstsq(w,q,rcond=None)[0]
   tests.append(dict(metodo=meth,grupo1=data[i][0],grupo2=data[j][0],iguales=(p==q).sum(),r=np.corrcoef(p,q)[0,1],error=max(abs(q-(s*p+b)))))
 return pd.DataFrame(tests)
def run_screen(src,out):
 m,y,z=input0(src)
 vals=[];sensitivity_list=[]
 for num in (60,30,15,10):
  a=extend(fits(y,range(61-num),num),m,z)
  vals.append(summarize(a,m,'cualquiera_'+str(num)))
  end=a[a.fin==60]
  if num<60:vals.append(summarize(end,m,'ultimo_'+str(num)))
  save(a,out,'afin_'+str(num))
  if num in [60,10]:
   p=sensitivity(m,y[:,-10:].mean(axis=1),a,'cualquiera_'+str(num))
   sensitivity_list.append(p)
   if num==10:
    sensitivity_list.append(sensitivity(m,y[:,-10:].mean(axis=1),end,'ultimo_10'))
    save(end,out,'afin_ultimo10')
 result=pd.DataFrame(vals)
 q=pd.concat(sensitivity_list)
 o=other_scores(src)
 save(o,out,'afin_conducta');save(q,out,'afin_sensibilidad');save(result,out,'afin_resumen')
 return result,q,o
if __name__=='__main__':
 t,q,o=run_screen(Path('fuentes'),Path('res'))
 print(t.to_string(index=False))
 print(q[q.filtro=='ultimo_10'][['area','edad','b_todas','n0_quedan','n1_quedan','b_sin','b_inf','b_sup']].round(4).to_string(index=False))
 print(o.groupby('metodo').agg({'iguales':'max','error':'min','r':'max'}))
