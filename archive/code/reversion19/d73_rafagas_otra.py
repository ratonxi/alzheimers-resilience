from d73_rafagas import delayed,score,groupstats
from d73_verificar_otra import core,key
from d73_base import *
def delayed4(q):
 l,r,use,match,truth,items,cat=core(q)
 indices=np.flatnonzero(match&use)
 orig=np.flatnonzero(l)[pd.Index(items[l]).get_indexer(items[indices])]
 assert np.all(items[indices]==items[orig])and truth[indices].all()
 assert (cat[orig]==cat[indices]).all()
 a=q['response_value'][indices]
 assert np.isin(a,np.arange(31,37)).all()
 return pd.DataFrame(dict(salida=q['stim_on_time'][orig],indice=indices,vez=orig,pos=1,clase=cat[indices],prueba=0,inmediata=0,
   carga=1,acierto=(a>=34).astype(int),alta=(a==36).astype(int),posterior=q['stim_on_time'][indices]))
def response(q,d,start,end):
 v=trains(q);active=areas(q)
 b=d.salida.to_numpy()
 records=[];seen=[];xx=[]
 for ix,z in enumerate(v):
  if active[ix] not in REG:continue
  t=np.sort(z);e=quality(z)['depurar']
  left=t.searchsorted(b+start);right=t.searchsorted(b+end)
  m=(right-left).astype(int)
  if m.std()>0:
   xx.append(np.column_stack([m,np.repeat(ix,len(m)),np.arange(len(m)),np.repeat(REG.index(active[ix]),len(m))]))
  for j in np.flatnonzero(m>=2):
   obs=t[left[j]:right[j]];g=np.round(np.diff(obs)*1.e3,8)
   hit=(g>=1.5)&(g<10.)
   short=int(hit.any())
   records.append((ix,j,active[ix],e,len(obs),short,int(((g>=1.5)&(g<6.)).any()),int(((g>=1.5)&(g<15.)).any()),int(((g>=2.)&(g<10.)).any()),
     int(((g>=20.)&(g<30.)).any()),int(((g>=50.)&(g<60.)).any()),int((hit[1:]&hit[:-1]).any()),np.sum(obs-b[j]<(start+end)/2)))
 s=pd.DataFrame(records,columns='unidad ix region excluir eventos r10 r6 r15 r2 c20 c50 t3 n2'.split())
 if not xx:return None,None
 return s.join(d,on='ix',validate='m:1'),pd.DataFrame(np.vstack(xx),columns='eventos unidad ix zona'.split()).join(d,on='ix',validate='m:1')
def groups(n,q):
 if n!='000004':return False
 return len(q['pic'][q['stim_phase']=='learn'])==100
def velocity(t,extra):
 a=t.groupby(['unidad','carga','prueba']+extra)
 x=t.eventos.to_numpy(float);y=t.acierto.to_numpy(float)
 u=x-a.eventos.transform('mean').to_numpy(float);w=y-a.acierto.transform('mean').to_numpy(float)
 if len(w)<=1:return
 denom=w@w
 if denom<1.e-10:return
 return dict(b=u@w/denom,unidades=t.unidad.nunique(),imagenes=t.indice.nunique(),n=len(t))
def analysepair(n,i,h,q,meta):
 d=delayed4(q)if n=='000004'else delayed(n,q)
 rows=[];v=[]
 for start,end,tab in [(.2,1.,'completa'),(.2,.8,'hasta800'),(.2,.6,'hasta600')]:
  s,m=response(q,d,start,end)
  if s is None:continue
  for zone in REG:
   t=s[s.region==zone]
   common=dict(datos=n,ses=i,per=h,region=zone)
   for e in [[],['clase']]:
    r=velocity(m[m.zona==REG.index(zone)],e)
    if r:v.append(dict(**common,ventana=tab,categoria=bool(e),**r))
   if not len(t):continue
   def add(label,t=t,**kwargs):
    a=score(t,**kwargs)
    if a:rows.append(dict(**common,tarea='diferida',tipo=label,**a))
   add(tab)
   if tab!='completa':continue
   add('limpias',t[t.excluir==0]);add('categoria',extra=['clase']);add('mitades',extra=['n2'])
   add('alta',y='alta');add('unica',t[t.prueba==0])
   if n=='000004' and groups(n,q) and not meta:add('estricta')
   for k in ['r6','r15','r2','c20','c50','t3']:add(k,x=k)
 return rows,v
def main():
 b=[];v=[];counts=[];target='000004'
 overlaps={}
 for i,h,q in ids(target):
  for z in trains(q):overlaps.setdefault(key(z),[]).append(i)
 bad={j for z in overlaps.values() if len(z)>1 for j in z}
 for n in [DATA[0],target]:
  for i,h,q in ids(n):
   z,r=analysepair(n,i,h,q,i in bad);b.extend(z);v.extend(r)
  print(n,len(b),len(v),flush=True)
 x=pd.DataFrame(b);d=pd.DataFrame(v)
 y=pd.read_parquet(C/'resultados_rafagas.parquet').query("tarea=='diferida' and tipo=='base'").sort_values(['ses','region'])
 a=x.query("datos=='001187' and tipo=='completa'").sort_values(['ses','region'])
 for k in ['ses','per','b','n','imagenes','unidades','mixtas']:assert np.allclose(a[k],y[k]),k
 r=groupstats(x)
 save(r,'rafagas_comparacion')
 print(r.query('tipo in ["completa","estricta","unica","mitades","alta"]')[['datos','region','tipo','personas','unidades','imagenes','media','li','ls','mediana','positivas','p','holm','pesada']].round(5).to_string(index=False))
 rows=[]
 for scope,t in d.groupby(['datos','region','ventana','categoria']):
  n,z,w,e=scope
  rows.append(dict(datos=n,region=z,ventana=w,categoria=e,**est(t.groupby('per').b.mean().to_numpy()),sesiones=len(t),unidades=t.unidades.sum(),imagenes=t.imagenes.sum()))
 w=pd.DataFrame(rows);w['holm']=w.groupby('datos').p.transform(adjust)
 save(w,'tasa_memoria')
 print(w.query('ventana=="completa" and categoria==True')[['datos','region','media','li','ls','p','holm']].round(6).to_string(index=False))
if __name__=='__main__':main()
