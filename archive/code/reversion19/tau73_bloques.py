"""Independent parsing of blank delimiters in Prism, compatibility with paired fractions and S2K."""
from tau73_colas import *
from scipy.optimize import linear_sum_assignment
@lru_cache(None)
def readprism(name,k):
 with ZipFile(prism(F,name))as w:
  v=[json.loads(w.read(i))for i in w.namelist()if i.startswith('data/sheets/')and i.endswith('/sheet.json')]
  t,=[a['table']for a in v if a.get('title')=='Figure '+k]
  path='data/tables/'+t['uid']+'/data.csv'
  raw0=list(csv.reader(TextIOWrapper(BytesIO(w.read(path)),encoding='utf-8-sig',newline='')))
  return t,raw0
def split(name,k,j,r=0):
 t,rows=readprism(name,k)
 if t['format']=='grouped':
  width=t['replicatesCount']
  start=int('rowTitlesDataSet'in t)+j*width
  seq=rows[r][start:start+width];original=group(name,k,j,r)
 else:
  assert t['format']=='column'
  seq=[a[j]if j<len(a)else''for a in rows];original=c(name,k,j)
 values=[np.array(list(map(float,g)))for keep,g in itertools.groupby(seq,key=lambda x:bool(x.strip())) if keep]
 if len(original):assert np.array_equal(np.concatenate(values),original)
 else:assert not values
 return values
def read_burst():
 d=groups()
 info=[];allsets={};margins=[]
 for zone,idx,key in [('sup',0,'left'),('prof',1,'middle'),('ca1',None,'right')]:
  for stage in ['WT','antes','tras']:
   if zone=='prof'and stage=='tras':continue
   factor=0 if stage=='WT'else 1
   pre=split('S2','S2J_left',factor)if idx==None else split('2','2D',factor,idx)
   if stage=='WT' or zone=='prof':probes=pre
   else:
    probes=split('S7','S7H_left',int(stage=='tras'))if idx==None else split('6','6D_left',int(stage=='tras'))
   if stage=='antes':
    assert len(pre)==len(probes)and all(np.array_equal(a,b)for a,b in zip(probes,pre))
   v,frac=d[zone,stage]
   obs=np.array([np.mean(p>0)for p in probes]);assert len(obs)==len(frac) and np.array_equal(v,np.concatenate(probes))
   mu=np.array([p.mean()for p in probes])
   fits=[list(ix) for ix in itertools.permutations(range(len(obs)))if np.max(abs(obs[list(ix)]-frac))<5.001e-7]
   if not len(fits):print('Diferencia',zone,stage,frac,obs,flush=True)
   angle=np.max(abs(np.sort(obs)-np.sort(frac)))
   r=dict(zona=zone,etapa=stage,bloques=len(probes),celdas=len(v),ordenes_posibles=len(fits),mayor_error_ordenado=angle,
            coincide_rotacion_1=np.max(abs(np.roll(obs,1)-frac))<5.001e-7,coincide_directo=np.max(abs(obs-frac))<5.001e-7,
            media_raiz=mu.mean(),sd_raiz=mu.std(ddof=1))
   if stage!='tras':
    q=raw(F,'S2','S2K_'+key)[0].astype(float).to_numpy()[6]
    assert q[0]==10 and q[3+3*factor]==len(v)
    r.update(error_media=abs(q[1+3*factor]-mu.mean()),error_sd=abs(q[2+3*factor]-mu.std(ddof=1)))
   info.append(r);allsets[zone,stage]=probes,fits
   if zone in ['sup','ca1'] and stage in ['antes','tras']:
    assert len(fits)==1
    v,nd=summary_arrays(d,zone,stage)
    assert np.array_equal(np.array([[len(probes[i]),sum(probes[i]==0)]for i in fits[0]]),nd)
 out(info,'elli_separadores')
 print(pd.DataFrame(info).round(8).to_string(index=False),flush=True)
 return allsets
def get_ab(m,z):
 a,p=m[z,'antes'];b,q=m[z,'tras']
 assert len(p)==len(q)==1
 assert p[0]==q[0]
 return [(a[i],b[j])for i,j in zip(p[0],q[0],strict=True)]
def individual(m):
 w=[];s=[];modes=[];caps=[];raw_totals=[]
 for area in ['sup','ca1']:
  pp=get_ab(m,area)
  for j,(p,q)in enumerate(pp,1):
   for deg in [1,2]:
    x,y=p**deg,q**deg
    u,v=x[x>0],y[y>0]
    a,b=len(u)/len(x),len(v)/len(y)
    aa,bb=u.mean(),v.mean()
    c0,d0=(b-a)*(bb+aa)*.5,(bb-aa)*(b+a)*.5
    assert abs(y.mean()-x.mean()-(c0+d0))<1.e-10
    w.append(dict(area=area,orden=j,potencia=deg,n0=len(x),n1=len(y),positivas0=len(u),positivas1=len(v),fraccion0=a,fraccion1=b,
             media0=x.mean(),media1=y.mean(),condicional0=aa,condicional1=bb,mediana0=np.median(x),mediana1=np.median(y),
             mediana_positiva0=np.median(u),mediana_positiva1=np.median(v),parte_fraccion=c0,parte_condicional=d0))
   for delta in [0,.001,.005,.01,.02,.05]:
    miss,_=fail((p+5.00001e-7)**2,np.maximum(0,q-5.00001e-7)**2,delta)
    unavoidable=max(0,len(q)-len(p));maxshared=min(len(q),len(p))
    caps.append(dict(area=area,fila=j,pp=100*delta,n0=len(p),n1=len(q),max_pares=maxshared,
          min_exceso=miss,altas_minimas=unavoidable,pares_sin_suba=len(q)-miss,suben_si_maximo=miss-unavoidable))
  for delta in [0,.001,.005,.01,.02,.05]:
   b=pd.DataFrame([v for v in caps if v['area']==area and abs(v['pp']-100*delta)<.00001])
   raw_totals.append(dict(area=area,pp=100*delta,pares_sin_suba=b.pares_sin_suba.sum(),max_pares=b.max_pares.sum(),
           suben_si_maximo=b.suben_si_maximo.sum(),ratones_si_maximo=sum(b.suben_si_maximo>0),min_exceso=b.min_exceso.sum()))
 for (area,power),q in pd.DataFrame(w).groupby(['area','potencia'],sort=True):
  for key in ['fraccion','media','condicional','mediana','mediana_positiva']:
   a=q[key+'0'].to_numpy();b=q[key+'1'].to_numpy()
   s.append(dict(area=area,potencia=power,medida=key,**paired(a,b)))
  c=q.parte_fraccion.mean();i=q.parte_condicional.mean()
  y=q.media1-q.media0;assert np.isclose(y.mean(),c+i)
  modes.append(dict(area=area,potencia=power,media0=q.media0.mean(),media1=q.media1.mean(),delta=y.mean(),parte_fraccion=c,parte_condicional=i,
         peso_fraccion=c/(i+c),positiva_parte_fraccion=sum(q.parte_fraccion>0),positiva_parte_condicional=sum(q.parte_condicional>0)))
 p=pd.DataFrame(s);p['holm_diez']=p.groupby('potencia').p_signos.transform(holm)
 for name,rows in [('bloque_filas',w),('bloque_pares',p),('bloque_partes',modes),('bloque_cotas',caps),('bloque_total',raw_totals)]:
  out(rows,'elli_'+name)
 print(p.query('potencia==2')[['area','medida','antes','tras','delta','suben','p_signos','p_t','min_loo','max_loo']].round(5).to_string(index=False),flush=True)
 print(pd.DataFrame(modes).round(5).to_string(index=False),flush=True)
 print(pd.DataFrame(raw_totals).round(5).to_string(index=False),flush=True)
if __name__=='__main__':individual(read_burst())
