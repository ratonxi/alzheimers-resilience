"""Verificación del XLSX por XML y sensibilidad al enlace desconocido entre subunidades."""
from auditar_vesiculas import *
from xml.etree import ElementTree as ET
import zipfile,re,math
from scipy.special import comb
def xlsx2(p):
 out=[]
 # Solo celdas numéricas, sin extraer nombres ni valores de texto individuales.
 with zipfile.ZipFile(p)as z:
  wb=ET.fromstring(z.read('xl/workbook.xml'))
  filelist=ET.fromstring(z.read('xl/_rels/workbook.xml.rels'))
  links={s.attrib['Id']:s.attrib['Target'] for s in filelist}
  for i,node in enumerate(wb.findall('.//{*}sheet')):
   k=next(v for k,v in node.attrib.items()if k.endswith('}id'))
   u=links[k].lstrip('/')
   path=u if 'xl/'in u else 'xl/'+u
   table=ET.fromstring(z.read(path));q={}
   for t in table.findall('.//{*}c'):
    if t.attrib.get('t','n')!='n':continue
    e=t.find('{*}v')
    if e is None or e.text is None:continue
    assert t.find('{*}f')is None
    col,row=re.fullmatch(r'([A-Z]+)(\d+)',t.attrib['r']).groups()
    number=0
    for ch in col:number=26*number+ord(ch)-64
    q[int(row)-1,number-1]=float(e.text)
   out.append(q)
 return out
def verify(root,t,out):
 p=root/NAME
 if not p.exists():p=root/NAME.split('__')[1]
 tables=xlsx2(p);checks=[]
 assert len(tables)==len(t)
 off={};calc={}
 for j,z in enumerate(tables):
  # La librería elimina el área vacía al principio de algunas hojas.
  x=arr(t[j])
  ok=False
  for i in range(8):
   for c in range(8):
    dx=[(a-i,b-c) for a,b in z]
    if min(v[0]for v in dx)<0 or min(v[1]for v in dx)<0 or max(v[0]for v in dx)>=len(x) or max(v[1]for v in dx)>=len(x[0]):continue
    error=np.abs(np.array([x[a,b]for a,b in dx])-np.array(list(z.values())))
    if np.isfinite(error).all()and error.max()<1.e-10 and len(z)==np.isfinite(x).sum():
     ok=True;off[j]=(i,c);break
   if ok:break
  assert ok,(j,len(z),np.isfinite(x).sum())
  checks.append(dict(hoja=j,celdas=len(z),desvio=max(error),filas=i,columnas=c))
  arr0=np.full_like(x,np.nan)
  for a,b in z:arr0[a-i,b-c]=z[a,b]
  calc[j]=arr0
 put(checks,'lector_xml',out)
 print('Coincidencia XML',sum(len(z)for z in tables),'celdas numéricas. Máximo',max(v['desvio']for v in checks))
 a=calc[4][2:16,-2:];idx=np.isfinite(a[:,1]);b=a[idx]
 Y=b[:,0];Z=b[:,1];v=(np.arange(14)>=7)[idx]
 # Segundo cálculo exacto. Agotar las 6! × 7! reasignaciones usando un producto exterior.
 r=[];m=[]
 for g in [False,True]:
  u=Y[v==g];w=Z[v==g];u=u-u.mean();w=w-w.mean()
  r.append(np.array([np.dot(u,f)for f in itertools.permutations(w)]))
  m.append(np.dot(u,w))
 p=int((abs(r[0][:,None]+r[1][None,:])>=abs(sum(m))-1.e-10).sum())
 assert p==2283000
 vals=calc[0][2:16,-1]
 mean0=math.fsum(vals[:7])/7;mean1=math.fsum(vals[7:])/7
 d=mean1-mean0
 cnt=sum(abs((sum(vals)-2*sum(q))/7)>=abs(d)-1.e-11 for q in itertools.combinations(vals,7))
 assert cnt==84
 signs=calc[22][2:16,-3:]
 assert np.count_nonzero(signs[:,0]<signs[:,1])==2 and np.allclose(abs(signs[:,0]-signs[:,1]),signs[:,2])
 print('Actividad 84 de 3432. MMSE 2283000 de 3628800. Dos valores absolutos confirmados.')
def highbound(tag,sub,A,B):
 # Cada fila de A o B representa la lectura log2 de una subunidad, con el signo y el peso del contraste.
 # La desigualdad de reordenamiento maximiza la varianza del agregado si todas las filas van en el mismo orden.
 a,b=[np.sort(q,axis=1).sum(axis=0) for q in [A,B]]
 assert all(np.isfinite(u).all()for u in [A,B])
 alpha=np.sqrt(np.var(a,ddof=1)/len(a)+np.var(b,ddof=1)/len(b))
 d=b.mean()-a.mean()
 def fixed(s,t):
  return np.sqrt(np.var(s.sum(axis=0),ddof=1)/s.shape[1]+np.var(t.sum(axis=0),ddof=1)/t.shape[1])
 use=fixed(A,B)
 p=2*stats.t.sf(abs(d/alpha),min(len(a),len(b))-1)
 radius=stats.t.ppf(.975,min(len(a),len(b))-1)*alpha
 assert use<=alpha+1.e-12
 return dict(especie=tag,perfil=sub,n0=len(a),n1=len(b),delta_log2=d,error_por_fila=use,error_cota=alpha,p_cota_t=p,cambio=100*np.expm1(d*np.log(2)),li=100*np.expm1((d-radius)*np.log(2)),ls=100*np.expm1((d+radius)*np.log(2)))
def contrasts(tab,out):
 rows=[]
 for k,lab in [(2,'humano'),(10,'raton')]:
  X=arr(tab[k][3:])[:,1:]
  A=np.log2(X[:,::2].T);B=np.log2(X[:,1::2].T)
  if k==10:
   assert np.isnan(B[:,-1]).all()
   B=B[:,:-1]
  assert A.shape[0]==B.shape[0]==9 and np.isfinite(A).all()and np.isfinite(B).all()
  for name,k1,k2 in [('D_otrasV1',[3],[0,1,2,4,5]),('D_A',[3],[0]),('D_V0',[3],[6,7,8]),('D_resto',[3],[0,1,2,4,5,6,7,8]),('V1_V0',list(range(6)),[6,7,8]),('sinD_V0',[0,1,2,4,5],[6,7,8]),('A_otrasV1',[0],[1,2,3,4,5])]:
   def weigh(M):return np.vstack((M[k1]/len(k1),-M[k2]/len(k2)))
   rows.append(highbound(lab,name,weigh(A),weigh(B)))
 q=pd.DataFrame(rows);q['holm14']=holm(q.p_cota_t)
 print(q[q.perfil.isin(['D_otrasV1','D_A','D_resto','V1_V0'])][['especie','perfil','cambio','li','ls','p_cota_t','holm14']].round(5).to_string(index=False))
 put(q,'cotas',out)
def run():
 p=argparse.ArgumentParser()
 p.add_argument('--entradas',type=Path,default=Path('fuentes'))
 p.add_argument('--salida',type=Path,default=Path('recalculo'))
 a=p.parse_args()
 t=source(a.entradas)
 verify(a.entradas,t,a.salida);contrasts(t,a.salida)
if __name__=='__main__':run()
