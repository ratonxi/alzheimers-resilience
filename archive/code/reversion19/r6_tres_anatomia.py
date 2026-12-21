from r6_tres_sea import *
from math import comb
from itertools import combinations
DEM=['edad','mujer']
def covpart(x,y,covar,k='cortical',extra=(),B=9999):
 # Descomponer el producto cruzado tras edad y sexo. Escala única dentro de cada remuestreo.
 blocks=[['braak','cerad'],['derecho'],[k],['inferior']]+[[j]for j in extra]
 cc=DEM+sum(blocks,[])
 col=[covar,y]+cc
 v=x[col].dropna().to_numpy(float)
 n=len(v);v=(v-v.mean(0))/v.std(0)
 rng=np.random.default_rng(12874);ix=rng.integers(n,size=(B,n))
 u=v[np.vstack((np.arange(n),ix))];u-=u.mean(1,keepdims=True)
 W=(u.transpose(0,2,1)@u)/n
 # Se requieren covariables de rango completo. Separar remuestreos problemáticos.
 ok=np.linalg.eigvalsh(W[:,2:,2:])[:,0]>1.e-9
 assert ok[0];W=W[ok]
 z={};cor={}
 for size in range(len(blocks)+1):
  for key in combinations(range(len(blocks)),size):
   ii=[col.index(j) for j in DEM+sum([blocks[i]for i in key],[])]
   P=W[:,ii,:];part=W[:,:2,:2]-W[:,:2,ii]@np.linalg.solve(P[:,:,ii],P[:,:,:2])
   den=np.sqrt(part[:,0,0]*part[:,1,1])
   if not key:base=den
   z[frozenset(key)]=part[:,0,1]/base
   cor[frozenset(key)]=part[:,0,1]/den
   r=regress(x[col].dropna(),covar,y,[col[i]for i in ii])
   assert abs(r['r']-cor[frozenset(key)][0])<1.e-9
 empty=frozenset();full=frozenset(range(len(blocks)))
 o={'inicio':z[empty],'fin':z[full],'reduccion':z[empty]-z[full],'r_final':cor[full]}
 total=np.zeros(len(W))
 for j,b in enumerate(blocks):
  term='+'.join(b)
  shap=sum((a-z[k|{j}])/(len(blocks)*comb(len(blocks)-1,len(k)))for k,a in z.items() if j not in k)
  total+=shap
  o['reparto_'+term]=shap;o['solo_'+term]=z[empty]-z[frozenset([j])];o['ultimo_'+term]=z[full-{j}]-z[full]
 assert np.allclose(total,o['reduccion'])
 return [dict(parte=k2,n=n,B=len(a)-1,descartados=int((~ok).sum()),valor=a[0],li=np.quantile(a[1:],.025),ls=np.quantile(a[1:],.975),frac_pos=np.mean(a[1:]>0))for k2,a in o.items()]
def define():
 z=prepare('L23-IT',TRIO)
 for ix in [1,2]:
  for (a,tech),(q,y) in observed(z,which=ix).items():
   if tech==MULTI or '-'in a:continue
   yield a,tech,'directa' if ix==1 else 'subtipo',join0(q.join(y)).join(metadata())
def relation(d,pred,target,adj):
 t=d[list(dict.fromkeys([target,pred]+adj))].dropna()
 if len(t)<len(adj)+6:return None
 c=[j for j in adj if t[j].nunique()>1]
 try:r=regress(t,pred,target,c)
 except AssertionError:return None
 try:rank=regress(t.rank(),pred,target,c)['r']
 except AssertionError:rank=np.nan
 return dict(**r,r_rangos=rank,controles='|'.join(c))
def models(d):
 act=d[d.act==1];res=act.dropna(subset=['inferior']);les=d[d.estudio];hi=d[d.con_mri]
 yield 'act',act,DEM
 yield 'mri',res,DEM
 yield 'mri_lesion',res,BASE_SEA
 yield 'mri_lado',res,BASE_SEA+['derecho']
 yield 'mri_corteza',res,ANAT[:-1]
 yield 'mri_final',res,ANAT
 yield 'mri_solo_ITG',res,BASE_SEA+['derecho','inferior']
 yield 'mri_fuera',res,BASE_SEA+['derecho','fuera_ITG']
 yield 'mri_final_fuera',res,BASE_SEA+['derecho','fuera_ITG','inferior']
 yield 'mri_tau',res,ANAT+['tau_r']
 yield 'mri_calidad',res,ANAT+['rin','ph','pmi','prof9']
 yield 'mri_sinSA',res[res.sa.eq(0)],ANAT
 yield 'mri_izq',res[res.derecho.eq(0)],ANAT
 yield 'mri_der',res[res.derecho.eq(1)],ANAT
 yield 'lesion',les,BASE_SEA
 yield 'int_alta',hi,BASE_SEA
 yield 'int_alta_cort',hi,ANAT[:-1]
 yield 'int_alta_final',hi,ANAT
def mri(d,cl='L23-IT',prof='prof9'):
 for name,c in [('edad',DEM+['derecho']),('lesion',BASE_SEA+['derecho']),('tau',BASE_SEA+['derecho','tau_r']),('calidad',BASE_SEA+['derecho','tau_r','rin','pmi','ph',prof])]:
  for m in ['inferior','cortical','fuera_ITG','relativo','medio','superior','hipocampo']:
   y=m if m!='relativo'else 'inferior'
   cc=c+(['fuera_ITG'] if m in ['relativo','hipocampo']else ['cortical']if m in ['medio','superior']else [])
   for score in ['cociente','media']+TRIO if cl=='L23-IT' else ['cociente']:
    u=relation(d,score,y,cc)
    if u:yield dict(clase=cl,modelo=name,senal=score,variable=m,**u)
def main():
 rows=[];sec=[];pieces=[]
 for a,t,e,d in define():
  key=dict(region=a,tecnica=t,escala=e)
  for k,s,cc in models(d):
   for y in ['memoria','casi']:
    for g in ['cociente','media']+TRIO:
     v=relation(s,g,y,cc)
     if v:rows.append(dict(**key,modelo=k,variable=y,senal=g,**v))
  sec.extend(dict(**key,**row)for row in mri(d))
  if e=='directa'and a in ['MTG','ITG']:
   for c,z in [('cortical',()),('fuera_ITG',()),('fuera_ITG',('tau_r',))]:
    y='memoria'if a=='MTG'else 'casi'
    vals=covpart(d[d.act.eq(1)],y,'cociente',c,z)
    pieces.extend(dict(**key,variable=y,corteza=c,tau=int(len(z)>0),**r)for r in vals)
   print(a,'ok',flush=True)
 x=pd.DataFrame(rows);z=pd.DataFrame(sec);q=pd.DataFrame(pieces)
 for v,name in [(x,'etapas'),(z,'volumen'),(q,'reparto')]:
  if 'p'in v:v['q_todas']=bh(v.p)
  save(v,'r6_tres_'+name)
 keep=(x.escala=='directa')&x.senal.eq('cociente')&(((x.region=='MTG')&x.variable.eq('memoria'))|((x.region=='ITG')&x.variable.eq('casi')))
 print(report(x[keep&x.modelo.isin(['act','mri','mri_lesion','mri_corteza','mri_final','mri_fuera','int_alta'])],'region modelo n r b p mejora',4))
 print(report(q[q.parte.str.startswith('reparto')&q.corteza.eq('cortical')],'region parte n valor li ls',4))
 print(report(z[z.escala.eq('directa')&z.senal.eq('cociente')&z.modelo.eq('lesion')&z.variable.isin(['relativo','cortical'])],'region variable n r p q_todas',4))
if __name__=='__main__':main()
