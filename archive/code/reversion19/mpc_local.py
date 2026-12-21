from sea_extreg import *
from sea_long import info,score_long
import itertools
from scipy import optimize
C0=['edad','mujer','placas','prof']
C1=C0+['NeuN']
HTREG=['ITG','STG','V1C']
METAB='MPC1 MPC2 PDHA1 PDHB DBT PAFAH1B3 S100B GRHPR NDUFS8 RPH3A MAP2 SYP NRN1 VGF PRKCG PRKCE OGDH ACO2 FH MDH2 VDAC1 VDAC2 DLST DLD DLAT PDHX PDP1 BCKDHA BCKDHB GCSH'.split()
@lru_cache(None)
def prep(stem='Lamp5'):
 block,_,labels=individual(stem)
 with h5py.File(SEA/'pseudobulk'/(stem+'.h5ad')) as a:
  for col in ['batch_vendor_name','expc_cell_capture','library_input_ng','sample_quantity_count']:block[col]=readcol(a['obs'],col)
 return block
def blockid(stem,reg,tech=None):
 te=tech or NREG[reg]
 b=prep(stem)
 v=b[b['Brain Region'].eq(reg)&b.method.eq(te)&~b.experiment_component_failed].copy()
 q=v.groupby(['id','batch_vendor_name']).n.sum().unstack().fillna(0.)
 q=q.div(q.sum(axis=1),axis=0)
 return q
@lru_cache(60)
def region(stem='Lamp5',reg='ITG',tech=None):
 q,m=row_e(stem,reg,tech)
 qc=qnp()[reg]
 q['crudo']=qc.AT8
 q['logAT8']=np.log1p(qc.AT8)
 q['raiz']=np.sqrt(qc.AT8)
 q['cuerpos']=np.log1p(1.e6*qc.nAT8)
 q['nRatio']=np.log((qc.nAT8+1e-6)/(qc.NeuN+1e-6))
 q['nlog']=np.log1p(1.e6*qc.NeuN)
 q['neun_ok']=q.NeuN.notna().astype(int)
 q['interaccion']=(q.AT8-q.AT8.mean())*q.neun_ok
 j=m.columns.intersection(METAB)
 t=m.div(q.suma_X,axis=0)*1.e6
 x=np.log2(t+.5)
 meta=info(x,m)
 use=meta.medida&meta.cuentas.ge(5)&~meta.index.isin(METAB)
 q['long5']=score_long(x,meta,use)
 q['M_umi']=m['MPC2'].copy()
 q['M_count']=np.log2(1+m.MPC2)
 q['M_cel']=np.log2((m.MPC2+.5)/q.n)
 q['M_good']=np.log2((m.MPC2+.5)/m[use.index[use]].sum(axis=1)*1.e6)
 q['M_med']=x.MPC2-x[use.index[use]].median(axis=1)
 q['M_otro']=np.log2(t.MPC2+.1)
 q['M_amplio']=np.log2(t.MPC2+2)
 q['M_mpc1']=x.MPC2-x.MPC1
 q['M_ref']=x[[s for s in ['ACO2','FH','MDH2','VDAC1','VDAC2','DLST','DLD','DLAT'] if s in x]].mean(axis=1)
 q['M_rel']=x.MPC2-q.M_ref
 q['M_PDH']=x[['PDHA1','PDHB','DLAT']].mean(axis=1)
 q['M_PDHrel']=x.MPC2-q.M_PDH
 q['M_doble']=(x.MPC2+x.MPC1)/2.
 q=q.join(x[j])
 te=tech or NREG[reg]
 b=prep(stem)
 keep=b['Brain Region'].eq(reg)&b.method.eq(te)&~b.experiment_component_failed
 v=b.loc[keep].copy()
 for col,new in [('library_input_ng','input'),('sample_quantity_count','cantidad')]:
  s=pd.to_numeric(v[col],errors='coerce')
  q[new]=(s*v.n).groupby(v.id).sum()/q.n
 h=blockid(stem,reg,tech).loc[q.index]
 q['lot']=h.idxmax(axis=1).astype('str')
 q['multiple']=(h>0.).sum(axis=1)>1
 return q
def huber(A,y):
 start=np.linalg.lstsq(A,y,rcond=None)[0]
 res=y-A@start
 scale=max(np.median(np.abs(res-np.median(res)))/.67449,1.e-9)
 return optimize.least_squares(lambda v:A@v-y,start,loss='huber',f_scale=1.345*scale).x[-1]
def estimates(d,x,y,cc):
 u=d[[x,y]+cc].replace([np.inf,-np.inf],np.nan).dropna()
 if len(u)<len(cc)+6:return None
 if (u.std()<1e-12).any():return None
 z=matrix(u,cc)
 X=np.c_[z,u[x].values-u[x].mean()]
 if np.linalg.matrix_rank(X)<len(cc)+2:return None
 P=X@np.linalg.pinv(X)
 if np.diag(P).max()>.999:return None
 res=regress(u,x,y,cc)
 rr=u.rank()
 try:rank=regress(rr,x,y,cc)
 except AssertionError:rank={'r':np.nan,'p':np.nan}
 h=huber(X,u[y].values)
 return res|dict(robusta=h,r_rangos=rank['r'],p_rangos=rank['p'],gl=len(u)-len(cc)-2)
def run():
 d=region().copy()
 d['edad2']=(d.edad-d.edad.mean())**2;d['pertenece']=d.act.eq(1)
 d['MPC1x']=(d.MPC1-d.MPC1.mean())*(d.AT8-d.AT8.mean())
 d['nrel']=np.log(d.n/sum([region(a,'ITG').n.fillna(0).reindex(d.index,fill_value=0) for a in STEMS]))
 d['m_prop']=np.log(d.n/(d.n+region('Pvalb').n+region('Vip').n+region('Sst').n))
 hist=d[d.neun_ok.eq(1)].copy();no=d[d.neun_ok.eq(0)].copy()
 out=[];counts=[];special=[]
 for tag,g in [('todas',d),('con',hist),('sin',no)]:
  for f in ['edad','mujer','act','AT8','crudo','placas','pmi','adnc','braak','derecho','demencia','prof','ln','rin','MPC2','MPC1','M_umi','balance','gex_cel','n']:
   z=g[f].dropna()
   counts.append(dict(muestra=tag,campo=f,n=len(z),media=z.mean(),sd=z.std(),mediana=z.median(),p25=z.quantile(.25),p75=z.quantile(.75)))
 configs={'todas':d,'con':hist,'sin':no,'no_extremos':d[d.AT8.between(*d.AT8.quantile([.05,.95]))],
 'sin_expresion_extrema':d[d.MPC2.between(*d.MPC2.quantile([.05,.95]))],'100nu':d[d.n>=100],'150nu':d[d.n>=150],
 '200nu':d[d.n>=200],'lesion':d[d.adnc>=2],'altoBraak':d[d.braak>=5],'ACT':d[d.act==1],'sin_demencia':d[d.demencia==0],'demencia':d[d.demencia==1]}
 for tag,g in configs.items():
  for label,c in [('nada',[]),('min',['placas','prof']),('base',C0),('densidad',C1)]:
   if label=='densidad' and tag=='sin':continue
   v=estimates(g,'AT8','MPC2',c)
   if v:out.append(dict(muestra=tag,modelo=label,exposicion='AT8',senal='MPC2',controles=','.join(c),**v))
 for tag,g,c in [('todas',d,C0),('con',hist,C1),('con_sin_ajuste',hist,C0)]:
  for option,extra in [('anatomia',['derecho','rel_itg']),('estudio',['act']),('edad2',['edad2']),('lesion',['braak','cerad']),('otros',COP_SEA),
    ('calidad',['balance','gex_cel','ln']),('longitud',['long5']),('cantidad',['input','cantidad']),('nucleos',['ln']),('nrel',['nrel']),('m_prop',['m_prop']),
    ('compuesto',['ln','balance','gex_cel','long5','rinlocal','pmi']),('completo',['balance','gex_cel','ln','rinlocal','pmi','derecho','rel_itg','braak','cerad','act']),
    ('MPC1',['MPC1']),('mito',['M_ref']),('PDH',['M_PDH']),('ajusta_RIN',['rinlocal','pmi']),('genetica',['APOE4']),('clinico',['demencia'])]:
   v=estimates(g,'AT8','MPC2',c+extra)
   if v:out.append(dict(muestra=tag,modelo=option,exposicion='AT8',senal='MPC2',controles=','.join(c+extra),**v))
  for x,y in [('AT8',y) for y in ['MPC1','M_umi','M_count','M_cel','M_good','M_med','M_otro','M_amplio','M_mpc1','M_rel','M_ref','M_PDH','M_PDHrel','M_doble']]+[(x,'MPC2') for x in ['crudo','logAT8','raiz','cuerpos','nRatio']]:
   v=estimates(g,x,y,c)
   if v:out.append(dict(muestra=tag,modelo='otra_medida',exposicion=x,senal=y,controles=','.join(c),**v))
  if tag=='con':
   v=estimates(g,'AT8','MPC2',C0+['nlog'])
   out.append(dict(muestra=tag,modelo='NeuN_log',exposicion='AT8',senal='MPC2',controles=','.join(C0+['nlog']),**v))
 for name,c in [('presencia',C0+['neun_ok']),('interaccion',C0+['neun_ok','AT8'])]:
  x='interaccion' if name=='interaccion' else 'AT8'
  out.append(dict(muestra='todas',modelo=name,exposicion=x,senal='MPC2',controles=','.join(c),**estimates(d,x,'MPC2',c)))
 for tag,g,c in [('todas',d,C0),('con',hist,C1),('sin',no,C0)]:
  base=regress(g,'AT8','MPC2',c)
  for n in [1,2]:
   ok=[]
   for ix in itertools.combinations(range(len(g)),n):
    t=g.drop(index=g.index[list(ix)])
    u=regress(t,'AT8','MPC2',c)
    ok.append([u[k] for k in ('r','b','p')])
   a=np.array(ok)
   if n==1:assert np.allclose([a[:,1].min(),a[:,1].max()],[base['omite_min'],base['omite_max']])
   special.append(dict(muestra=tag,quita=n,n=len(ok),r_min=a[:,0].min(),r_max=a[:,0].max(),b_min=a[:,1].min(),b_max=a[:,1].max(),p_max=a[:,2].max(),p05=(a[:,2]<.05).sum()))
 a=pd.DataFrame(out);b=pd.DataFrame(special)
 save(a,'mpc_local');save(counts,'mpc_muestra');save(b,'mpc_omite')
 print(report(a.query("muestra in ['todas','con','sin'] and modelo in ['base','densidad','compuesto','interaccion','anatomia','mito','MPC1']"),'muestra modelo n r b robusta r_rangos p p_ols mejora',5))
 print(report(b,None,5))
if __name__=='__main__':run()
