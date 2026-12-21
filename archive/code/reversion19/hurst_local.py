from hurst_prueba import *
from uw_datos import REGIONS,book,single
import json
def sequence(k):
 return json.loads((F/('uniprot_'+k+'.json')).read_bytes())['sequence']['value']
def table_fragments(how='Chicago'):
 app=sequence('P05067');tau=sequence('P10636-8')
 if how=='Chicago':
  d=profile()
  d['main']=d.uso
  t=scan()
  z=t[t.Confidence.eq('High')&(~t.Modifications.str.contains('Oxidation|Deamidated|Acetyl'))]
  z=z[z['Master Protein Accessions'].str.contains(r'P05067|P10636',na=False)]
  q=qq(z)
  z=z.assign(symbol=z['Master Protein Accessions'].str.contains('P05067').map({True:'APP',False:'MAPT'}))
  x=np.log2(q)
 else:
  from uw_nerve import merged
  d,xx,ww=merged(how);d=d.copy()
  d['main']=d.alta
  r=REGIONS[how]
  a=pd.read_csv(C/('uw_'+r+'-pepGrp.batchadj.csv'),index_col=0)
  a=a.loc[a.index.str.contains(r'\|P05067\|A4$|\|P10636\|TAU$')].copy()
  tbl=book()[list(REGIONS).index(how)]
  ids=pd.DataFrame(tbl[1:],columns=tbl[0])['Sample Label']
  x=a[ids].T.replace(0,np.nan).reset_index(drop=True)
  z=pd.DataFrame(dict(Sequence=[re.sub(r'\[.+?\]','',s.split(' @ ')[0]) for s in a.index],
                      symbol=['APP' if 'P05067' in s else 'MAPT' for s in a.index]),index=a.index)
 m=d.main
 z['inicio']=[(app if k=='APP' else tau).find(s)+1 for k,s in zip(z.symbol,z.Sequence)]
 z['fin']=z.inicio+z.Sequence.str.len()-1
 z['n']=x.loc[m].count().reindex(z.index)
 z['m']=m.sum();z['fraccion']=z.n/z.m
 z['id_segmento']=z.symbol.str[0]+z.inicio.astype(str)
 z=z[z.inicio.gt(0)]
 # For an identical start prefer higher coverage, then the shorter tryptic peptide.
 z=z.sort_values(['fraccion','fin'],ascending=[False,True]).drop_duplicates('id_segmento')
 x=x[z.index];x.columns=z.id_segmento.values
 return d,x,z
def series(d,x,z,how='Chicago'):
 u=z[z.fraccion.eq(1)]
 g=pd.DataFrame(index=d.index)
 aux={}
 def average(nm,fields,min_k=1):
  a=[k for k in fields if k in x]
  aux[nm]=','.join(a)
  if len(a)<min_k:return
  g[nm]=x[a].mean(axis=1,skipna=False)
 average('APPfuera',u[u.symbol.eq('APP')&(u.fin<672)].id_segmento,2)
 average('APPdentro',['A677','A688'],2)
 average('APP17solo',['A688'])
 average('tauN',u[u.symbol.eq('MAPT')&(u.fin<150)].id_segmento,2)
 average('tauC',u[u.symbol.eq('MAPT')&(u.inicio>=386)].id_segmento,1)
 average('tauM',u[u.symbol.eq('MAPT')&u.inicio.between(243,368)].id_segmento,2)
 average('tau354',['M354'])
 average('tauCentro',['M306','M354'],2)
 average('tau306',['M306'])
 average('tauResto',u[u.symbol.eq('MAPT')&(u.fin<300)&(u.inicio>=150)].id_segmento,1)
 average('tauMedia',u[u.symbol.eq('MAPT')].id_segmento,4)
 if how=='Chicago':
  ix=g.index
  g=g.sub(d.med,axis=0)
  std=g.loc[d.ref].copy();std.index=d.loc[d.ref,'lote']
  r=std.loc[d.lote].copy();r.index=ix
  g=g-r
  assert abs(g.APPdentro-d.AB_gis).dropna().max()<1.e-7
  assert abs(g.tau354-d.TauSeg_gis).dropna().max()<1.e-7
 else:
  assert abs(g.APP17solo-d.APP17).dropna().max()<1.e-7 and abs(g.tau354-d.TauSeg).dropna().max()<1.e-7
 for nm,a,b in [('ab_rel','APPdentro','APPfuera'),('ab17_rel','APP17solo','APPfuera'),('tau_rel','tau354','tauN'),
                ('tau_cor','tauCentro','tauN'),('tauM_rel','tauM','tauN'),('tauC_rel','tau354','tauC'),
                ('tau306_rel','tau306','tauN'),('tau_neg','tauResto','tauN')]:
  if a in g and b in g:g[nm]=g[a]-g[b]
 for col in g:aux.setdefault(col,'')
 return d.join(g),g.columns.tolist(),aux
def getlocal(how='Chicago'):
 d,x,z=table_fragments(how)
 return series(d,x,z,how)
def gridlocal():
 for key,adj in [('sin',[]),('APP',['APPdentro']),('tau',['tau354']),('directo',['APPdentro','tau354']),
      ('segmento_ab',['ab_rel']),('segmento_tau',['tau_rel']),('segmentos',['ab_rel','tau_rel']),
      ('nucleo',['ab_rel','tau_cor']),('microtubulos',['ab_rel','tauM_rel']),('c_terminal',['ab_rel','tauC_rel']),
      ('tau_media',['APPdentro','tauMedia']),('referencias',['APPdentro','APPfuera','tau354','tauN']),
      ('componentes',['APPdentro','APPfuera','tauCentro','tauN','tauC'])]:
  yield key,adj
def cleanfit(a,feat,key='libre',lot=True):
 u=a.dropna(subset=[key]+feat).copy()
 if lot:u=mix(u,key)
 terms=[i for i in feat if i!='slot']
 X=covars(u,(['lote'] if lot else [])+terms)
 if 'slot' in feat:X=full_rank(np.column_stack([X,pd.get_dummies(u.slot,dtype=float)]))
 n=len(u)
 if n<=X.shape[1]+4:return None
 w=u[key].values
 M=np.c_[X,w]
 if np.linalg.matrix_rank(M)!=M.shape[1]:return None
 if np.max((M*np.linalg.pinv(M).T).sum(axis=1))>.995:return None
 frac=np.linalg.norm(w-X@np.linalg.pinv(X)@w)**2/(n*w.var())
 return u,X,frac
def fit_block(frame,feat,keys,key='libre',lot=True):
 q=cleanfit(frame.dropna(subset=keys),feat,key,lot)
 if q is None:return []
 u,X,frac=q
 y=u[keys].values;w=u[key].values
 r=run_matrix(y,w,X)
 return [dict(senal=name,n=len(u),n1=w.sum(),n0=len(u)-w.sum(),lotes=u.lote.nunique() if lot else np.nan,
       fraccion=frac,**routine(r.iloc[j],name)) for j,name in enumerate(keys)]
def describe(d,keys,aux):
 a,b,h=pairs(d)
 rows=[];co=[];sens=[]
 for zona,t in [('BA37',a),('BA6',b),('BA37-BA6',h)]:
  for k in keys:
   rr=fit_block(t,[],[k])
   for rec in rr:rows.append(dict(zona=zona,segmentos=aux.get(k,''),**rec))
  for tag,adj in gridlocal():
   if not set(adj)<=set(keys):continue
   for r in fit_block(t,adj,['NRN1','PRE','R_PRE','R_AMPA','N2N1']):co.append(dict(zona=zona,modelo=tag,**r))
   for r in fit_block(t,adj+['PRE'],['NRN1']):co.append(dict(zona=zona,modelo=tag,**{**r,'senal':'A_PRE'}))
   if tag not in ['sin','directo','segmentos']:continue
   for sel,sub,extra in [('normal',t,[]),('edad',t,['edad']),('canal',t,['slot']),('edad_canal',t,['edad','slot']),
      ('tipo_canal',t[t.control_tag.eq(1)],[]),('cobertura',t,['cov']),('sin_lote',t,[])]:
    # Coverage in delta is a difference. Age remains common to the person.
    for r in fit_block(sub,adj+extra,['R_PRE','R_AMPA','NRN1'],lot=sel!='sin_lote'):
     sens.append(dict(zona=zona,modelo=tag,seleccion=sel,**r))
 return pd.DataFrame(rows),pd.DataFrame(co),pd.DataFrame(sens)
def main():
 d,keys,aux=getlocal()
 rr,co,sens=describe(d,keys,aux)
 for s,v in [('senales',rr),('local',co),('local_sens',sens)]:save(v,'hurst_'+s)
 print(report(rr[rr.zona.eq('BA37')],'senal n cambio r p',4))
 print(report(co[co.senal.eq('R_PRE')&co.modelo.isin(['sin','APP','tau','directo','segmentos','nucleo','referencias','componentes'])],
    'zona modelo n fraccion cambio cambio_li cambio_ls r p',4))
if __name__=='__main__':main()
