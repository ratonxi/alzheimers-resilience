from razon_composicion import *
from pep_todo import KEYS
from mpc_local import estimates
from hurst_local import mix
from razon_teorema import *
MPCA=['Q9Y5U8','Q5TI65'];MPCB=['O95563','Q5R3B4']
def check():
 d=pd.read_parquet(C/'pep_hurst_desc.parquet',filters=[('Accession','in',MPCB+MPCA)]).set_index('Accession').Sequence
 v=pd.read_parquet(C/'peptidos_hurst_norm.parquet',columns=KEYS)
 w=v[v['Master Protein Accessions'].isin(MPCB+MPCA)]
 rows=[]
 for k,names in [('MPC1',MPCA),('MPC2',MPCB)]:
  a,b=d.reindex(names)
  assert b in a
  u=w[w['Master Protein Accessions'].isin(names)]
  for i,t in enumerate(u.Sequence.unique()):
   y=u[u.Sequence==t]
   assert t in a
   rows.append(dict(subunidad=k,principal=names[0],alternativa=names[1],largo=len(a),long_alt=len(b),inicio_alt=a.index(b)+1,peptido=i+1,inicio=a.index(t)+1,fin=a.index(t)+len(t),en_ambas=t in b,grupos=len(y),psm=int(y['# PSMs'].sum()),asignada=','.join(y['Master Protein Accessions'].unique())))
 save(rows,'mpc_peptidos')
 print(report(pd.DataFrame(rows)))
def protein_fit(d,cc,x,y,lot):
 w=d.dropna(subset=[x,y]+cc).copy()
 if lot:
  # For continuity with prior comparisons, retain batches with both diagnostic groups before modeling tau.
  w=mix(w)
  lots=pd.get_dummies(w.lote,drop_first=True,dtype=float,prefix='bloque')
  w=w.join(lots)
  cc=cc+list(lots)
 z=estimates(w,x,y,cc)
 if z is None:return
 delta=w[x].quantile(.75)-w[x].quantile(.25) if x!='libre' else 1.
 return z|scale(z,delta*np.log(2.))|dict(paso=delta)
def get(k):
 d,t,src=raw(k);lot=k not in UW
 a=next(j for j in MPCA if j in t);b=next(j for j in MPCB if j in t)
 u,_=signals(t)
 data=d.join(u)
 data['MPC1']=t[a];data['MPC2']=t[b]
 data['dos_menos_uno']=t[b]-t[a];data['media_MPC']=(t[b]+t[a])/2.
 data['dos_menos_mito']=t[b]-data.c_Mito
 return data,src,lot,a,b
def main():
 check()
 rows=[];missing=[]
 for k in FR+CHI+UW+['BA37-BA6']:
  print(k,flush=True)
  d,src,lot,a,b=get(k)
  missing.append(dict(region=k,fuente=src,n=len(d),mpc1=a,mpc2=b,n1=d.MPC1.notna().sum(),n2=d.MPC2.notna().sum(),ambas=d.dos_menos_uno.notna().sum(),
     r12=d.MPC1.corr(d.MPC2),r1_mito=d.MPC1.corr(d.c_Mito),r2_mito=d.MPC2.corr(d.c_Mito)))
  ca=covariates(k,src,d)
  mainadj=ca['local']
  keys=['libre'] if k in FR else ['libre','tau354','APP17solo']
  for x in keys:
   cc=mainadj if x=='libre' else [u for u in mainadj if u!=x]+['libre']
   for tag,extra in [('base',[]),('neurona',['c_Neuro']),('mitocondria',['c_Mito']),('sinapsis',['PRE']),('compuesto',['c_Neuro','PRE','c_Mito']),('compartido',['MPC1'])]:
    for y in ['MPC2','MPC1','dos_menos_uno','media_MPC','dos_menos_mito']:
     if tag=='compartido' and y!='MPC2':continue
     if 'c_Mito' in extra and y=='dos_menos_mito':continue
     prob=protein_fit(d,cc+extra,x,y,lot)
     if not prob:continue
     focus=(k in ['BA37','SMTG','BA37-BA6'] and x=='tau354' and y=='MPC2' and tag=='base')
     rows.append(dict(centro=src,region=k,modelo=tag,exposicion=x,objetivo=y,controles=' '.join(cc+extra),lotes=lot,principal=focus,**prob))
 r=pd.DataFrame(rows)
 assert r.principal.sum()==3
 r.loc[r.principal,'holm3']=holm(r.loc[r.principal,'p'])
 r['holm']=holm(r.p);r['q']=bh(r.p)
 save(r,'mpc_proteina');save(missing,'mpc_prot_cobertura')
 print(report(r.query('objetivo=="MPC2" and modelo=="base" and exposicion!="APP17solo"'),'region exposicion n r p b cambio r_rangos holm3 q',5))
if __name__=='__main__':main()
