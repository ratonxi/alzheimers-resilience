"""Señales de espectros de corteza angular. Nunca exportar una fila clínica."""
from vf_tecnica import *
from vf_msf_extraer import sample_names
from collections import Counter
import json
PLAN='PXD037367_40-225_Labelplan.txt'
CHANNELS=['126']+[str(s)+b for s in range(127,135)for b in 'NC']+['135N']
def assignments(src,m):
 r=pd.read_csv(src/PLAN,sep='\t',encoding='utf-8')
 assert set(r.loc[r['TMT reagent']=='135N','Matrix'])=={'Reference'}
 assert r['TMT reagent'].unique().tolist()==CHANNELS
 assert len(r)==648 and r['NR'].nunique()==6 and r['File Name_run1'].nunique()==36
 tag=r['NR']+'_'+r['TMT reagent']
 for _,q in r.groupby('Fraction'):
  assert len(q)==108
  d=q.set_index(tag.loc[q.index]).loc[m.canal0].reset_index()
  for a,b in [('Class 1','clase'),('Class 2','lesion'),('Class 3','declive'),('Sex (m, f)','sexo'),('Age (years)','edad')]:
   v=pd.to_numeric(d[a])if b=='edad'else d[a]
   assert (v==m[b]).all(),b
 return {k:set(v['File Name_run1'])for k,v in r.groupby('NR')}
def from_msf(root,k,m,plan,solo_msfs=False):
 p=root/f'msf{k}'
 ps=pd.read_parquet(p/'psm.parquet')
 qs=pd.read_parquet(p/'espectros.parquet')
 h=np.load(p/'altura.npy',allow_pickle=False)
 graph=pd.read_csv(p/'masas.tsv',sep='\t')
 assert np.all(np.diff(graph.masa_mediana)>0)
 assert np.array_equal(graph.masa_mediana.round(0).to_numpy(),np.array([int(t[:3])for t in CHANNELS]))
 planid='TMT'+str(k).zfill(2)
 assert set(ps.corrida)==set(qs.corrida)
 exact=bool(set(ps.corrida)==plan[planid])
 if solo_msfs and k in [4,5,6]:
  assert not exact and set(ps.corrida)=={f'21323-{i:03d}' for i in range(20+6*(k-4),26+6*(k-4))}
  assert plan[planid]=={f'21323-{i:03d}' for i in range({4:56,5:50,6:38}[k],{4:56,5:50,6:38}[k]+6)}
 else:assert exact

 assert len(h)==len(qs)and h.shape[1]==18 and qs.SpectrumID.is_monotonic_increasing
 ix=m.set_index('canal0').assign(posicion=m.index.values).loc[[planid+'_'+s for s in CHANNELS[:-1]]].posicion.to_numpy()
 assert np.array_equal(m.canal.iloc[ix].to_numpy(),CHANNELS[:-1])
 w=ps.merge(qs.reset_index(names='spec'),on=['corrida','FirstScan'],how='left',suffixes=['','_q'],validate='m:1')
 assert w.spec.notna().all()
 hh=h[w.spec]
 w['n_h']=(hh>0).sum(axis=1)
 w['sin_registro']=np.isnan(hh).all(axis=1)
 w['todos']=w.n_h.eq(18)
 w['referencia']=hh[:,17]>0
 w['psm']=w.PercolatorqValue.le(.01)&w.Rank.eq(1)
 w['misma_carga']=w.Charge.eq(w.Charge_q)
 w['misma_masa']=(w.MassOverCharge_q-w.MassOverCharge).abs().le(.0001)
 w['mismo_archivo']=w.SpectrumFileId.eq(w.SpectrumFileID)
 w['diferente_interferencia']=(w.PercentIsolationInterference-w.PercentIsolationInterference_q).abs().gt(1e-6)
 w['asignado']=w.fila.ge(0)
 w['candidato']=w.psm&w.PercentIsolationInterference.lt(50)&w.asignado
 w['valor']=w.candidato&w.misma_carga&w.misma_masa&w.mismo_archivo
 w['duplicado']=w.valor&w.loc[w.valor,'spec'].duplicated(keep=False).reindex(w.index,fill_value=False)
 w['base']=w.valor&~w.duplicado
 w['lote']=k
 assert not w.loc[w.base,'spec'].duplicated().any()
 counts=json.loads((p/'psm.json').read_text(encoding='UTF8'))
 sel=w.base
 b=w.loc[sel]
 counts.update(dict(archivos_exactos=exact,en_msf=','.join(sorted(set(ps.corrida))),en_plan=','.join(sorted(plan[planid])),espectros=len(qs),regiones=len(graph),total_registros=int(np.isfinite(h[:,0]).sum()),alturas_totales=int(np.isfinite(h).sum()),alturas_positivas=int((h>0).sum()),primero=int(w.psm.sum()),candidato=int(w.candidato.sum()),mismo_archivo=int(w.loc[w.candidato,'mismo_archivo'].sum()),misma_carga=int(w.loc[w.candidato,'misma_carga'].sum()),misma_masa=int(w.loc[w.candidato,'misma_masa'].sum()),cambio_interferencia=int(w.loc[w.candidato,'diferente_interferencia'].sum()),duplicados=int(w.duplicado.sum()),base=len(b),sin_registro=int(b.sin_registro.sum()),sin_positivos=int((b.n_h==0).sum()),referencia=int(b.referencia.sum()),completos=int(b.todos.sum()),formas=int(b.fila.nunique())))
 return w,hh,ix,counts,graph
def series_lot(w,h,ix):
 import warnings
 sel=w.base.to_numpy()
 j=w.loc[sel,'fila'].to_numpy(int)
 H=h[sel];M=H>0
 with np.errstate(divide='ignore',invalid='ignore'):
  val=np.where(M,np.log2(H),np.nan)
 ref=val[:,:17]-val[:,17:]
 mid=pd.DataFrame(val).median(axis=1,skipna=True).values
 alt=val[:,:17]-mid[:,None]
 masks={'base':np.ones(len(j),bool),'todos':M.all(axis=1),'inter25':w.loc[sel,'PercentIsolationInterference'].lt(25).to_numpy(),'inter10':w.loc[sel,'PercentIsolationInterference'].lt(10).to_numpy(),'q001':w.loc[sel,'PercolatorqValue'].le(.001).to_numpy(),'sin_ref':M.sum(axis=1)>=3,'inter_doble':w.loc[sel,'PercentIsolationInterference_q'].lt(50).to_numpy(),'min12':M.sum(axis=1)>=12}
 for code,mask in masks.items():
  values=alt if code=='sin_ref'else ref
  yy=pd.DataFrame(values[mask],index=j[mask],columns=ix)
  g=yy.groupby(level=0,sort=True)
  med=g.median().T
  count=g.count().T.astype(int)
  if code=='base':
   yield 'detectado',pd.DataFrame(M[:,:17],index=j,columns=ix).groupby(level=0).mean().T,count
   yield 'mean',g.mean().T,count
  yield code,med,count
def cov_report(w,f):
 good=w.PercolatorqValue.le(.01)
 rank=w.Rank.eq(1)
 p=w.loc[w.asignado]
 data={}
 params={'q':good,'alto':w.MatchConfidence.eq(3),'q_estricta':good & w.PercolatorqValue.lt(.01)}
 for code,sel in params.items():
  for lab,t in [('todo',sel),('primero',sel&rank),('concatenado',sel&w.ConcatenatedRank.eq(1))]:
   for step,v in [('sin',t),('ii',t&w.PercentIsolationInterference.lt(50)),('ii_incl',t&w.PercentIsolationInterference.le(50)),('ii_q',t&w.PercentIsolationInterference_q.lt(50)),('ii_positivo',t&w.PercentIsolationInterference.lt(50)&w.n_h.ge(1)),('ii_referencia',t&w.PercentIsolationInterference.lt(50)&w.referencia)]:
    data['_'.join([code,lab,step])]=p.fila.loc[v.loc[p.index]].value_counts().reindex(f.index,fill_value=0)
 data['base']=p.fila.loc[p.base].value_counts().reindex(f.index,fill_value=0)
 tab=pd.DataFrame(data)
 r0=f.psm.astype(int)
 results=[]
 for k,v in data.items():
  u=v-r0
  results.append(dict(filtro=k,total=int(v.sum()),esperado=int(r0.sum()),iguales=int((u==0).sum()),menos=int((u<0).sum()),mas=int((u>0).sum()),suma_abs=int(abs(u).sum()),maximo=int(abs(u).max()),r=np.corrcoef(v,r0)[0,1]))
 return pd.DataFrame(results).sort_values(['suma_abs','filtro']),tab
def all_lots(src,folder,out=None,lots=range(1,7),solo_msfs=False):
 m,x,f,a,b=loadq(src)
 d=matrix(a,b)
 f['n']=f.codigo.map(pd.Series(d.n,index=d.keys))
 plan=assignments(src[0],m)
 v=[];infos=[];graphs=[];Y={};N={}
 for k in lots:
  w,hh,ix,info,graph=from_msf(folder,k,m,plan,solo_msfs=solo_msfs)
  v.append(w);infos.append(info);graphs.append(graph)
  for code,med,count in series_lot(w,hh,ix):
   Y.setdefault(code,[]).append(med)
   N.setdefault(code,[]).append(count)
 z=pd.concat(v,ignore_index=True)
 alpha=pd.DataFrame(infos)
 fields=pd.concat(graphs,ignore_index=True)
 def join(data):
  y=pd.concat(data).sort_index().reindex(columns=f.index)
  assert len(y)==17*len(lots)and y.index.is_unique
  return y
 measurements={k:join(v)for k,v in Y.items()}
 counts={k:join(v).fillna(0).astype(int)for k,v in N.items()}
 rep,t=cov_report(z,f)
 r=f[['etiqueta','id_pub','gen','n','psm']].copy()
 r['psm_base']=t.base
 for k,y in measurements.items():
  r['n_'+k]=y.notna().sum(axis=0)
  r['min_'+k]=counts[k].min(axis=0)
  r['mediana_'+k]=counts[k].median(axis=0)
 if out:
  for key,b0 in [('lectura',alpha),('canales',fields),('formas',r),('selector',rep)]:save0(b0,out,'msf_'+key)
 return m,x,f,measurements,counts,r,alpha,rep
if __name__=='__main__':
 from origenes import C,F,A,R
 import sys
 cs=[int(j)for j in sys.argv[1:]] or list(range(1,7))
 m,x,f,v,n,r,t,rep=all_lots([F,A/'literatura'],C/'msf_21323',R if len(cs)==6 else None,cs)
 print(t[['lote','candidato','misma_masa','base','referencia','completos']].to_string(index=False))
 print(r[r.gen.isin(['CCK','VGF','SST','APP'])&r.n.eq(102)].groupby('gen')[['n_base','n_todos','n_inter25','n_inter10','n_q001','n_sin_ref']].min().to_string())
 if len(cs)==6:print(rep.head().to_string(index=False))
