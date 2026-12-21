from gvd_traslado import *
from gvd_cognicion import PRIM_H,ALL_H
from eef_extract import CANDIDATES
from ovillos_fijacion import weiner
from ovillos_tests import ent_views,soma_views
P1='EEF1A2';P2='EEF1A1';RAT='EEF1A2/EEF1A1'
GENREP=CANDIDATES+['EEF2','EEF1B2','EEF1D','EEF1G','EEF2K','EEF1E1','NCL','PABPC1','EIF4G1','EIF2S1','SLC6A11','SLC38A3','SLC1A4','SLC36A1']
def ratio(x):
 a=x.reindex(columns=x.columns.intersection(GENREP)).copy()
 if P1 in a and P2 in a:a[RAT]=a[P1]-a[P2]
 return a
def proteins():
 rows=[];cov=[];path=[]
 for k in ALL_H:
  d,x,cc=data0(k)
  mm=mapped(k,x)
  q=ratio(genes(x,mm['completa']))
  for j in GENREP:
   idx=mm['completa'].eq(j).fillna(False)
   cov.append(dict(area=k,gen=j,n_col=int(idx.sum()),coincide=int((mm['acuerdo']==j).sum()),ac=','.join(x.columns[idx])))
  ren={g:'E_X_'+g for g in q}
  s=d.join(q.rename(columns=ren));adj0=k not in UW
  for mod in ['local','neurona','balance','celula','sinapsis','cel_sin','todo','amplio']:
   c=cc[mod];h=cleanfit(s,c,lot=adj0)
   if h is None:continue
   u,Z,fr=h
   names=list(q)
   a=u[[ren[g] for g in names]].values
   if not np.isfinite(a).all():continue
   rr=run_matrix(a,u.libre.to_numpy(dtype=float),Z)
   for i,g in enumerate(names):
    r=rr.iloc[i]
    out=dict(area=k,gen=g,modelo=mod,n=len(u),n1=int(u.libre.sum()),gl=len(u)-Z.shape[1]-1,**routine(r,None))
    if g in [P1,RAT,P2] and mod in ['local','cel_sin'] and k in PRIM_H:
     groups=u.groupby('lote').indices if adj0 else None
     out.update(permute(a[:,i],u.libre,Z,groups,1150+ALL_H.index(k)))
     out['r_rangos']=partial(rankdata(a[:,i]),u.libre.to_numpy(),Z)
    rows.append(out)
  for key in (['mapt','appAB'] if k in FR else ['tau354','APP17solo']):
   z0=[j for j in cc['local'] if j!=key]+['libre']
   for mod,add in [('local',[]),('neurona',['c_Neuro','PRE'])]:
    for g in q:
     if g not in [P1,P2,RAT,'SLC7A5','SLC3A2','ICAM5','NRCAM','NFASC','EEF2']:continue
     z=protein_fit(s,z0+add,key,ren[g],adj0)
     if z:path.append(dict(area=k,gen=g,modelo=mod,senial=key,**z))
  print(k,len(q.columns),[j for j in [P1,P2] if j in q],flush=True)
 f=pd.DataFrame(rows)
 for mod in ['local','cel_sin']:
  use=f.gen.isin([P1,RAT])&f.area.isin(PRIM_H)&f.modelo.eq(mod)
  for pv in ['p','p_perm']:
   pr=list(f.loc[use,pv]);assert 0<len(pr)<=8
   f.loc[use,'holm8_'+pv]=holm(pr+[1.]*(8-len(pr)))[:len(pr)]
 f['q']=bh(f.p.fillna(1))
 save(f,'eef_cognicion');save(cov,'eef_cobertura')
 v=pd.DataFrame(path);v['q']=bh(v.p.fillna(1));save(v,'eef_patologia')
 print(f[(f.gen.isin([P1,RAT]))&f.area.isin(PRIM_H)&f.modelo.eq('local')][['area','gen','n','r','p','holm8_p']].round(5).to_string(index=False),flush=True)
def spatial():
 rows=[];zdx=[]
 ann,tr=map_data()
 t=ann.ac.str.split('-').str[0].map(accessions()).fillna(ann.gen)
 for yr,dx,mid,half in tr:
  q0,q1=[ratio(pd.DataFrame(a).groupby(t).mean().T) for a in [mid+half,mid-half]]
  for g in q0:
   a,b=q0[g],q1[g]
   for lab,ix in ([('AD',dx),('MCI',~dx),('todos',np.ones(len(dx),bool))] if yr==2026 else [('LOAD',dx)]):
    z=(a-b).loc[ix]
    rows.append(dict(serie=yr,grupo=lab,gen=g,**exact_change(z)))
   for loc,x in [('entorno',b)]+([('placa',a)] if yr==2026 else []):
    u=pd.DataFrame({'dx':dx.astype(int),'score':x})
    r=regress(u,'dx','score')
    zdx.append(dict(serie=yr,lugar=loc,gen=g,**r,**scale(r,np.log(2))))
 for rs,nm in [(rows,'eef_placa'),(zdx,'eef_diagnostico')]:
  u=pd.DataFrame(rs);u['q']=bh(u.p.fillna(1));save(u,nm)
 h=tab('hipo_genoma');save(h[h.gen.isin(GENREP)],'eef_part')
 w=weiner();save(w[w.gen.isin(GENREP)],'eef_weiner')
 d=tab('xenium_base');save(d[d.gen.isin(GENREP)],'eef_xenium')
 out=[]
 for label,fun in [('BA9',soma_views),('EC',ent_views)]:
  for tag,mx,m in fun():
   x=ratio(mx)
   for g in x:
    v=x[g].to_numpy()
    if not np.isfinite(v).all():continue
    r=scalar(v[1::2]-v[::2]);r.update(scale(r,np.log(2)))
    out.append(dict(serie=label,medida=tag,gen=g,cob=min(m.get(k,np.nan) for k in g.split('/')),**r))
 h=pd.DataFrame(out);h['q_panel']=bh(h.p.fillna(1));save(h,'eef_at8')
 print('Espacio',len(rows),len(zdx),len(h),flush=True)
def rna():
 out=[]
 for k in MATCH:
  for c,nm in [('S','Seattle'),('B','Boston')]:
   d,u,med,cc=traits(k,c)
   y=ratio(u)
   for g in y:
    v=d.copy();v['resp']=y[g]
    r=estimates(v,'lesion','resp',cc)
    if r:out.append(dict(clase=k,centro=nm,gen=g,cob=min(med.get(j,np.nan) for j in g.split('/')),**r))
 q=pd.DataFrame(out);q['q']=bh(q.p.fillna(1))
 q['q5']=np.nan;ok=q.cob>=5
 q.loc[ok,'q5']=bh(q.loc[ok,'p'].fillna(1))
 save(q,'eef_rna')
 print('RNA',len(q),flush=True)
def genetic():
 ds=[]
 for k in ['COGRES','COGRES_NC','GLOBALRES','GLOBALRES_NC']:
  t=tab(k,D.parent/'neuronas17'/'genetica')
  q=t[t.gen.isin(GENREP)][['gen','n_variantes','p_min','p_bonf_gen','p_bonf_genoma','p_bonf_cuatro']]
  ds.append(q.assign(resultado=k))
 save(pd.concat(ds,ignore_index=True),'eef_gwas')
 v=pd.read_parquet(C/'larga_intervalos.parquet')
 save(v[v.gen.isin(GENREP)],'eef_rosmap')
 w=dataw();w['gen']=w.ac.str.split('-').str[0].map(accessions()).fillna(w.gen)
 save(w[w.gen.isin(GENREP)],'eef_largo')
if __name__=='__main__':
 genetic();spatial();proteins();rna()
