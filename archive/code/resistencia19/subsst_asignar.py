from comun import *
from rosmap_sst import SST,single,holm
from regional_memoria import base
def code(g,w,names,pop,area,fit):
 h=g[(g.area==area)&g.id.isin(pop)&g.subtipo.isin(names)&g.n.ge(4)].copy()
 assert h.groupby('id').subtipo.nunique().min()>=1
 cols=list(w.gene)+['RSPO3','KLF5','SST']
 t=np.log2(h[cols].div(h.mol,axis=0)*1.e6+.5)
 dif=t-t.groupby(h.id).transform('mean')
 m=dif.groupby(h.subtipo).mean().loc[names]
 z=(m-m.mean())/m.std()
 assert np.isfinite(z.to_numpy()).all()
 out=[]
 for label in ['A','B','AB']:
  o=w if label=='AB' else w[w.mitad==label]
  tab=pd.DataFrame({state:z[d.gene].mean(axis=1) for state,d in o.groupby('state')})
  tab['tipo']=tab.idxmax(axis=1)
  tab['valor']=tab[SST].max(axis=1)
  tab['margen']=-np.diff(np.sort(-tab[SST].to_numpy(),axis=1)[:,:2],axis=1).ravel()
  tab['margen']=abs(tab['margen'])
  tab['personas']=h.groupby('subtipo').id.nunique()
  tab['nucleos']=h.groupby('subtipo').n.sum()
  tab['muestra']=fit;tab['area']=area;tab['mitad']=label
  for k in ['RSPO3','KLF5','SST']:tab[k]=z[k]
  out.append(tab.reset_index())
 return pd.concat(out)
def classify():
 t=pd.read_parquet(DATA/'subsst_perfiles.parquet')
 w=read(R/'subsst_panel.tsv')
 assert not set(['SST','KLF5','RSPO3','NPTX2','VGF'])&set(w.gene)
 assert len(set(t.id)-set(ids))==37
 comp=[]
 for m in ['fuera','reserva']:
  g=t[(~t.id.isin(ids) if m=='fuera' else t.id.isin(ids))&t.n.ge(4)]
  support=g.groupby(['subtipo','area']).agg(personas=('id','nunique'),nucleos=('n','sum')).reset_index()
  support['muestra']=m;comp.append(support)
 support=pd.concat(comp,ignore_index=True);save(support,'subsst_soporte')
 sufficient=support[support.muestra.eq('fuera')].pivot(index='subtipo',columns='area',values='personas').fillna(0)
 names=sufficient.loc[sufficient.min(axis=1)>=10].index.to_list()
 allscores=[]
 for m,people in [('fuera',list(set(t.id)-set(ids))),('reserva',ids)]:
  for a in ['MTG','DFC']:allscores.append(code(t,w,names,people,a,m))
 s=pd.concat(allscores,ignore_index=True)
 save(s,'subsst_lectura')
 choices=[]
 for rule,sel in [('estricta',['A','B']),('completa',['AB'])]:
  for name in sorted(t.subtipo.unique(),key=lambda x:int(x.split('_')[1].split('-')[0])):
   z=s[s.subtipo.eq(name)&s.mitad.isin(sel)]
   row={'regla':rule,'subtipo':name,'cubierto':name in names}
   for m in ['fuera','reserva']:
    h=z[z.muestra.eq(m)]
    row[m]=h.tipo.iloc[0] if len(h) and h.tipo.nunique()==1 and h.valor.min()>0 else ''
    row['min_'+m]=h.valor.min()
    row['margen_'+m]=h.margen.min()
    row['coinciden_'+m]=h.tipo.value_counts().max() if len(h) else 0
    row['rs_'+m]=h.RSPO3.mean()
    row['kl_'+m]=h.KLF5.mean()
   row['repite']=row['fuera']!='' and row['fuera']==row['reserva']
   choices.append(row)
 a=pd.DataFrame(choices);save(a,'subsst_asignacion')
 print('elegibles',len(names),'de',t.subtipo.nunique(),flush=True)
 print(a[a.fuera.ne('')][['regla','subtipo','fuera','reserva','min_fuera','margen_fuera','rs_fuera','kl_fuera','repite']].round(3).to_string(index=False),flush=True)
 return a,t
def association(a,t):
 data=[];coverage=[]
 for r in ['MTG','DFC']:
  v=t[(t.area==r)&t.id.isin(ids)]
  tt=totals(L[(L['Brain Region']==r)&L.method.eq('10Xv3.1')]).reindex(ids).dropna(subset=['N'])
  K=v.groupby(['id','subtipo'],observed=True).n.sum().unstack(fill_value=0)
  assert len(K)==len(tt) and (K.loc[tt.index].sum(axis=1)==tt.Sst).all()
  f=P.loc[tt.index,base+['memoria','casi']].copy()
  f['logSST']=np.log(tt.Sst/tt.I)
  for rule,group in a.groupby('regla'):
   for j in SST:
    chosen=group.loc[group.fuera.eq(j),'subtipo']
    cnt=K.reindex(index=f.index,columns=list(chosen),fill_value=0).sum(axis=1)
    ok=(cnt>0).mean()>=.75 and cnt.median()>=10
    coverage.append([r,rule,j,len(chosen),int(group.loc[group.fuera.eq(j),'repite'].sum()),len(f),int((cnt>0).sum()),float(cnt.median()),int(cnt.sum()),int(tt.Sst.sum()),ok])
    if not ok:continue
    for div,den,add in [('SST',tt.Sst,[]),('SST_aj',tt.Sst,['logSST']),('inh',tt.I,[])]:
     x=np.sqrt(cnt/den)
     for y in ['memoria','casi']:
      u=single(f,x,base+add,y)
      data.append(dict(region=r,regla=rule,tipo=j,comparacion=div,variable=y,**u))
 v=pd.DataFrame(coverage,columns='region regla tipo grupos repiten n personas_senal mediana nuc sst incluido'.split())
 save(v,'subsst_cobertura')
 d=pd.DataFrame(data)
 if len(d):
  d['q']=d.groupby('regla').p.transform(lambda q:stats.false_discovery_control(q.to_numpy()))
  d['q_global']=stats.false_discovery_control(d.p.to_numpy())
  d['p_holm']=d.groupby('regla').p.transform(lambda q:holm(q.to_numpy()))
  save(d,'subsst_asociacion')
  print(d.nsmallest(10,'p')[['region','regla','tipo','comparacion','variable','n','r','p','q','p_holm']].round(4).to_string(index=False))
  print(d.query("tipo=='Inh.6' and regla=='estricta'")[['region','regla','tipo','comparacion','variable','n','r','p','q']].round(4).to_string(index=False))
 print(v[v.regla=='estricta'].to_string(index=False))
if __name__=='__main__':association(*classify())
