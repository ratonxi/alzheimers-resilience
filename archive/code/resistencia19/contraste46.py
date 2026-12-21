from estadistica import *
from extra_l4 import root
from programas import *
def one(table,which):
 t=table.copy()
 if which=='atlas':
  t['neur']=t.major.astype(str).isin(['Inhibitory','Excitatory'])
  t['sst']=t.authorS
 else:
  t['neur']=t.pred<18
  t['sst']=t.pred==0
 t['l23']=t.pred==CLASSES.index('L2/3 IT');t['l4']=t.pred==CLASSES.index('L4 IT')
 t['v2']=(t.tech=='10X-Chr-V2').astype(float);t['v3']=(t.tech=='10X-Chr-V3').astype(float);t['NeuN']=(t['sort']=='NeuN').astype(float)
 t['female']=(t.sex=='F').astype(float);t['dxord']=t.class_dx.astype(str).map({'low':0,'int':1,'high':2})
 group=['id','reg']
 features=['age','female','braak','dxord']
 sums=['counts_n','counts_SST','counts_GAD1','counts_GAD2','counts_SLC32A1','counts_PVALB','counts_VIP','counts_NPY','counts_LHX6','counts_GRIA1','counts_GRIA2','spliced_n','spliced_SST','unspliced_n','unspliced_SST']
 units=t[t.sst].groupby(group,observed=True)
 base=t[t.neur].groupby(group,observed=True)
 r=base[features].first().join(base[['NeuN','v2','v3','pmi','rin']].mean())
 r['neuronas']=base.size();r['l4']=base.l4.sum();r['l23']=base.l23.sum()
 r['sst']=units.size();r['deep']=units.rare.count();r['detection']=(units.rare.sum()+.5)/(r.deep+1)
 r['detect1500']=(units.rare1500.sum()+.5)/(units.rare1500.count()+1)
 r['hits']=units.counts_SST.agg(lambda v:(v>0).sum())
 r['mediana']=units.counts_n.median()
 r=r.join(units[sums].sum().astype(np.int64))
 r['fraccion']=np.log((r.sst+.5)/(r.neuronas+1))
 r['L4_L23']=np.log((r.l4+.5)/(r.l23+.5))
 for col in ['counts','spliced','unspliced']:
  r['log_'+col]=np.log(1.e6*(r[col+'_SST']+.5)/(r[col+'_n']+1))
 r['GAD']=np.log((r.counts_SST+.5)/(r.counts_GAD1+r.counts_GAD2+r.counts_SLC32A1+1.5))
 r['fraccion_procesada']=np.log((r.spliced_SST+.5)/(r.unspliced_SST+.5))
 r['deteccion4000']=np.log(r.detection)
 r['deteccion1500']=np.log(r.detect1500)
 r['expresion_cruda']=np.log((r.hits+.5)/(r.sst+1))
 r['log_UMI']=np.log(r.mediana)
 r['metodo']=which
 return r.reset_index()
def explore(r):
 pieces=[]
 for nm,sel in [('modelo',r.qc&r.ok),('atlas',r.qc),('todo',r.qc),('estricto',r.qc&r.ok&(r.prob>=.975)&(r.votes==7)),('v3',r.qc&r.ok&(r.tech=='10X-Chr-V3')),('drop',r.qc&r.ok&(r.tech=='DropSeq'))]:
  pieces.append(one(r[sel],nm))
 z=pd.concat(pieces,ignore_index=True);save(z,'L4_donantes')
 outcomes=['fraccion','log_counts','deteccion4000','log_spliced','log_unspliced','fraccion_procesada','GAD','log_UMI','L4_L23','deteccion1500','expresion_cruda']
 rows=[]
 for (method,reg),t in z.groupby(['metodo','reg'],observed=True):
  for key,adj in [('principal',['age','female','v2','v3','NeuN']),('demografia',['age','female']),('calidad',['age','female','v2','v3','NeuN','pmi','rin']),('diagnostico',['age','female','v2','v3','NeuN']),('min5',['age','female','v2','v3','NeuN'])]:
   g=t[(t.sst>=(5 if key=='min5' else 20))&(t.neuronas>=100)].dropna(subset=adj)
   if len(g)<10:continue
   for deep in [False,True]:
    h=g[g.deep>=(15 if key!='min5' else 5)] if deep else g
    target=['deteccion4000'] if deep else [item for item in outcomes if item!='deteccion4000']
    h=h.dropna(subset=target)
    if len(h)<10:continue
    c=h[adj];q,df=proj(c)
    v=h.dxord if key=='diagnostico' else h.braak
    if df<6 or np.std(q@v)<.02:continue
    f=family(v,h[target],c,9999,1237)
    f['region']=reg;f['df']=df-1;f['metodo']=method;f['control']=key;rows.append(f)
 out=pd.concat(rows)
 out['familia']=np.where(out.tipo.isin(['fraccion','log_counts','deteccion4000']),'primaria','secundaria')
 out['q_familia']=out.groupby(['region','metodo','control','familia']).p_perm.transform(bh)
 out['q_completa']=bh(out.p_perm)
 save(out,'L4_resultados')
 print(out[(out.metodo=='modelo')&(out.control=='principal')&out.tipo.isin(['fraccion','log_counts','deteccion4000','log_spliced','log_unspliced','fraccion_procesada','L4_L23'])][['region','tipo','n','r','inf','sup','p_perm','q_familia']].round(4).to_string(index=False))
def controls(t):
 t['i']=t.major.astype(str).map({'Inhibitory':0,'Excitatory':1}).fillna(2).astype(int)
 t['j']=np.where(t.pred<9,0,np.where(t.pred<18,1,2))
 t['acierto']=t.i==t.j
 t['sst_tp']=t.authorS&(t.pred==0);t['sst_ours']=t.pred==0
 audit=[]
 for (reg,tech),g in t.groupby(['reg','tech'],observed=True):
  a=g[g.qc&g.ok]
  audit.append([reg,tech,g.id.nunique(),len(g),g.qc.sum(),len(a),a.acierto.mean(),a.authorS.sum(),a.sst_ours.sum(),a.sst_tp.sum(),a.sst_tp.sum()/max(1,a.sst_ours.sum()),a.sst_tp.sum()/max(1,a.authorS.sum())])
 z=pd.DataFrame(audit,columns=['region','metodo','n','nuc','qc','usados','clase_acierto','ref_S','pred_S','coinciden_S','vpp','sens'])
 save(z,'L4_calidad');print(z.round(3).to_string(index=False))
 direct=t[t.qc&t.ok].groupby(['label','pred'],observed=True).size().rename('n').reset_index()
 direct['tipo']=direct.pred.map(dict(enumerate(CLASSES)));save(direct,'L4_taxonomia')
 g=t[t.qc&t.ok&(t.pred==0)].groupby(['id','reg','tech'],observed=True)
 x=g[['counts_n','counts_SST','spliced_n','unspliced_n','spliced_SST','unspliced_SST']].sum()
 x['n']=g.size();save(x.reset_index(),'L4_quimica')
if __name__=='__main__':
 t=pd.read_parquet(root/'pred46.parquet')
 controls(t);explore(t)
