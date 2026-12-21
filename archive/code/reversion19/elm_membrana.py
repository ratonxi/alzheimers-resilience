from elm_transporte import *
@lru_cache(None)
def location():
 d=pd.read_csv(F/'uniprot_human_20261220.tsv.gz',sep='\t',low_memory=False)
 d.columns=['ac','g','len','mass','cc','mf','bp','trans','kw','loc']
 d=d[d.g.notna()&~d.g.duplicated(keep=False)].set_index('g')
 p=inner().copy()
 p['mat']=p.mit&~p.tm&(d.cc.str.contains('GO:0005759',na=False)|d.kw.str.contains('Mitochondrion matrix',na=False))
 p['ext']=p.mit&(d.kw.str.contains('Mitochondrion outer membrane',na=False)|d.cc.str.contains('GO:0005741',na=False))
 p['tm_ext']=p.ext&p.tm&~p.interna
 p['sin_tm_mit']=p.mit&~p.tm
 p['perif']=p.interna&~p.tm
 p['no_mit_tm']=~p.mit&p.tm
 p['no_mit_sol']=~p.mit&~p.tm
 p['no_mit_neurona_tm']=p.no_mit_tm&p.neuronal
 p['no_mit_neurona_sol']=p.no_mit_sol&p.neuronal
 p['mit_tm']=p.mit&p.tm
 p['mit_int_no_SLC']=p.trans_interna&~p.slc25
 p['mit_int_no_ox']=p.trans_interna&~p.oxidativa
 p['mit_int_no_oxs']=p.mit_int_no_ox&~p.slc25
 p['mit_ox_tm']=p.trans_interna&p.oxidativa
 p['mit_ox_no_tm']=p.interna&p.oxidativa&~p.tm
 p['mit_otra_sol']=p.sin_tm_mit&~p.interna&~p.ext
 p['mit_sol_matriz']=p.mat&~p.interna&~p.ext
 p['mat_tca']=p.mat&p.tca
 p['mit_no_tm_no_ox']=p.sin_tm_mit&~p.oxidativa
 p['pol_tm']=d.trans.str.count('TRANSMEM').fillna(0)>1
 p['mit_multi']=p.trans_interna&p.pol_tm
 p['no_mit_multi']=p.no_mit_tm&p.pol_tm
 return p
SETS={'dint':('trans_interna','mat'),'dint2':('trans_interna','sin_tm_mit'),'dint3':('trans_interna','mit_sol_matriz'),
 'dno':('no_mit_tm','no_mit_sol'),'dno_neu':('no_mit_neurona_tm','no_mit_neurona_sol'),'dext':('tm_ext','mat'),
 'dtop':('trans_interna','tm_ext'),'dperi':('trans_interna','perif'),'dmt':('mit_tm','sin_tm_mit'),'dimp':('perif','mat'),
 'd_noslc':('mit_int_no_SLC','mat'),'d_noox':('mit_int_no_ox','mat'),'d_nooxs':('mit_int_no_oxs','mat'),
 'dox':('mit_ox_tm','mit_ox_no_tm'),'dact':('trans_interna','mit_otra_sol'),
 'dmulti':('mit_multi','mat'),'dno_multi':('no_mit_multi','no_mit_sol'),
 'dmat':('mat','no_mit_sol'),'dint_abs':('trans_interna','no_mit_tm')}
DIF={'tmem':('dint','dno'),'tmem2':('dint2','dno'),'tmem3':('dint3','dno'),'tmem_N':('dint','dno_neu'),'tmem_ext':('dext','dno'),
     'tmem_noSLC':('d_noslc','dno'),'tmem_noOX':('d_noox','dno'),'tmem_sin':('d_nooxs','dno'),'tmem_multi':('dmulti','dno_multi')}
COM=['dint','dno','tmem','tmem2','tmem_noSLC']
def membranes(x,other=True,with_cv=False):
 assert x.columns.is_unique and np.isfinite(x.values).all()
 p=location().reindex(x.columns).dropna(subset=['mit'])
 sets={k:p.index[p[k].eq(True)] for k in set(u for t in SETS.values() for u in t)}
 result={};cv={}
 for mode in ['','_med'] if other else ['']:
  for label,(a,b) in SETS.items():
   r=sets[a];s=sets[b].difference(r,sort=False)
   if min(len(r),len(s))<5:continue
   tag=label+mode
   left=x[r];right=x[s]
   if mode:result[tag]=left.median(axis=1)-right.median(axis=1)
   else:result[tag]=left.mean(axis=1)-right.mean(axis=1)
   cv[tag]=dict(numerador=len(r),denominador=len(s))
  for label,(a,b) in DIF.items():
   if a+mode not in result or b+mode not in result:continue
   result[label+mode]=result[a+mode]-result[b+mode]
   cv[label+mode]={**cv[a+mode],**{'fondo_'+k:v for k,v in cv[b+mode].items()}}
 return (pd.DataFrame(result,index=x.index),cv,sets) if with_cv else (pd.DataFrame(result,index=x.index),cv)
def source():
 e=elm()
 out=[];ls=[]
 for k in ORD:
  v,m,gn=extract(k,'ac')
  v=v.loc[e.clave].T
  v.columns=e.index
  p,cv,ids=membranes(v,True,True)
  t=measure(p,m).join(pd.DataFrame(cv).T).assign(tabla=k)
  if k==ORD[0]:ls=[dict(grupo=nm,gen=g) for nm,genes in ids.items() for g in genes]
  out.append(t.rename_axis('senal').reset_index())
 a=pd.concat(out,ignore_index=True);a['q_total']=bh(a.p_perm)
 sel=a.senal.eq('tmem');assert sel.sum()==4
 a.loc[sel,'holm4']=holm(a.loc[sel,'p_perm'])
 save(a,'membrana_elm')
 save(pd.DataFrame(ls).sort_values(['grupo','gen']),'membrana_lista')
 return a
if __name__=='__main__':
 t=source()
 print(report(t[t.senal.isin(COM+['tmem_med'])],'tabla senal numerador denominador b p_perm q_total holm4',5))
