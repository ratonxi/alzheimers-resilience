from cv_tecnica_placa import *
FIVE=['BCKDHB','BDH1','DBT','MRPL47','FASN']
def picks():
 t=[]
 for mode in ['aleatoria','lotes','externa']:
  q=tab('ml_'+mode+'_genes_42')
  for tag in ['historico','ampliado']:
   r=q[(q.metodo=='rfe')&q.universo.eq(tag)]
   t.append(r.gen.value_counts().rename(tag+'_'+mode))
 a=pd.concat(t,axis=1).fillna(0).astype(int);a['veces']=a.sum(axis=1)
 ans=sorted(a.index[a.veces.eq(44)])
 assert ans==sorted(FIVE)
 v=tab('mito_enlace').drop_duplicates('gene').set_index('gene')
 y=a.join(v[['effect','qEB','qHC3','n_group']])
 y['grupo']=y.index.isin(FIVE)
 y['publicada']=y.index.isin(tab('ml_rfe').proteina)
 save(y.sort_values('veces',ascending=False).rename_axis('gen').reset_index(),'ml_estabilidad')
def measures(x,custom=None):
 own=subgroups(x.columns)
 bg=sorted(set(own['MC'])-set(FIVE))
 ex=sorted(set(own['extra'])-set(FIVE))
 avail=[g for g in FIVE if g in x]
 ids=[g for g in avail if g!='FASN']
 y={};n={}
 def add(nm,v,a,b):
  if v.std()<1e-10:return
  y[nm]=v;n[nm]=dict(n1prot=len(a),n0prot=len(b),componentes=' '.join(a) if len(a)<10 else '')
 A,B=chosen(x)
 if len(A)>=8 and len(B)>=3:add('cadena',score(x,A,B),A,B)
 if len(ex)>=20 and len(bg)>=25:add('mito',score(x,bg,ex),bg,ex)
 if len(ids)<1:return pd.DataFrame(y),n,avail
 for g in avail+['grupo']:
  gs=ids if g=='grupo' else [g]
  for h,hh in [('mito',bg),('extra',ex)]:
   if len(hh)>20:add(g+'_'+h,score(x,gs,hh),gs,hh)
 if 'FASN' in x:
  for g in ids:add(g+'_FASN',x[g]-x.FASN,[g],['FASN'])
  if len(ids)>=2:
   v=score(x,ids,['FASN']);add('cinco',v,ids,['FASN'])
   q=x[avail]
   qs=(q-q.mean())/q.std()
   add('tipificada',score(qs,ids,['FASN']),ids,['FASN'])
   add('rango_gen',score(q.rank(axis=0,pct=True),ids,['FASN']),ids,['FASN'])
   for g in ids:
    ab=sorted(set(ids)-{g})
    add('sin_'+g,score(x,ab,['FASN']),ab,['FASN'])
 return pd.DataFrame(y,index=x.index),n,avail
def assess_set(d,x,cohort,models,lot,targets,rows,opts):
 assert x.index.equals(d.index) and np.isfinite(x.values).all()
 y,v,avail=measures(x)
 if 'cadena' in y and 'mito' in y:
  d=d.assign(resp=y.cadena,mtref=y.mito)
  if 'principal' in models:
   models=dict(models)
   models['ajusta_resto']=models['principal']+['mtref']
   models['ajusta_cadena']=models['principal']+['resp']
   models['ambas']=models['principal']+['resp','mtref']
 opts.append(dict(cohorte=cohort,n=len(x),m=len(x.columns),k=len(avail),disponible=' '.join(avail),completa=len(avail)==5))
 for how,adj in models.items():
  mat=y.drop(columns=[nm for nm,p in [('mito','mtref'),('cadena','resp')] if p in adj],errors='ignore')
  for key in targets:
   for row in dofit(d,mat,v,adj,k=key,lot=lot):
    if row['senal'] in ['rango_gen','tipificada'] or key not in ['libre','int']:
     for k in ['cambio','cambio_li','cambio_ls']:row[k]=np.nan
    rows.append(dict(cohorte=cohort,variable=key,modelo=how,k=len(avail),completa=len(avail)==5,**row))
def all5():
 picks();rows=[];opts=[]
 for k in ALL_H:
  d,c,z,t,f=prim(k)
  models={'principal':c['cel_sin'],'local':c['local'],'amplio':c['amplia_cs'],'externo':c['externo_pre'],'post':c['con_post']}
  assess_set(d,z,k,models,k not in UW,['libre'],rows,opts)
  print(k,opts[-1]['disponible'],flush=True)
 for n in [3,5]:
  d,z=syn_data(n);syn=set(z)&set('SYP SYT1 SNAP25 STXBP1 SYN1 SYN2'.split())
  bg=sorted(subgroups(z.columns)['extra']-set(FIVE))
  d=d.assign(ps=score(z,sorted(syn),bg))
  for nm in ['alta','baja','global','interaccion']:
   t,c0=sy_design(d,nm);e=c0 if nm!='interaccion' else c0+['libre']
   mods={'principal':e,'simple':['alta','libre'] if nm=='interaccion' else [],'pre':e+['ps'],'otras':e+['lewy','tdp','macro','micro']}
   assess_set(t,z.loc[t.index],'sin'+str(n)+'_'+nm,mods,True,['int'] if nm=='interaccion' else ['libre','cog'],rows,opts)
 for yr in [2026,2025]:
  t,x,y=read_case(yr);b=y.loc[x.index]
  if yr==2026:
   d=t[t.alta].assign(libre=t.dx.eq('MCI').astype(float))
   for nm,z in [('media',(x+b)/2),('delta',x-b)]:
    assess_set(d,z,'ITG_'+nm,dict(principal=CORE0,lesion=CORE0+['braak','cerad']),False,['libre'],rows,opts)
  for comp in (['AD','MCI'] if yr==2026 else ['LOAD','EOAD','DS']):
   d=t[t.dx.isin(['Control',comp])].assign(libre=t.dx.eq('Control').astype(float))
   assess_set(d,y.loc[d.index],str(yr)+'_control_'+comp,dict(principal=CORE0 if yr==2026 else [],simple=[]),False,['libre'],rows,opts)
 z=pd.DataFrame(rows);z['q']=bh(z.p.fillna(1))
 m=z.cohorte.isin(['sin3_alta','SMTG'])&z.senal.eq('cinco')&z.modelo.eq('principal')&z.variable.eq('libre')&z.completa
 assert m.sum()<=2
 if m.any():z.loc[m,'holm2']=holm(list(z.loc[m,'p'])+[1]*(2-m.sum()))[:m.sum()]
 save(z,'ml_cinco');save(opts,'ml_cinco_cobertura')
 a=z.query("modelo=='principal' and variable=='libre' and senal=='cinco'")
 print(report(a,'cohorte n k n1prot cambio cambio_li cambio_ls r p q',4))
if __name__=='__main__':all5()
