from glun_tejido import *
POST4=['DLG3','DLG4','SHANK1','SYNGAP1']
KEYREG=['BA37','BA6','SMTG']
SIGNALS=['C_menos_N','H_post']
def make(k):
 base=k.split('_raw')[0];d,c,z,t,f=prim(base)
 x=pd.read_parquet(C/('glu_pep_'+k+'.parquet'))
 h=tab('glu_pep')
 m=h[h.area==k].set_index('marca')
 assert x.shape==(len(z),len(m))
 assert set(m.index)==set(x.columns)
 q=pd.read_parquet(C/('gf_'+base+'.parquet'))
 assert np.allclose(q.libre,d.libre)
 if base in ['BA37','BA6','BA37-BA6']:
  for j in ['APP17solo','NRN1']:assert np.allclose(d[j] if j in d else z[j],q[j])
 x=x.set_axis(d.index,axis=0)
 return d,c,z,x,m
def derive(z,x,m,restrict=None):
 y={};comp={}
 def reg(n,col):
  if not col:return
  assert x[col].notna().all().all()
  y[n]=x[col].mean(axis=1)
  comp[n]=dict(n1pep=len(col),n0pep=0,lista=' '.join(col))
 def subtract(k,a,b):
  if a in y and b in y:
   y[k]=y[a]-y[b]
   comp[k]=dict(n1pep=comp[a]['n1pep'],n0pep=comp[b]['n1pep'],lista=comp[a]['lista']+' / '+comp[b]['lista'])
 sel=m[m.escogida]
 if restrict is not None:sel=sel.loc[sel.index.intersection(restrict)]
 h=sel[sel.gen.eq('HOMER1')]
 g=sel[sel.gen.eq('GRIN1')]
 for key,v in [('H',h),('N',h[h.fin<=175]),('C',h[h.ini>=177]),('larga',h[h.clase.eq('H_largo')]),('transicion',h[(h.ini<177)&(h.fin>175)]),
    ('G',g),('G_comp',g[g.clase.eq('G_comun')]),('G_siete',g[g.rev]),('G_uno',g[g.clase.eq('G_uno')])]:reg(key,v.index.tolist())
 for key,s in [('post',POST4),('total_H',['HOMER1']),('total_G',['GRIN1']),('total_S',['SHANK2']),('pre',['SYN1','SYP','SNAP25','STXBP1','SYN2','SYT1'])]:
  if not set(s)<=set(z.columns):continue
  y[key]=z[s].mean(axis=1)
  comp[key]=dict(n1pep=0,n0pep=0,lista=' '.join(s))
 if 'post' not in y:
  y['post_local']=z[z.columns.intersection(POST4)].mean(axis=1)
  comp['post_local']=dict(n1pep=0,n0pep=0,lista=' '.join(z.columns.intersection(POST4)))
 for j in sel.index:
  reg(j,[j])
  for b in ['post','H','N','C','G']:
   if b=='G' and j in g.index or b in ['H','N','C'] and j in h.index:continue
   subtract(j+'_'+b,j,b)
 for key in ['H','N','C','G','G_comp','G_siete','G_uno','larga','transicion','total_H','total_G','total_S']:
  for b in ['post','post_local','pre','total_S','total_G']:
   if key!=b:subtract(key+'_'+b,key,b)
 for name,u,v in [('C_menos_N','C','N'),('total_GH','total_G','total_H'),('G_H','G','H'),('G_comp_H','G_comp','H'),('G_N','G','N'),('G_C','G','C'),('G_H_larga','G','larga'),('estricto','larga','N')]:
  subtract(name,u,v)
 if restrict is None:
  for panel,t in [('H',h),('N',h[h.fin<=175]),('C',h[h.ini>=177]),('G',g)]:
   if len(t)<2:continue
   for j in t.index:
    n='sin_'+panel+'_'+j
    reg(n,[i for i in t.index if i!=j])
    subtract(n+'_post',n,'post')
    if panel=='N':subtract(n+'_dif','C',n)
    if panel=='C':subtract(n+'_dif',n,'N')
    if panel=='H':subtract(n+'_GH','G',n)
    if panel=='G':subtract(n+'_GH',n,'H')
 return pd.DataFrame(y),comp
def run():
 rows=[];cov=[];pairs0=[];extra=[];batches=[]
 a=tab('glu_pep')
 comm=set.intersection(*(set(a.loc[a.area.eq(k)&a.escogida,'marca']) for k in KEYREG))
 assert all('CH' in v for v in comm)
 print('comunes',sorted(comm),flush=True)
 for k in ['BA37','BA6','BA37-BA6']+UW+[r+'_raw' for r in UW]:
  d,c,z,x,m=make(k)
  lot=k.split('_')[0] not in UW
  for which,sub in [('local',None),('coinciden',comm)]:
   y,notes=derive(z,x,m,sub)
   info=dict(area=k,lista_ref=which)
   for feature in y:
    v=y[feature]
    assert np.isfinite(v).all() and v.std()>1.e-10
    cov.append(dict(**info,senal=feature,**notes[feature],r_H=v.corr(z.HOMER1),r_G=v.corr(z.GRIN1),sd=v.std(),r_gh=v.corr(z.GRIN1-z.HOMER1)))
   for how in ['cel_sin','local','celula','sinapsis','amplio','amplia_cs']:
    if how not in c:continue
    for u in fac(d,y,c[how],lot):
     f=u['senal']
     if how not in ['cel_sin','local'] and f not in ['H','C','N','G','G_comp','G_siete','G_H','G_C','G_N','H_post','C_menos_N']:continue
     rows.append(dict(**info,modelo=how,**notes[f],**u))
   if which!='local':continue
   if lot:
    use=['H','C','N','G','G_H','H_post','C_menos_N']
    for ix,q in d.groupby('lote'):
     j=d.loc[~d.index.isin(q.index)]
     for rec in fac(j,y[use],c['cel_sin'],lot):
      batches.append(dict(area=k,senal=rec['senal'],b=rec['b'],p=rec['p']))
   centers=m[(m.clase=='H_largo')&m.apta]
   for lab,j in centers.iterrows():
    val=x[lab]
    if val.notna().sum()<20:continue
    u=d.loc[val.notna()]
    w=pd.DataFrame({'puente':val,'puente_N':val-y.N,'puente_C':val-y.C})
    if 'post' in y:w['puente_post']=val-y.post
    for rec in fac(u,w,c['cel_sin'],lot):extra.append(dict(area=k,marca=lab,**rec))
  print(k,len(d),len(rows),flush=True)
 v=pd.DataFrame(rows)
 sel=v.area.isin(KEYREG)&v.lista_ref.eq('local')&v.modelo.eq('cel_sin')&v.senal.isin(SIGNALS)
 assert sel.sum()==6 and (v.loc[sel,'n1pep']>=2).all() and (v.loc[sel&v.senal.eq('C_menos_N'),'n0pep']>=2).all()
 v.loc[sel,'holm6']=holm(v.loc[sel,'p'])
 v['q']=bh(v.p.fillna(1))
 save(v,'glu_extremos');save(cov,'glu_ext_cob');save(extra,'glu_ext_puente')
 u=pd.DataFrame(batches).groupby(['area','senal']).agg(minimo=('b','min'),maximo=('b','max'),positivos=('b',lambda x:(x>0).sum()),n=('b','size')).reset_index()
 save(u,'glu_ext_lotes')
 print(report(v[sel],'area senal n n1pep n0pep cambio cambio_li cambio_ls r p holm6 q',5))
if __name__=='__main__':run()
