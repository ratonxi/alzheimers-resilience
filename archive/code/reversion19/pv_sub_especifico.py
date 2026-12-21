from pv_sub_hops import *
from cv_tecnica_placa import read_case
from scipy.spatial.distance import cdist
Q4=['ATP9A','CLU','PLD3','STX12']
@lru_cache(None)
def location():
 x,g,group=panels_all()
 hom=homology()
 common=set(hom.loc[hom.index.intersection(x.index)])
 for year in YEARS:
  d,A,B=plprep(year,'placas')
  common&=set(A)
 m=score_names(hom.values,x,hom)
 j=x.loc[m.index].copy().set_axis(m.to_numpy(),axis=0)
 j['controles']=j.index.isin(common);j['elegida']=j.pmax<.05
 assert j.loc[j.controles,'elegida'].sum()==9
 return j
@lru_cache(None)
def extras():
 j=location();h=homology()
 db,q,refs=bases(C)
 P=upan().copy()
 pf=pa.direct()
 P['paas']=P.index.isin(pf.index)
 P['paas_mas']=P.index.isin(pf[pf.directo>0].index)
 P['paas_p']=P.index.isin(pf[(pf.directo>0)&(pf.p<.05)].index)
 x=P[['lyso','endo','tm','ves','secret','mit','mem','syn_plus','glyco','paas','paas_mas','paas_p']].copy()
 x['endo_lyso']=x.endo|x.lyso
 x=x.reindex(j.index).eq(True)
 maps={}
 for name,Z in refs.items():
  g=Z.dropna()
  key=h[h.index.isin(g.index)]
  v=g.loc[key.index].set_axis(key.values,axis=0)
  a=2.**v;p=a.div(a.sum(axis=1),axis=0)
  maps[name]=p
  for s in g:
   x[name+'_'+s]=x.index.isin(p.index[p.idxmax(axis=1)==s])
  x[name+'_glia']=x.index.isin(p.index[p.idxmax(axis=1)!='Neuron'])
 return x,maps
def fixed(j):
 u=j.elegida
 v=j.index.isin(Q4);wk=~u
 c=j.controles
 out={}
 def add(n,x,y):
  if min(x.sum(),y.sum())>=2:
   assert not (x&y).any()
   out[n]=x.astype(float)/x.sum()-y.astype(float)/y.sum()
 add('media_50',u,wk);add('comunes',u&c,wk&c)
 add('sin4',u&~v,wk);add('comun_sin4',u&~v&c,wk&c)
 add('cuatro',u&v,wk&c)
 add('cuatro_otros',u&v,u&~v)
 for k in ['sin50','perfil_local','local_sin4','local_comun']:
  mask={'sin50':wk,'perfil_local':u|wk,'local_sin4':~v,'local_comun':c}[k]
  out[k]=pd.Series(normalized(j.loc[mask,'b']),index=j[mask].index).reindex(j.index,fill_value=0.)
 return pd.DataFrame(out,index=j.index)
def particular(j):
 wc,maps=extras()
 out={}
 for name,m in wc.loc[j.index].items():
  sel=j.elegida;y=(~sel)&m
  if y.sum()>=3:out['frente_'+name]=sel/sel.sum()-y/y.sum()
  if (sel&m).sum()>=2 and y.sum()>=3:out['dentro_'+name]=(sel&m)/(sel&m).sum()-y/y.sum()
 return pd.DataFrame(out,index=j.index)
def register():
 x=location();wc,maps=extras()
 w=x.join(wc)
 for k,d in maps.items():w=w.join(d.add_prefix('proporcion_'+k+'_'))
 w=w.reset_index(names='gen')
 save(w,'pv_sub_ficha')
def controls(d,a,b,tag,year):
 preds=[]
 if year==2026:
  configs={'cruda':[],'base':CORE0,'tau':CORE0+['braak'],'tau_cerad':CORE0+['braak','cerad'],'otras':CORE0+['tdp','lewy','macro','micro','caa'],'todas':CORE0+['braak','cerad','tdp','lewy','macro','micro','caa']}
  comparisons=[('MCI','AD'),('Control','AD'),('Control','MCI')]
 else:
  configs={'cruda':[]};comparisons=[('Control','LOAD'),('Control','EOAD'),('Control','DS')]
 for left,right in comparisons:
  dd=d[d.dx.isin([left,right])].copy();dd['grupo']=dd.dx.eq(right).astype(float)
  for setup,c in configs.items():
   if left=='Control'and setup not in ('cruda','base','tau'):continue
   if left=='Control'and setup!='cruda':c=[s for s in c if s!='placas']
   u=dd.dropna(subset=c)
   if u.grupo.nunique()<2:continue
   z=u[c].to_numpy(dtype=float)
   if c and np.any(z.std(axis=0)<1.e-10):continue
   Z=np.c_[np.ones(len(u)),(z-z.mean(axis=0))/z.std(axis=0)] if c else np.ones((len(u),1))
   y=u.grupo.to_numpy()
   if np.linalg.matrix_rank(np.c_[Z,y])<len(c)+2:continue
   res=y-Z@np.linalg.lstsq(Z,y,rcond=None)[0]
   vv=min(1.,np.dot(res,res)/np.sum((y-y.mean())**2))
   for tissue,scores0 in [('vecina',b)] +([('placa',a),('delta',a-b.loc[a.index])]if left=='MCI'else []):
    t=regress_many(scores0.loc[u.index],y,Z)
    if t is None:continue
    for co in ['b','li','ls']:
     match=t.perfil.isin(['media_50','sin4','comunes','comun_sin4','cuatro','cuatro_otros'])&(tag in ('cruda','cuantil','resta_abundancia'))
     t.loc[match,'pct_'+co]=100*np.expm1(t.loc[match,co]*np.log(2.))
    preds.append(t.assign(serie=year,contraste=right+'_'+left,tejido=tissue,escala=tag,ajuste=setup,parte_variable=vv,n1=y.sum(),n0=len(y)-y.sum()))
 return preds
def assays():
 x=location();details=[];clin=[];check=[];sh=[]
 for year in YEARS:
  d,A,B=plprep(year,'placas')
  j=x.loc[x.index.intersection(A.columns)]
  W=fixed(j);T=particular(j);ab=pd.concat([A,B],ignore_index=True)
  for mode in ['cruda','cuantil','z','rango','resta_abundancia']:
   t=labels(d,ab,mode)[j.index].to_numpy()
   y=t[:len(A)]-t[len(A):]
   for tag,group in [('base',W)]+([('tipo',T)]if mode in ('cruda','rango')else []):
    scores=y@group.to_numpy()
    for k,name in enumerate(group):
     z=paired(scores[:,k])
     if (not name.startswith(('perfil_local','sin50','local')))and mode in ('cruda','cuantil','resta_abundancia'):z=perc(z)
     details.append(dict(serie=year,familia=tag,metodo=mode,medida=name,n1=(group[name]>0).sum(),n0=(group[name]<0).sum(),**z))
  for g in j[j.elegida].index:
   v=A[g]-B[g]
   # Comprobar la sensibilidad a quitar una proteína sin introducirla en el denominador.
   sel=j.index[j.elegida&(j.index!=g)]
   base=j.index[~j.elegida]
   y=(A[sel]-B[sel]).mean(axis=1)-(A[base]-B[base]).mean(axis=1)
   sh.append(dict(serie=year,omitida=g,**perc(paired(y))))
  if year==2022:continue
  for subset in ['pareados','todos']:
   if subset=='todos':dd,aa,bb=read_case(year)
   else:dd,aa,bb=d,A,B
   j=x.loc[x.index.intersection(aa.columns)]
   W=fixed(j)
   mix=pd.concat([aa,bb],ignore_index=True)
   for mode in ['cruda','cuantil','z','rango','resta_abundancia']:
    src=labels(d,mix,mode)
    scores=src[j.index]@W
    a=scores.iloc[:len(aa)].set_axis(aa.index,axis=0);b=scores.iloc[len(aa):].set_axis(bb.index,axis=0)
    out=controls(dd,a,b,mode,year)
    for u in out:clin.append(u.assign(muestras=subset,fondo=len(j),diana=int(j.elegida.sum())))
  print('serie',year,flush=True)
 stored=pd.DataFrame(details)
 c=pd.concat(clin,ignore_index=True)
 for q in [stored,c]:q['holm']=holm(q.p)
 v=tab('pv_sub_placas_clinica')
 base=v[v.panel.isin(['media_50','perfil_local'])&v.ajuste.eq('base')].copy()
 base['tejido']=base.tejido.replace({'diferencia':'delta'})
 u=c.query("contraste=='AD_MCI' and muestras=='pareados' and escala=='cruda' and ajuste=='base'")
 b=base.merge(u,left_on=['panel','tejido'],right_on=['perfil','tejido'],validate='1:1')
 assert len(b)==6 and np.allclose(b.b_x,b.b_y)and np.allclose(b.r_x,b.r_y)
 for nm,t in dict(sitio=stored,clinica=c,omite=pd.DataFrame(sh)).items():save(t,'pv_sub_control_'+nm)
 print(stored.query("metodo=='cruda' and medida in ['comunes','comun_sin4','sin4','frente_endo_lyso','frente_paas_mas']").loc[:,['serie','medida','n1','n0','positivos','cambio_b','p','holm']].round(5).to_string(index=False),flush=True)
 print(u[u.perfil.eq('media_50')][['perfil','tejido','n','r','p']].round(4).to_string(index=False),flush=True)
if __name__=='__main__':register();assays()
