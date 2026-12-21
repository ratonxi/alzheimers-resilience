"""Comparisons of regions within brain and difference of those contrasts across groups, hypothesis-generating."""
from tau73_estados import *
from tau73_ratones import two
def assemble():
 d=freq(True);clocks0=verify_locomotion(clocks(run_dur(d)));burst=read_burst()
 old=pd.read_csv(R/'tau73_elli_dos_estados.tsv',sep='\t')
 t=[]
 for zone in ('sup','prof','ca1'):
  for label in ('WT','antes'):
   obs=burst[zone,label][0];rest=d['reposo','RS',zone,label];mov=d['mov','RS',zone,label]
   ij=[0,1,3,4,5]if zone=='sup'and label=='antes'else list(range(6))
   for j,(idx,p,q,v)in enumerate(zip(ij,rest,mov,obs,strict=True)):
    x,y=10.**p,10.**q
    a,b=next((a,b)for i,a,b in clocks0[label]if i==idx)
    h=dict(zona=zone,etapa=label,pos=idx,indice=(v*v).mean(),raiz=v.mean(),pos_frac=(v>0).mean(),indice_cond=(v[v>0]**2).mean(),
            media_r=x.mean(),media_m=y.mean(),log_r=p.mean(),log_m=q.mean(),n_obs=len(v),n_reposo=len(p),n_mov=len(q))
    for cutoff in [.05,.1,.2]:h['tope'+str(int(cutoff*100))]=np.minimum(v*v,cutoff).mean()
    for state,f in [('reposo',x),('mov',y)]:
     h[state]=benchmark(f,600,.002)['indice'].mean()
    for name,r,u in [('medidos',a,b),('resto_reposo',600-b,b),('resto_mov',a,600-a)]:
     if zone=='prof':values=summary(x,y,r,u,.002,True)
     else:
      sel=old.query("area==@zone and etapa==@label and bloque==@j+1 and refrac_ms==2 and fases==@name")
      assert len(sel)==1
      values=sel.iloc[0];assert abs(h['indice']-values['indice'])<1.e-10
     for k in ('indep','igual','inverso','min','max'):
      h[name+'_'+k]=values['indice_'+k]
    t.append(h)
 return pd.DataFrame(t)
def results(t):
 t=t.copy()
 response=['indice','raiz','pos_frac','indice_cond','log_r','log_m','tope5','tope10','tope20']
 tests=['reposo','mov']+['medidos_'+k for k in ('indep','igual','inverso')]+['resto_reposo_indep','resto_mov_indep']
 for k in tests:t['res_'+k]=t.indice-t[k];response.append('res_'+k)
 desc=t.drop(columns='pos').groupby(['zona','etapa'],as_index=False).mean()
 out(desc,'elli_capas')
 ls=[];between=[];ext=[];rr=[]
 def bounds(group,phase,flip=False):
  low,high=group.indice-group[phase+'_max'],group.indice-group[phase+'_min']
  return (-high.mean(),-low.mean())if flip else (low.mean(),high.mean())
 for zone in ('sup','prof','ca1'):
  x=t[t.zona==zone]
  a,b=[x[x.etapa==v]for v in ('antes','WT')]
  for k in response:
   y=np.r_[a[k],b[k]];s=np.r_[np.ones(len(a)),np.zeros(len(b))]
   ls.append(dict(area=zone,medida=k,**two(y,s)))
  for name in ['medidos','resto_reposo','resto_mov']:
   v,w=bounds(a,name);p,q=bounds(b,name)
   ext.append(dict(area=zone,fases=name,wt_min=p,wt_max=q,pre_min=v,pre_max=w,delta_min=v-q,delta_max=w-p))
 for area,barea in [('prof','ca1'),('prof','sup'),('sup','ca1')]:
  a=t[t.zona==area].set_index(['etapa','pos']).sort_index()
  b=t[t.zona==barea].set_index(['etapa','pos']).sort_index()
  shared=a.index.intersection(b.index)
  a=a.loc[shared];b=b.loc[shared]
  for k in response:
   y=a[k]-b[k];s=(y.index.get_level_values(0)=='antes').astype(float)
   r=two(y.values,s)
   rec=dict(region1=area,region2=barea,medida=k,**r)
   for label in ('WT','antes'):
    v,w=a.loc[label,k].to_numpy(),b.loc[label,k].to_numpy()
    lo=np.sort(v)-np.sort(w);hi=np.sort(v)-np.sort(w)[::-1]
    obs=v-w
    diffs=v[:,None]>w[None,:]
    minpos,maxpos=[int(diffs[linear_sum_assignment(diffs.astype(int),maximize=mx)].sum())for mx in [False,True]]
    rec.update({label+'_sd_min':lo.std(ddof=1),label+'_sd_max':hi.std(ddof=1),label+'_sd':obs.std(ddof=1),
         label+'_pos':sum(obs>0),label+'_pos_min':minpos,label+'_pos_max':maxpos})
    assert lo.std()<=obs.std()+1.e-10 and obs.std()<=hi.std()+1.e-10
   between.append(rec)
  for name in ['medidos','resto_reposo','resto_mov']:
   z=np.array([bounds(g.loc[label],name,neg)for g,label,neg in [(a,'antes',False),(b,'antes',True),(a,'WT',True),(b,'WT',False)]]).sum(0)
   rr.append(dict(region1=area,region2=barea,fases=name,delta_delta_min=z[0],delta_delta_max=z[1]))
 for k,x in [('capas_directas',ls),('capas_interaccion',between)]:
  df=pd.DataFrame(x);df['holm_tres']=df.groupby('medida').p_ex.transform(holm);df['holm_total']=holm(df.p_ex);out(df,'elli_'+k)
  if k.endswith('interaccion'):
   print(df.query("medida in ('indice','raiz','tope10','res_medidos_indep')")[['region1','region2','medida','d','p_ex','holm_tres','holm_total','min_loo','max_loo']].round(5).to_string(index=False),flush=True)
 out(ext,'elli_capas_residuo');out(rr,'elli_capas_limites')
 print(desc[['zona','etapa','indice','raiz','pos_frac','media_r','media_m','medidos_min','medidos_max']].round(5).to_string(index=False))
 print(pd.DataFrame(rr).round(5).to_string(index=False))
if __name__=='__main__':results(assemble())
