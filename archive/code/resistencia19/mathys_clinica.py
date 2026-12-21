"""Solo las claves públicas del estudio de seis regiones. Comparaciones por individuo."""
from mathys_asignar import file,markers,read,save,np,pd,stats,R
from rosmap_sst import single
from externos_tejido import holm
import itertools,math
base=['edad','sexo','horas']
def grupos():
 m=markers()
 s=m[m.gene.eq('SST')]
 a=s.loc[(s.dif>=.20)&s.avg_log2FC.gt(.5),'cluster'].to_list()
 b=m.loc[m.cluster.str.contains(' SST '),'cluster'].unique().tolist()
 c=s.cluster.tolist()
 l=m.loc[m.cluster.str.contains(' LAMP5 '),'cluster'].unique().tolist()
 bridge=read(R/'mathys_cruce.tsv')
 k=bridge.loc[bridge.coincide=='Sst','cluster'].tolist()
 j=bridge.loc[bridge.coincide.isin(['Sst','Sst-Chodl']),'cluster'].tolist()
 assert list(map(len,(a,b,c,l)))==[4,2,5,3]
 assert not set(a)&set(l)
 assert len(k)>0
 return dict(cuatro=a,literal=b,amplio=c,lamp5=l,puente=k,con_chodl=j)
def clasificar():
 ref=grupos()
 a=read(file('Mathys_UCSC.tsv'))
 assert len(a)==1353074 and a.cellName.is_unique and a.notna().all().all()
 ix=['Individual','Region']
 q=a.groupby(ix+['Major_Cell_Type']).size().unstack(fill_value=0)
 q['total']=q.sum(axis=1)
 q['neur']=q.Inh+q.Exc
 assert q.Inh.sum()==159838
 f=a[a.Major_Cell_Type=='Inh'].groupby(ix+['Sub_Cell_Type']).size().unstack(fill_value=0)
 assert f.shape[1]==23 and set(f.columns)==set(markers().cluster)
 assert set(f.index)==set(q.index) and (f.sum(axis=1).reindex(q.index)==q.Inh).all()
 for marker,names in ref.items():
  q[marker]=f[names].sum(axis=1)
 q=q.join(f,validate='1:1')
 d=read(file('Mathys_T1.tsv')).rename(columns={'subject':'Individual','region':'Region','pmi':'horas','msex':'sexo'})
 assert len(d)==283 and d.Individual.nunique()==48 and d.library_id.is_unique
 assert d.groupby('Individual')[['sexo','horas','age_death','pathAD','clinicalDiag']].nunique().max().max()==1
 d['edad']=d.age_death.map({'(75,80]':0,'(80,85]':1,'(85,90]':2,'90+':3})
 assert d.edad.notna().all() and set(d.sexo)=={0,1}
 assert set(d.pathAD)=={'AD','non-AD'} and set(d.clinicalDiag)=={'AD dementia','no dementia'}
 d['conservada']=d.clinicalDiag.eq('no dementia').astype(int)
 d['patologia']=d.pathAD.eq('AD').astype(int)
 assert set(d.set_index(ix).index)==set(q.index)
 u=q.join(d.set_index(ix),validate='1:1').reset_index().set_index('Individual')
 for var in ['cuatro','literal','amplio','lamp5','puente','con_chodl']+f.columns.tolist():
  u['lg_'+var]=np.log((u[var]+.5)/(u.Inh+1))
 u['lg_razon']=np.log((u.cuatro+.5)/(u.lamp5+.5))
 u['lg_neuronas']=np.log((u.cuatro+.5)/(u.neur+1))
 u['lg_total']=np.log((u.cuatro+.5)/(u.total+1))
 return u,f.columns.tolist()
def ajuste(d,y,x,terms):
 assert d.index.is_unique and d[x].nunique()==2 and d[x].value_counts().min()>=5
 res=single(d,d[x],terms,y)
 scale=res['sd_x']
 eff=res['coef'];lo=res['li']/scale;hi=res['ls']/scale
 return dict(n=len(d),uno=int(d[x].sum()),cero=int((1-d[x]).sum()),coef=eff,li=lo,ls=hi,
             cambio=100*np.expm1(eff),cambio_li=100*np.expm1(lo),cambio_ls=100*np.expm1(hi),r=res['r'],p=res['p'],gl=len(d)-len(terms)-2)
def descripcion(u):
 rows=[];demog=[]
 for (zona,pat,g),d in u.groupby(['Region','patologia','conservada']):
  row=dict(region=zona,patologia=pat,sin_demencia=g,n=len(d),nucleos=d.total.sum(),inhibidoras=d.Inh.sum(),neuronas=d.neur.sum(),
           min_inh=d.Inh.min(),mediana_inh=d.Inh.median(),max_inh=d.Inh.max(),min_sst=d.cuatro.min(),mediana_sst=d.cuatro.median(),max_sst=d.cuatro.max())
  for n in grupos_cache:
   row[n+'_suma']=d[n].sum()
   row[n+'_pct_mediana']=100*(d[n]/d.Inh).median()
  rows.append(row)
 for (pat,g),d in u[u.Region=='MT'].groupby(['patologia','conservada']):
  demog.append(dict(patologia=pat,sin_demencia=g,n=len(d),edad_75_80=(d.edad==0).sum(),edad_80_85=(d.edad==1).sum(),edad_85_90=(d.edad==2).sum(),edad_90_mas=(d.edad==3).sum(),sexo1=int(d.sexo.sum()),pmi_mediana=d.horas.median()))
 save(pd.DataFrame(rows).query('patologia==1'),'mathys_cobertura')
 save(pd.DataFrame(demog).query('patologia==1'),'mathys_edad')
def permutation(t,strata):
 blocks=[]
 for _,s in t.groupby(strata):
  a=int(s.conservada.sum());n=len(s)
  if not 0<a<n:continue
  mat=np.zeros((math.comb(n,a),n))
  for j,inds in enumerate(itertools.combinations(range(n),a)):mat[j,list(inds)]=1
  blocks.append((s,mat))
 targets=['MT','MT_PFC']
 fixed=sum((s.conservada.values-s.conservada.mean())@s[targets].values for s,m in blocks)
 den=sum(((s.conservada-s.conservada.mean())**2).sum() for s,m in blocks)
 sims=np.zeros((1,2))
 for s,m in blocks:
  sims=(sims[:,None,:]+((m-m.mean(axis=1,keepdims=True))@s[targets].values)[None,:,:]).reshape(-1,2)
  assert len(sims)<1_000_000
 probs=np.mean(np.abs(sims)>=np.abs(fixed)-1.e-10,axis=0)
 assert np.min(np.abs(sims-fixed).max(axis=1))<1.e-8 and np.all(probs>0)
 q=holm(probs)
 df=pd.concat([s for s,m in blocks])
 for j,v in enumerate(targets):
  yield dict(bloques='_'.join(strata),contraste=v,n=len(df),sin_demencia=int(df.conservada.sum()),estratos=len(blocks),asignaciones=len(sims),coef=fixed[j]/den,cambio=100*np.expm1(fixed[j]/den),p=probs[j],p_holm=q[j])

grupos_cache=grupos()
def main():
 t,sub=clasificar()
 descripcion(t)
 rs=[];rows=[];ext=[];perms=[]
 mt=t[t.Region=='MT'].copy();pf=t[t.Region=='PFC'].copy()
 assert set(mt.index)==set(pf.index)
 for v in ['cuatro','literal','amplio','lamp5','razon','neuronas','total','puente','con_chodl']:
  col='lg_'+v
  u=mt[base+['patologia','conservada']].copy()
  u['MT']=mt[col];u['PFC']=pf[col].reindex(u.index)
  u['MT_PFC']=u.MT-u.PFC
  pos=u[u.patologia==1]
  assert len(pos)==26 and pos.conservada.sum()==11
  if v=='cuatro':
   for strata in [['edad'],['edad','sexo']]:perms.extend(permutation(pos,strata))
  for contrast in ['MT','MT_PFC','PFC']:
   for kind,d,x,terms in [('patologia_AD',pos,'conservada',base),('edades_comunes',pos[pos.edad<3],'conservada',base),('sin_ajustes',pos,'conservada',[]),
                          ('todas',u,'conservada',base+['patologia']),('sin_demencia',u[u.conservada==1],'patologia',base)]:
    result=ajuste(d,contrast,x,terms)
    mainrow=kind=='patologia_AD' and contrast in ['MT','MT_PFC'] and v=='cuatro'
    if mainrow:
     loo=np.array([ajuste(d.drop(index=ind),contrast,x,terms)['cambio'] for ind in d.index])
     result.update(min_sin_una=loo.min(),max_sin_una=loo.max(),mismo_signo=int((loo*result['cambio']>0).sum()))
    rs.append(dict(tipo=v,contraste=contrast,grupo=kind,principal=int(mainrow),**result))
 for area,b in t[t.patologia==1].groupby('Region'):
  assert b.conservada.value_counts().min()>=5
  for v in ['cuatro','literal','amplio','lamp5','razon','neuronas','total']+sub:
   result=ajuste(b,'lg_'+v,'conservada',base)
   rows.append(dict(region=area,tipo=v,**result))
 f=pd.DataFrame(rs);idx=f.principal.eq(1)
 assert idx.sum()==2
 f.loc[idx,'p_holm']=holm(f.loc[idx,'p'])
 g=pd.DataFrame(rows);assert len(g)==180
 g['q_180']=stats.false_discovery_control(g.p.values)
 assert abs(g.query("region=='MT' and tipo=='cuatro'").coef.iloc[0]-f.query("principal==1 and contraste=='MT'").coef.iloc[0])<1.e-9
 save(f,'mathys_clinica');save(g,'mathys_seis');save(pd.DataFrame(perms),'mathys_exacta')
 cols='tipo contraste grupo n cambio cambio_li cambio_ls r p p_holm'.split()
 print(f[(f.tipo.isin(['cuatro','puente','con_chodl','razon']))&f.grupo.eq('patologia_AD')][cols].round(4).to_string(index=False),flush=True)
 print(pd.DataFrame(perms).round(5).to_string(index=False),flush=True)
 print('q <.05',g.q_180.lt(.05).sum(),'de',len(g),flush=True)
if __name__=='__main__':main()
