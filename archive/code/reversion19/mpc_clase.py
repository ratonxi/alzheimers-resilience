from mpc_local import *
from mpc_maxt import maxT
from seattle_balance import NL,INH,GLIA
NC=NL+INH
def combine(group,reg,tech=None,minimum=None,tag=''):
 vars0=['AT8','MPC2','MPC1','M_ref','M_PDH','M_mpc1','M_rel','M_PDHrel','prof','ln','balance','gex_cel','long5','M_umi']
 a=pd.concat([region(stem,reg,tech)[vars0].assign(clase=stem).reset_index() for stem in group],ignore_index=True)
 nums=a.groupby('id').size()
 if minimum is None:minimum=len(group)
 q=a.groupby('id')[vars0].mean().loc[nums[nums>=minimum].index]
 q['n_clases']=nums
 counts=nums.reindex(q.index)
 q['M_umi']=a.groupby('id').M_umi.min()
 m=a.pivot(index='id',columns='clase',values='MPC2').loc[q.index]
 q['M_med']=m.median(axis=1)
 q['M_ar']=np.log2(np.exp2(m).mean(axis=1))
 q['M_sd']=m.std(axis=1)
 q=q.drop(columns='AT8')
 return q.add_suffix(tag)
def attach(q,reg):
 d=join0(q)
 for k in ['AT8','placas','NeuN','nAT8']:d[k]=d[k+'_'+reg]
 return d
def quick(g,x,y,cc):
 if len(g)<len(cc)+6:return None
 u=g[[x,y]+cc].dropna()
 if len(u)<len(cc)+6 or (u.std()<1.e-10).any():return None
 if np.linalg.matrix_rank(matrix(u,cc))!=len(cc)+1:return None
 try:
  z=regress(u,x,y,cc);r=regress(u.rank(),x,y,cc)
 except AssertionError:return None
 return z|dict(r_rangos=r['r'],p_rangos=r['p'])
def register(out,g,meta,cc,x='AT8',y='MPC2',name='base'):
 f=quick(g,x,y,cc)
 if f:out.append(meta|dict(modelo=name,controles=' '.join(cc),exposicion=x,senal=y,**f))
def main():
 rows=[];ratios=[];cover=[];R0={};maxt=[];other=[]
 for reg in HTREG+['MTG','DFC']:
  print(reg,flush=True)
  nf={s:region(s,reg) for s in NC+GLIA}
  ns=combine(NC,reg)
  for n,s in enumerate(NC):
   w=nf[s]
   ns[s]=w.MPC2
  for key,sub,adj in [('todas',ns,C0),('con',ns,C1)]:
   t=attach(sub,reg).dropna(subset=['AT8']+adj)
   if reg=='ITG' and len(t)>len(adj)+5:
    a=maxT(t,t[NC+['MPC2']].to_numpy(),adj,index=len(NC),seed=63192746)
    b=maxT(t,t[NC+['MPC2']].to_numpy(),adj,index=NC.index('Lamp5'),seed=63192746)
    for x,f in [('media',a),('Lamp5',b)]:maxt.extend([dict(grupo=key,senal=x,**z) for z in f])
  for group,stems,minn in [('neurona',NC,None),('neuro6',NC,6),('neurona_sin_Lamp5',[i for i in NC if i!='Lamp5'],None),('inter',INH,None),('excit',NL,None),('glia',GLIA,None)]:
   t=attach(combine(stems,reg,minimum=minn),reg)
   R0[reg,group]=t
   meta=dict(region=reg,clase=group)
   for label,cc in [('base',C0),('NeuN',C1),('calidad',C0+['balance','gex_cel','ln','long5']),('completa',C1+['balance','gex_cel','ln','long5']),('global',C0+['braak','cerad','act']),('anatomia',C0+['derecho','rel_itg'])]:
    register(rows,t,meta,cc,name=label)
   for name in ['MPC1','M_ref','M_PDH','M_rel','M_PDHrel','M_mpc1','M_ar','M_med','M_sd']:
    register(rows,t,meta,C0,y=name,name='alternativa')
   cover.append(meta|dict(n=len(t),min_umi=t.M_umi.median(),m_n=t.n_clases.median()))
   for name,cc in [('MRI',RATIO if reg=='ITG' else ANAT),('clinica',BASE_SEA),('otras',BASE_SEA+COP_SEA)]:
    register(rows,t[t.con_mri],meta,cc,x='MPC2',y='memoria',name=name)
   if reg not in HTREG:continue
   for score in ['AT8','placas','NeuN','memoria']:
    for w in ['MPC2','MPC1','M_ref']:
     valid=t[t.con_mri] if score=='memoria' else t
     v=valid[[score,w]].dropna()
     if len(v)>9:
      rr=stats.spearmanr(v[score],v[w])
      other.append(meta|dict(estado=score,senal=w,n=len(v),r=rr.statistic,p=rr.pvalue))
  for stem in NC+GLIA:
   c=nf[stem];meta=dict(region=reg,clase=stem)
   for tag,cc in [('base',C0),('NeuN',C1)]:
    register(rows,c,meta,cc,name=tag)
   ref=combine([s for s in (NC if stem in NC else GLIA) if s!=stem],reg,tag='_r')
   f=c.join(ref,how='inner')
   for k in ['MPC2','prof','long5','ln','gex_cel','balance']:
    f['D_'+k]=f[k]-f[k+'_r']
   adj=['edad','mujer','placas','D_prof']
   for tag,cc in [('otras',adj),('comparar_NeuN',adj+['NeuN']),('comparar_calidad',adj+['D_long5','D_ln','D_gex_cel','D_balance'])]:
    register(rows,f,meta,cc,y='D_MPC2',name=tag)
  for left,right in [('neurona','glia'),('inter','excit'),('inter','glia'),('excit','glia'),('neurona_sin_Lamp5','glia')]:
   fields=['prof','long5','ln','MPC2','MPC1','M_mpc1','M_rel','gex_cel','balance']
   a=R0[reg,left].join(R0[reg,right][fields].add_suffix('_2'),how='inner')
   for k in fields:a['D_'+k]=a[k]-a[k+'_2']
   meta=dict(region=reg,clase=left+'-'+right)
   for tag,cc in [('base',['edad','mujer','placas','D_prof']),('NeuN',['edad','mujer','placas','D_prof','NeuN']),('calidad',['edad','mujer','placas','D_prof','D_long5','D_balance','D_ln','D_gex_cel'])]:
    for k in ['D_MPC2','D_MPC1','D_M_mpc1','D_M_rel']:register(rows,a,meta,cc,y=k,name=tag)
 for left,right in [('ITG','STG'),('ITG','V1C'),('STG','V1C'),('ITG','MTG'),('ITG','DFC'),('MTG','DFC')]:
  for key in ['neurona','neuro6','neurona_sin_Lamp5','glia','inter','excit','Lamp5']:
   t1,t2=[region(key,r) if key=='Lamp5' else R0[r,key] for r in [left,right]]
   meta=dict(region=left+'-'+right,clase=key,igual_tecnica=int(NREG[left]==NREG[right]))
   fields=['MPC2','MPC1','M_mpc1','M_rel','AT8','placas','NeuN','prof','balance','long5','gex_cel','ln']
   g=t1.join(t2[fields].add_suffix('_2'),how='inner')
   for f in fields:g['m_'+f]=(g[f]+g[f+'_2'])/2;g['d_'+f]=g[f]-g[f+'_2']
   for tag,x,y,cc in [('media','m_AT8','m_MPC2',['edad','mujer','m_placas','m_prof']),('dif','d_AT8','d_MPC2',['d_placas','d_prof']),
     ('dif_NeuN','d_AT8','d_MPC2',['d_placas','d_prof','d_NeuN']),('dif_calidad','d_AT8','d_MPC2',['d_placas','d_prof','d_ln','d_gex_cel','d_balance','d_long5']),
     ('otra','AT8','MPC2_2',['edad','mujer','placas','prof_2']),('interna','AT8','MPC2',C0+['AT8_2','placas_2','MPC2_2']),
     ('compuesta','AT8','d_MPC2',['edad','mujer','placas','d_prof','AT8_2']),('regional','d_AT8','d_M_mpc1',['d_placas','d_prof'])]:
    register(ratios,g,meta,cc,x,y,tag)
 allobs=pd.DataFrame(rows);rat=pd.DataFrame(ratios)
 for frame in [allobs,rat]:
  frame['holm']=holm(frame.p);frame['q']=bh(frame.p)
 save(allobs,'mpc_clases');save(rat,'mpc_regiones');save(cover,'mpc_clase_cobertura');save(maxt,'mpc_max_clases');save(other,'mpc_crudo_clases')
 z=allobs.query("region=='ITG' and clase in ['neurona','neurona_sin_Lamp5','glia','neurona-glia','Lamp5'] and modelo in ['base','NeuN','otras','calidad'] and senal in ['MPC2','D_MPC2']")
 print(report(z,'clase modelo n r r_rangos p p_ols q',5))
 print(report(rat.query("clase=='neurona' and modelo in ['dif','media']"),'region modelo n r p q',5))
if __name__=='__main__':main()
