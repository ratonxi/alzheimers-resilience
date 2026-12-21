"""Permutar por donante y cuantificar por separado los efectos intra e interdonante."""
from r6_pan_sea import *
from r6_geo import component,unit
from base import regress
NPERM=99999
BOOTS=9999
def matrices():
 t=targets().sort_values(['clase','senal']).reset_index(drop=True)
 z={cl:prepare(cl,t.senal.unique())for cl in CLA.values()}
 ds={}
 for ix in [1,2]:
  for a,tech in [('MTG',V3),('DFC',V3),('ITG',HT),('STG',HT)]:
   x,c=value(z,a,tech,'I2-E',ix);parts=[]
   for cl,u in t.groupby('clase',sort=True):
    e,g=value(z,a,tech,cl,ix)
    assert x.index.isin(e.index).all()
    v=g.loc[x.index,u.senal].to_numpy()*np.sign(u.z_geo).to_numpy()[None,:]
    parts.append(v)
   y=pd.DataFrame(np.column_stack(parts),index=x.index,columns=t.index)
   ds[ix,a]=x,y
  for a,b in [('MTG','DFC'),('ITG','STG')]:
   x,y=ds[ix,a];q,s=ds[ix,b]
   ids=x.index.intersection(q.index)
   for op,name in [(1,'+'),(-1,'-')]:
    den=2 if op==1 else 1
    ds[ix,a+name+b]=(x.loc[ids]+op*q.loc[ids])/den,(y.loc[ids]+op*s.loc[ids])/den
 return t,ds
def specs(G):
 return {'todos':np.arange(len(G)),'sin':np.flatnonzero(G.clasificadores.eq(0)),'con':np.flatnonzero(G.clasificadores.gt(0)),**{g:s.index.to_numpy()for g,s in G.groupby('clase')}}
def settings(g,y,how,region,eq):
 dep=['prof0','prof1','prof9'] if eq else ['prof'+str(c)for c in LEX[g]]
 core=['edad','mujer'] if '-'not in region else []
 if y=='memoria':return ANAT+([] if how=='especifico' else dep)+(['balance','rinlocal','ln']if how=='calidad' else [])
 return core+dep+(['balance','rinlocal','ln']if how=='calidad' else [])
def perm(t,info,x,region,var,model,nrep,seed,ranking=0):
 eq=model!='especifico';q=join0(info)
 if var=='memoria':q=q[q.con_mri]
 cc=settings('I2-E',var,model,region,True)
 cc=[g for g in cc if q[g].std()>1.e-9]
 q=q.dropna(subset=[var]+cc)
 n=len(q);p=len(t)
 mx=x.loc[q.index].to_numpy()
 b=q[var].to_numpy()*(-1 if var=='memoria' else 1)
 if ranking:
  mx=stats.rankdata(mx,axis=0);b=stats.rankdata(b)
  for col in cc:q[col]=stats.rankdata(q[col])
 assert np.isfinite(mx).all() and len(t)==102
 groups={};obs=np.zeros(p);operm=np.empty((nrep,p))
 rng=np.random.default_rng(seed)
 ip=rng.permuted(np.broadcast_to(np.arange(n),(nrep,n)),axis=1)
 for cl,g in t.groupby('clase'):
  ac=[j for j in settings(cl,var,model,region,eq) if j in cc]
  H,df=component(q,ac);j=g.index.to_numpy();target=unit(H@b)
  vals=unit(H@mx[:,j]);obs[j]=target@vals
  perm_u=unit(H@target[ip].T).T
  operm[:,j]=perm_u@vals
  groups[cl]=(ac,len(j))
 pts=[];sub=specs(t)
 for tag,ix in sub.items():
  g=obs[ix]
  base=operm[:,ix]
  n1=len(g)
  yes=(g>0).sum()
  win=(base>0).sum(1)
  mean=base.mean(1)
  vm=unit(mx[:,ix].mean(1)-mx[:,ix].mean())
  H0,_=component(q,cc);r0=unit(H0@b)@unit(H0@vm)
  pvalue=lambda u,v: (1+(np.abs(u)>=abs(v)-1e-12).sum())/(nrep+1)
  pts.append(dict(serie=region,outcome=var,control=model,escala='rangos' if ranking else 'lineal',panel=tag,n=n,genes=n1,favor=yes,proporcion=yes/n1,frecuencia_esperada=win.mean(),p_signo=pvalue(win-n1/2,yes-n1/2),p_positiva=(1+(win>=yes).sum())/(nrep+1),
     li_signo=np.quantile(win,.025),ls_signo=np.quantile(win,.975),media=g.mean(),promedio_r=r0,p_media=pvalue(mean,g.mean()),sd_media=mean.std(),B=nrep))
 return pts
def dif(t,ds,ix=1):
 res=[];out=[]
 for a,b in [('ITG','STG'),('MTG','DFC')]:
  u,ma=ds[ix,a+'+'+b];v,da=ds[ix,a+'-'+b]
  keep=u.tau_r.notna()&v.tau_r.notna();ids=u.index[keep]
  for mode in ['comun','calidad']:
   vals=[]
   for label,x,w,reg in [('promedio',u,ma,a+'+'+b),('diferencia',v,da,a+'-'+b)]:
    cc=settings('I2-E','tau_r',mode,reg,True)
    h=join0(x.loc[ids])
    cc=[c for c in cc if h[c].std()>1e-9]
    vals.append((label,h,w.loc[ids],cc))
   idx=ids
   for _,q,_,cc in vals:idx=idx.intersection(q.dropna(subset=['tau_r']+cc).index)
   n=len(idx)
   rng=np.random.default_rng(600101);bins=rng.multinomial(n,[1/n]*n,size=BOOTS)
   weights=np.vstack([np.ones(n),bins]);grp=specs(t)
   table=[]
   for label,q,w,cc in vals:
    qq=q.loc[idx].copy();w=w.loc[idx]
    X=np.column_stack([w.values[:,j].mean(1)for j in grp.values()])
    A=np.c_[np.ones(n),st(qq[cc].to_numpy(float))]
    Z=np.c_[X,qq.tau_r]
    # Residuos tras proyección ponderada por las multiplicidades bootstrap.
    rc=[]
    for start in range(0,len(weights),400):
     wt=weights[start:start+400]
     M=A.T*wt[:,None,:];I=M@A;H=np.linalg.pinv(I)@(M@Z);e=(Z-A@H)*np.sqrt(wt[:,:,None])
     s=np.linalg.norm(e,axis=1);r=(e[:,:,-1,None]*e[:,:,:-1]).sum(1)/(s[:,-1,None]*s[:,:-1])
     r[np.linalg.matrix_rank(I)<len(cc)+1]=np.nan
     rc.append(r)
    rc=np.vstack(rc)
    for j,key in enumerate(grp):
     qq['media']=X[:,j]
     f=regress(qq,'tau_r','media',cc)
     assert np.isclose(f['r'],rc[0,j])
     pred=regress(qq,'media','tau_r',cc)
     out.append(dict(par=a+'-'+b,control=mode,subtipo=ix-1,modelo=label,panel=key,genes=len(grp[key]),mejora_tau=pred['mejora'],mejora_favor=pred['favor'],**f))
    table.append(rc)
   gap=table[0]-table[1]
   for j,key in enumerate(grp):
    difs=gap[1:,j]
    l,h=np.nanquantile(difs,[.025,.975])
    res.append(dict(par=a+'-'+b,control=mode,subtipo=ix-1,panel=key,n=n,r_entre=table[0][0,j],r_dentro=table[1][0,j],d=gap[0,j],li=l,ls=h,B=np.isfinite(difs).sum()))
 return res,out
def main():
 t,d=matrices();ans=[]
 for i,(reg,var)in enumerate([('MTG+DFC','braak'),('MTG+DFC','memoria'),('ITG','tau_r'),('ITG-STG','tau_r'),('ITG+STG','tau_r'),('MTG+DFC','tau_r'),('MTG-DFC','tau_r')]):
  for ix in [1,2]:
   for m in ['especifico','comun','calidad']:
    for ranks in [0,1]:
     if ranks and m!='especifico':continue
     reps=NPERM if ix==1 and i<4 and m in ['especifico','comun'] else 9999
     o=perm(t,*d[ix,reg],reg,var,m,reps,304131+i,ranking=ranks)
     ans.extend([r|dict(subtipo=ix-1,prefijado=i<4)for r in o])
  print(reg,var,flush=True)
 f=pd.DataFrame(ans);sel=f.prefijado&f.subtipo.eq(0)&f.control.eq('especifico')&f.escala.eq('lineal')&f.panel.eq('todos')
 assert sel.sum()==4
 f.loc[sel,'holm4']=holm(f.loc[sel,'p_signo'])
 f.loc[sel,'holm8_sig']=holm(np.r_[f.loc[sel,'p_signo'],f.loc[sel,'p_media']])[:4]
 f.loc[sel,'holm8_med']=holm(np.r_[f.loc[sel,'p_signo'],f.loc[sel,'p_media']])[4:]
 f['qsigno']=bh(f.p_signo);f['qmedia']=bh(f.p_media)
 save(f,'r6_pan_concordancia')
 print(f[sel][['serie','outcome','n','favor','li_signo','ls_signo','p_signo','holm4','media','p_media','holm8_med']].round(5).to_string(index=False),flush=True)
 l=[];g=[]
 for ix in [1,2]:
  p,r=dif(t,d,ix);l+=p;g+=r
 z=pd.DataFrame(g);z['q']=bh(z.p);save(z,'r6_pan_entre');save(l,'r6_pan_cambio')
 print(pd.DataFrame(l).query("panel=='todos'").round(5).to_string(index=False))
if __name__=='__main__':main()
