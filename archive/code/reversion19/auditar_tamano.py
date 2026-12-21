from cognicion_larga import *
def estimate(r,p,axis):
 # Choose an interior, nontrivial probability without using any other trait in the estimation of n.
 im=np.nanargmin(abs(p-.3),axis=axis)
 a=np.take_along_axis(abs(r),np.expand_dims(im,axis),axis=axis).squeeze(axis)
 b=np.take_along_axis(p,np.expand_dims(im,axis),axis=axis).squeeze(axis)
 lo=np.full(len(a),3);hi=np.full(len(a),1401)
 for i in range(12):
  mid=(lo+hi)//2
  p0=pt(a,mid)
  lo=np.where(p0>b,mid,lo);hi=np.where(p0<=b,mid,hi)
 n=np.where(abs(pt(a,lo)-b)<abs(pt(a,hi)-b),lo,hi)
 return n,im
def pt(r,n):
 return 2*stdtr(n-2,-abs(r)*np.sqrt((n-2)/(1-r**2)))
def booknum():
 return CalamineWorkbook.from_path(str(F/'NIHMS1932299-supplement-2.xlsx'))
def cols(w,j):
 t=w.get_sheet_by_index(j).to_python()
 jj=[i for i,v in enumerate(t[3]) if v!='']
 assert all(t[4][m:m+3]==['bicor','pvalue','numObs'] for m in jj)
 vals=np.array([[row[u:u+3] for u in jj] for row in t[5:]],dtype=float)
 labs=[str(t[3][i]).strip('†') for i in jj]
 return np.array([s[1] for s in t[5:]]),labs,*[vals[:,:,q] for q in range(3)]
def audit(j,w):
 names,labs,r,p,n=cols(w,j)
 assert len(labs)==51 and np.isfinite(r).all() and np.isfinite(n).all() and np.isfinite(p).all()
 a,b=r.shape;assert (np.ptp(n,axis=0)==0).all()
 nx,selected=estimate(r,p,1)
 ny,picked=estimate(r,p,0)
 orig=pt(r,n)
 new=pt(r,nx[:,None]);new0=pt(r,ny[None,:])
 byp=np.abs(p-new);byc=np.abs(p-new0)
 leave=selected[:,None]!=np.arange(b)[None,:]
 leave0=picked[None,:]!=np.arange(a)[:,None]
 cap=np.minimum(n,nx[:,None])
 cap_p=pt(r,cap)
 stats0=dict(tabla=j,filas=a,rasgos=b,n=a*b,n_publicado_min=n.min(),n_publicado_max=n.max(),min_fila=nx.min(),max_fila=nx.max(),
    n_disponibles=len(np.unique(nx)),n_modal=int(stats.mode(nx).mode),n_con_moda=int(stats.mode(nx).count),
    columnas_exactas=(np.ptp(n,axis=0)==0).sum(),fuera_fila=leave.sum(),fuera_columna=leave0.sum(),mayor=(nx[:,None]>n).sum(),
    menor=(nx[:,None]<n).sum(),igual=(nx[:,None]==n).sum(),min_col=ny.min(),max_col=ny.max(),ceros=(p==0).sum())
 for how,delta,use in [('original',abs(p-orig),np.full(r.shape,True)),('filas',byp,leave),('columnas',byc,leave0)]:
  stats0['iguales_'+how]=(delta[use]<1.e-6).sum()
  stats0['error_'+how]=delta[use].max()
  stats0['mediana_'+how]=np.median(delta[use])
 records=[];out=[];sample=[];unref=[];targets=covers()
 for idx,m in enumerate(labs):
  g=np.column_stack([p[:,idx],orig[:,idx],new[:,idx],cap_p[:,idx],new0[:,idx]])
  labels=['publicada','numObs','fila','tope','columna']
  rec=dict(tabla=j,rasgo=m,n=int(n[0,idx]),n_compatible=ny[idx],superior=(nx>n[:,idx]).sum(),
   diferidas=(abs(g[:,0]-g[:,1])>.000001).sum(),acuerdos_filas=(byp[:,idx]<.000001).sum(),acuerdos_columnas=(byc[:,idx]<.000001).sum())
  for i,key in enumerate(labels):
   rec['p05_'+key]=(g[:,i]<.05).sum()
   rec['q05_'+key]=(bh(g[:,i])<.05).sum()
  records.append(rec)
  for i,name in enumerate(names):
   if j==10 and name.split('|')[0] not in targets and abs(r[i,idx])<.45:continue
   out.append(dict(tabla=j,senal=name,rasgo=m,r=r[i,idx],n_col=int(n[i,idx]),n_compatible_fila=nx[i],n_compatible_columna=ny[idx],
       **dict(zip(labels,g[i]))))
  if j==10:
   dy=pd.DataFrame({'proteina':names,'rasgo':m,'n_compatible':nx,'p_fila':g[:,2],'p_limite':g[:,3],'p_publicada':g[:,0],'n':int(n[0,idx])})
   unref.append(dy)
 if j==10:pd.concat(unref,ignore_index=True).to_parquet(C/'pub_n_cap.parquet',index=False)
 for i in np.unique(nx):sample.append(dict(tabla=j,n=i,filas=(nx==i).sum()))
 return stats0,pd.DataFrame(records),out,sample
def main():
 w=booknum()
 u=[];v=[];z=[];s=[]
 for j in [5,10]:
  a,b,d,e=audit(j,w)
  u.append(a);v.append(b);z+=d;s+=e
 f=pd.concat(v,ignore_index=True)
 save(u,'larga_n');save(f,'larga_rasgos');save(z,'larga_compara');save(s,'larga_frecuencias')
 print(pd.DataFrame(u).set_index('tabla').T.to_string())
 print(report(f.query("rasgo in ['age_first_ad_dx','cogng_random_slope','mglia123_it','cogn_global_lv','tangles','amyloid','tdp_st4','caa_4gp']"),'tabla rasgo n n_compatible superior p05_publicada p05_tope q05_publicada q05_tope',6))
 print(f.groupby('tabla')[['p05_publicada','p05_tope','q05_publicada','q05_tope']].sum().to_string())
if __name__=='__main__':main()
