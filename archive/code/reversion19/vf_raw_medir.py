"""Estadísticas por grupo, sin exportar los espectros ni los datos individuales."""
from vf_raw_lectura import *
def controls(v,x,f,groups):
 rows=[]
 for k,ix in groups.items():
  sel=v.columns[v.loc[ix].notna().all()]
  for a,cols in [('controles',sel[~f.loc[sel,'gen'].isin(['VGF','CCK'])]),('principales',sel[f.loc[sel,'gen'].isin(['VGF','CCK'])])]:
   assert len(cols)>=4
   q=v.loc[ix,cols].to_numpy(copy=True);q-=q.mean(axis=0)
   for k1,j in groups.items():
    z=x.loc[j,cols].to_numpy(copy=True);z-=z.mean(axis=0)
    cor=np.corrcoef(q,z)[:17,17:]
    diag=cor.diagonal()
    off=cor[~np.eye(17,dtype=bool)]
    r=pd.DataFrame(q).corrwith(pd.DataFrame(z),axis=0)
    rows.append(dict(raw=k,hoja=k1,tipo=a,formas=len(cols),mismas=(cor.argmax(axis=1)==np.arange(17)).sum(),
      n=17,media=diag.mean(),otras=off.mean(),q25=np.quantile(diag,.25),mediana=np.median(diag),q75=np.quantile(diag,.75),por_forma=r.median()))
 d=pd.DataFrame(rows)
 d['mejor']=d.media.eq(d.groupby(['raw','tipo']).media.transform('max'))
 return d
def measure(root,src,out):
 ref=pd.read_csv(out/'vf_raw_consistencia.tsv',sep='\t')
 m,x,f,t,h,groups=first(root,src)
 a=[];b=[];c=[];block=[];loo=[]
 for lim,nmin,com in [(.70,2,False),(.80,2,False),(.90,2,False),(.70,1,False),(.70,2,True)]:
  q=ref[ref.sim_min.eq(lim)&ref.min_lotes.eq(nmin)&ref.lote.eq(0)]
  assert len(q)==2 and (q.concordantes>=q.etiquetados*.95).all()and(q.controles_positivos<q.total*.01).all()
  tag='p%d_l%d'%(round(100*lim),nmin)+('_18'if com else '')
  v,n=data(t,h,groups,lim,nmin,com)
  keep=v.columns[v.notna().all()]
  assert f.loc[keep,'unica'].all()
  vgf,cck=[(f.loc[keep,'gen']==g).sum()for g in ['VGF','CCK']]
  a.append(dict(analisis=tag,formas=len(keep),VGF=vgf,CCK=cck,n=len(v),lecturas=n.sum().sum(),completas=n.loc[:,keep].sum().sum(),minimo=n.loc[:,keep].min().min()))
  if min(vgf,cck)<4:
   assert tag!='p70_l2'
   continue
  ctrl=controls(v,x,f,groups)
  c.append(ctrl.assign(analisis=tag))
  if tag=='p70_l2':
   u=ctrl[ctrl.tipo.eq('controles')&ctrl.raw.eq(ctrl.hoja)]
   print(u[['raw','formas','mismas','media','otras','mejor']].to_string(index=False),flush=True)
   assert u.mejor.all()and(u.media>u.otras).all()
  for name,k in [('todos',range(1,7)),('mismos',[1,2,3]),('otros',[4,5,6])]:
   ix=np.sort(np.concatenate([groups[z]for z in k]))
   y=v.loc[ix,keep];g=m.loc[ix]
   h0=panel(y.T.groupby(f.loc[keep,'gen']).mean().T)
   h1=panel(x.loc[ix,keep].T.groupby(f.loc[keep,'gen']).mean().T)
   h0['hoja']=h1.VGF_CCK;h0['diferencia']=h0.VGF_CCK-h0.hoja
   info=adjust(g,h0,name+'_'+tag)
   b.append(info)
   if name=='todos'and tag=='p70_l2':
    for j in range(1,7):
     i=np.setdiff1d(ix,groups[j])
     i2=adjust(m.loc[i],h0.loc[i,['VGF_CCK']],f'sin_lote_{j}')
     loo.append(i2)
    for gene in ['VGF','CCK']:
     cols=keep[f.loc[keep,'gen'].eq(gene)]
     y0=y[cols].mean(axis=1)
     z=h0.VGF_CCK.to_frame('principal')
     r=y[cols].sub(y0,axis=0)
     changes=r.mul((-1 if gene=='VGF'else 1)/(len(cols)-1)).add(h0.VGF_CCK,axis=0)
     for tt,coef,vec,df in model(g,changes):
      block.append(dict(gen=gene,omitir='una_forma',term=tt,minimo=coef.min(),maximo=coef.max(),n=len(cols)))
 main=pd.concat(b,ignore_index=True)
 for name,d in [('versiones',pd.DataFrame(a)),('resultados',main),('control_panel',pd.concat(c)),('sin_lote',pd.concat(loo)),('sin_forma',pd.DataFrame(block))]:
  d.to_csv(out/('vf_raw_'+name+'.tsv'),sep='\t',index=False)
 print(main[(main.contraste=='VGF_CCK')&main.term.eq('media')].round(5).to_string(index=False))
if __name__=='__main__':
 from origenes import C,F,A,R
 measure(C/'msf_21323',[F,A/'literatura'],R)
