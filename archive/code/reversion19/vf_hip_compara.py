from vf_hip_poblaciones import *
from vf_neuropeptidos import ranks,r0,holm
NPP6='PNOC NPY CCK CORT CRH SST'.split()
NPPq='SST CORT NPY CCK CRH TAC1'.split()
GABA='GAD1 GAD2 SLC32A1 SLC6A1'.split()
VES='SYP SYN1 SYT1 SNAP25 STXBP1'.split()
BROAD='RAB3A SV2A SYN2 SYT2 SYT7 VAMP2 SYNPR CPLX1 DNM1 STX1A STX1B RPH3A'.split()
PRO='CHGA CHGB SCG2 SCG3 PCSK1 PCSK2 CPE PAM'.split()
ACT='FOS FOSB JUN JUNB EGR1 EGR2 EGR3 ARC NPAS4 NPTX2 NR4A1 DUSP1 DUSP6 HOMER1 BDNF'.split()
R6='SST GAD2 NPTXR SCG3'.split()
V1='ATP6V1A ATP6V1B2 ATP6V1C1 ATP6V1D ATP6V1E1 ATP6V1F ATP6V1G1 ATP6V1G2 ATP6V1H'.split()
V0='ATP6V0A1 ATP6V0C ATP6V0D1 ATP6V0E1'.split()
def programs(src):
 m=materials(src)
 return {'NPP18':m.index[m.familia.eq(NPP)].tolist(),'NP6_frecuentes':NPP6,'NP6_elegidos':NPPq,'R6_sin_VGF':R6,
  'GABA':GABA,'vesiculas':VES,'otras_vesiculas':BROAD,'procesado':PRO,'actividad':ACT,'graninas_sin_VGF':['SCG2','SCG3'],'bomba_V1':V1,'bomba_V0':V0,
  'NP_GPCR':m.index[m.familia.eq('NP-GPCR')].tolist(),'otras_CA1':m.index[m.familia.ne(NPP)].tolist(),
  'marcadores_GABA':CLUE['GABA'],'postGABA':'GABRA1 GABRA2 GABRA3 GABRA4 GABRA5 GABRB1 GABRB2 GABRB3 GABRG2 GABBR1 GABBR2 GPHN'.split()}
def pfilters(src):
 p=programs(src)
 return outgenes(src)|set(sum(p.values(),[]))|MARKERS|set('APP PSEN1 PSEN2 MAPT APOE APOA1 PSAP GFAP TREM2 GJA1 ITGAM MAP2 SMOC1 NEFL TUBB3 UCHL1 ENO2'.split())
def combine_phen(src,genes):
 a=programs(src)
 pat={k:([g for g in lst if g in genes],[])for k,lst in a.items()}
 for gene in sorted(set(SIMPLE+GABA+NPP6+NPPq+BROAD+ACT+PRO+V1+V0+R6+a['NPP18'])):
  if gene in genes:pat[gene]=([gene],[])
 for k in ['NPP18','NP6_frecuentes','NP6_elegidos','R6_sin_VGF','VGF','procesado','SST','graninas_sin_VGF','PVALB','GABA','bomba_V1','actividad','VGF_sin','NP_GPCR','SLC32A1','GAD2','RPH3A','marcadores_GABA']:
  if k not in pat:continue
  for ref in ['GABA','vesiculas','graninas_sin_VGF','marcadores_GABA','otras_vesiculas']:
   if k==ref:continue
   v=[g for g in pat[ref][0]if g not in pat[k][0]]
   if len(v)>0:pat[k+'_'+ref]=(pat[k][0],v)
 return {k:v for k,v in pat.items() if len(v[0])}
def contrasts(t,genes):
 lab=[];x=[]
 for k,(g,q)in genes.items():
  a=t[g].mean(axis=1)
  if q:a-=t[q].mean(axis=1)
  lab.append(k);x.append(a.values)
 return pd.DataFrame(np.column_stack(x),columns=lab,index=t.index)
def matrices(meta):
 assert meta.equipo.nunique()==2
 groups=[np.where(meta.equipo.to_numpy()==i)[0]for i in [0,1]]
 assert min(len(x)for x in groups)==4 and all(meta.ad.iloc[x].sum()==2 for x in groups)
 ix=np.concatenate([np.array(i+z)[None,:]for i,z in product(*(list(combinations(u,2))for u in groups))])
 W=np.full((36,8),-.25);W[np.arange(36)[:,None],ix]=.25
 w=(meta.ad.values-.5)*.5
 assert (W==w).all(axis=1).sum()==1
 # Estimaciones al omitir un animal con el promedio de los dos métodos a partes iguales.
 loo=[]
 for j in range(len(meta)):
  r=w.copy();s=(meta.ad.values==meta.ad.values[j])&(meta.equipo.values==meta.equipo.values[j])
  r[s]*=2;r[j]=0;loo.append(r)
 return W,w,np.array(loo)
def single_contr(t,W,w,omit):
 v=t.values;d=w@v
 # No se cuentan genes como animales. Esta matriz solo tiene ocho filas.
 pv=(abs(W@v)>=abs(d)[None,:]-1e-10).mean(axis=0)
 q=omit@v
 return pd.DataFrame(dict(efecto=d,omite_min=q.min(axis=0),omite_max=q.max(axis=0),p_36=pv),index=t.columns)
def vgf_panels(src):
 v=tbl(src);out=[]
 for tag,t in v.items():
  co=combine_phen(src,t.index)
  y=contrasts(t[['efecto']].T,co).iloc[0]
  for k,(a,b)in co.items():
   r=t.reindex(a)
   out.append(dict(modelo=tag,nombre=k,b=y[k],n=len(a),n_ref=len(b),n_neg=int(r.efecto.lt(0.).sum()),n_fdr_bajan=int((r.FDR.lt(.05)&r.efecto.lt(0.)).sum()),n_fdr_suben=int((r.FDR.lt(.05)&r.efecto.gt(0.)).sum()),logFC_original=r.logFC.item()if len(a)==1 and not b else np.nan,fdr_original=r.FDR.item()if len(a)==1 and not b else np.nan))
 return pd.DataFrame(out)
def runs(t,g,x,gr,src,folder):
 co=combine_phen(src,g[~g.duplicated(keep=False)])
 b=vgf_panels(src)
 save0(b,folder,'intervencion')
 weights=tbl(src)
 keep={tag:v.efecto for tag,v in weights.items()}
 excl=pfilters(src)
 allrows=[];cover=[];scores=[];sol=[]
 table={}
 for lab,v in gr.items():
  d,c=agg(t,g,x,v.grupo)
  if lab=='principal':
   dd,h=agg(t,g,x,pd.Series('todo',index=t.index))
   d=pd.concat([d,dd],ignore_index=True);c=pd.concat([c,h],ignore_index=True)
   dd,h=agg(t,g,x,v.detalle)
   ix=dd.grupo.isin(['DG','piramidal1','piramidal2'])
   d=pd.concat([d,dd[ix]],ignore_index=True);c=pd.concat([c,h.loc[ix]],ignore_index=True)
  for cl in d.grupo.unique():
   ix=d[d.grupo.eq(cl)].sort_values('animal').index
   meta=d.loc[ix];data=c.loc[ix].astype(float)
   cover.append(dict(metodo=lab,clase=cl,n=len(meta),nucleos=meta.nuc.sum(),menor=meta.nuc.min(),maximo=meta.nuc.max(),total=meta.total.sum(),sujetos_mas_20=meta.nuc.ge(20).sum()))
   if len(ix)!=8 or meta.nuc.min()<20:continue
   W,w,omit=matrices(meta)
   m=data.div(meta.total,axis=0)*1.e6
   eligible=data.sum(axis=0).ge(16)&data.gt(0).sum(axis=0).ge(4)
   for meas in (['cpm05','cpm2','cuenta','sinpc']if lab=='principal' else['cpm05']):
    if meas=='cuenta':e=np.log2((data+.5).div(meta.total,axis=0)*1.e6)
    elif meas=='sinpc':e=np.log2(m.where(m.gt(0.)))
    else:e=np.log2(m+(.5 if meas=='cpm05'else 2.))
    pa=contrasts(e,co)
    if meas=='sinpc':pa=pa[[k for k in pa if (data[sum(co[k],[])].min().min()>0.)]]
    stats0=single_contr(pa,W,w,omit)
    ratios=pd.DataFrame({'nombres':[len(sum(co[k],[]))for k in pa],'min_lectura':[int(data[sum(co[k],[])].min().min())for k in pa],
     'cero':[int(data[sum(co[k],[])].eq(0.).sum().sum())for k in pa],'cubre':[bool(eligible.loc[sum(co[k],[])].all())for k in pa]},index=pa.columns)
    v0=stats0.join(ratios)
    for met in ['EZ','NP40']:
     ww=w*(meta.metodo.to_numpy()==met)*2.
     v0[met]=ww@pa.values
    allrows.append(v0.rename_axis('panel').reset_index().assign(modelo=lab,clase=cl,medida=meas))
    if meas!='cpm05':continue
    table[lab,cl]=(meta,data,e)
    if lab=='principal':
     z=single_contr(e,W,w,omit).rename_axis('gen')
     z['media_cpm']=m.mean(axis=0)
     z['minimo']=data.min(axis=0)
     z['n_medidos']=data.gt(0.).sum(axis=0)
     z['suma']=data.sum(axis=0)
     z['cubre']=eligible
     z['omitir']=z.index.isin(excl)
     for tag,u in keep.items():z[tag]=u
     sol.append(z.reset_index().assign(clase=cl))
    for k0,sel in [('todos',eligible),('sin_paneles',eligible&~eligible.index.isin(excl)),('bien_medidos',data.min(axis=0).ge(4)&~eligible.index.isin(excl))]:
     for tag,u in keep.items():
      names=e.columns[sel].intersection(u.index)
      if len(names)<100:continue
      y=e[names].values
      for mode in ['simple','recorte','signo','orden']:
       eff=u.loc[names].values
       if mode=='recorte':eff=eff.clip(*np.quantile(eff,[.01,.99]))
       if mode=='signo':eff=np.sign(eff)
       if mode=='orden':eff=ranks(eff)
       eff=eff-eff.mean()
       eff/=eff[eff>0].sum()
       value=y@eff;v1=single_contr(pd.DataFrame(dict(x=value)),W,w,omit).iloc[0].to_dict()
       ana=w@y
       scores.append(dict(modelo=lab,clase=cl,panel=k0,peso=mode,origen=tag,n_genes=len(names),r=r0(eff,ana),rho=r0(ranks(eff),ranks(ana)),**v1))
 rr=pd.concat(allrows);cob=pd.DataFrame(cover);ex=pd.DataFrame(scores);gene_table=pd.concat(sol)
 for lab,z in [('habib_contrastes',rr),('habib_cobertura',cob),('habib_perfiles',ex),('habib_genes',gene_table)]:save0(z,folder,'hip_'+lab)
 return table,rr,cob,ex,gene_table
if __name__=='__main__':
 from origenes import C,F,R
 (t,g,x),gr,b=emread(C,F)
 _,r,c,e,u=runs(t,g,x,gr,F,R)
 mask="modelo=='principal' and medida=='cpm05' and clase in ['todo','GABA','excitadora']"
 print(r.query(mask+" and panel in ['NP6_frecuentes','NP6_elegidos','NPP18','GABA','SST','PVALB','VGF','GAD2','NP6_frecuentes_GABA','NP6_elegidos_GABA']")[['clase','panel','efecto','p_36','EZ','NP40','cero','cubre']].round(4).to_string(index=False))
 print(e.query("modelo=='principal'and panel=='sin_paneles' and peso=='recorte'and origen=='local'").round(5).to_string(index=False))
