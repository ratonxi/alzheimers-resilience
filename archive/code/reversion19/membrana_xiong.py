from membrana_placa import *
from ovillos_anatomia import mapper0,MOUSE
@lru_cache(None)
def xdata(which='Human',mode='base'):
 v=pd.read_parquet(C/('xiong_'+which+'_cuant.parquet'))
 if which=='Mouse':v['gen']=v.gen.str.upper().map(mapper0(MOUSE))
 assert v.gen.notna().any()
 valid=v.gen.notna()&v.grupos.eq(1)&~v.gen.duplicated(keep=False)&~v.ac.str.contains('CON__|REV__|^CON_|^REV_|^contam',na=False,case=False)
 if mode in ['base','bruta']:valid&=v.unicos.gt(0)
 elif mode=='dos':valid&=v.unicos.ge(2)
 elif mode=='diez':valid&=v.unicos.ge(10)
 elif mode=='sin_unicos':pass
 else:raise ValueError(mode)
 t=v[valid].set_index('gen')
 p='br' if mode=='bruta' else 's'
 i=range(2,6) if which=='Human' else range(1,6)
 z=t[[p+str(j) for j in i]].T
 return np.log2(z.where(z>0)).rename(index=dict(zip(z.index,[j+126 for j in i]))).dropna(axis=1)
def analyze(which):
 p=annot()
 out=[];genes=[];refs=[];pairs=([('AD',128,129),('sin_AD',130,131),('AD_vs_sin_placa',128,130),('AD_vs_sin_entorno',129,131)] if which=='Human' else [('AD1',127,129),('AD2',128,130),('AD1_entorno_WT',129,131),('AD2_entorno_WT',130,131)])
 for m in ['base','bruta','sin_unicos','dos','diez']:
  x=xdata(which,m)
  print(which,m,x.shape,flush=True)
  js=p.reindex(x.columns).eq(True)
  keep={'principal':x.columns}
  if m=='base':
   keep.update({'sin_SLC':x.columns[~js.slc25],'sin_OX':x.columns[~js.oxidativa],'sin_ambos':x.columns[~js.oxidativa&~js.slc25],
    'comun2':x.columns.intersection(shared()),'comun3':x.columns.intersection(allgenes()),'neuronales_fuera':x.columns[~js.neuronal&~js.syn_plus],
    'glia_fuera':x.columns[~js['4glia']]})
  for group,g in keep.items():
   z=x[g]
   r,cv=mt_scores(z,True)
   if group=='principal' and m=='base':
    w,q=flux(z,True)
    h,f=allscores(z)
    r=pd.concat([r,w,h],axis=1);cv.update(q);cv.update(f)
   for label,l,b in pairs:
    d=r.loc[l]-r.loc[b]
    for k in r:
     out.append(dict(fuente=which,filtro=m,panel=group,genes_total=len(g),comparacion=label,senal=k,b=d[k],porc=100*np.expm1(d[k]*np.log(2)),**cv[k]))
    if group=='principal' and m=='base':
     v=x.loc[l]-x.loc[b]
     genes.append(pd.DataFrame({'gen':x.columns,'b':v.values,'porc':100*np.expm1(v.values*np.log(2)),'comparacion':label}))
     for sym in ['VGF','SCG2','GRHPR','NDUFS8','TRAPPC3','PAFAH1B3','APP','APOE','SYN1','SYP','SNAP25','MAPT','NPTXR','PRKCG','EEF1A2','SLC25A4','SLC25A5','SLC25A3','PLD3','LAMP1','TMEM30A','ATP8A1','NRN1','GFAP']:
      if sym in v:refs.append(dict(gen=sym,comparacion=label,b=v[sym],porc=100*np.expm1(v[sym]*np.log(2))))
 v=pd.DataFrame(out)
 save(v,'xiong_mit_'+which)
 save(pd.concat(genes),'xiong_cambios_'+which)
 save(refs,'xiong_foco_'+which)
 print(v[(v.panel=='principal')&(v.filtro=='base')&v.senal.isin(['dint','dno','tmem','dmat','dint_abs','tmem_sin','dperi','mc','mc_tm_corr','tmem_med','dint_med','mit_resto','trio_mit'])].pivot(index='senal',columns='comparacion',values='porc').round(3).to_string())
 return v
if __name__=='__main__':analyze(*(sys.argv[1:] or ['Human']))
