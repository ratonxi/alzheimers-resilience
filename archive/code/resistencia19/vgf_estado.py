from diez_pares import *
from accesibilidad_interna import fit
from firma import import_data, pick
def same():
 c=pd.read_parquet(DATA/'diez_sst.parquet')
 v=pd.read_parquet(DATA/'vgf_rna.parquet')
 assert np.array_equal(c.SST,v.SST)
 a=c.copy();v["GAD2"]=a.GAD2
 for k in ['SST','VGF','CHGA','SCG2','NPY','GAD1','GAD2','FGF1','NPTX2','SYP']:
  a[k]=v[k];a[k+'_det']=rare(c.n.to_numpy(),v[k].to_numpy(),4000)
 a['rna']=a.n
 a['rnaSup']=a.subtipo
 # La profundidad de lectura y la complejidad se descuentan en esta adaptación del modelo por persona.
 a['leidos']=a.g;a['frag']=a.n;a['nuc']=a.mt
 a=a[a.method.eq(a.region.map(primary).map(METH))].copy()
 out=[]
 for reg,t in a.groupby('region'):
  t=t.reset_index(drop=True)
  for gene in ['VGF','CHGA','SCG2','NPY','GAD1','GAD2','FGF1','NPTX2','SYP']:
   for ctrl in ['ninguno','calidad','subtipo_dentro']:
    # Sin doble conteo de persona. Condición expresada como presencia a profundidad nativa, respuesta rarefaccionada.
    ans=fit(t,gene,'SST','4k',ctrl)
    if ans is not None:out.append([reg,gene,ctrl,*ans])
  print('dentro',reg,len(t),flush=True)
 f=pd.DataFrame(out,columns=['region','gen','control','n','nuc','positivos','detectados','cruda','dif','inf','sup','r','p','personas_pos','min_sin','max_sin'])
 f['q']=bh(f.p);save(f,'vgf_celulas')
 print(f[(f.gen=='VGF')&(f.control=='subtipo_dentro')][['region','n','nuc','r','dif','inf','sup','p','q','personas_pos']].round(5).to_string(index=False),flush=True)
def heterogeneity():
 q,E,U=import_data()
 G=read(I/'genes.tsv');ix=G.index[G.simbolo=='VGF'][0]
 q=q[q.main&q.ok].copy()
 q['vgf']=np.log((E[q.grp,ix]+.5)/(q.n4+1))
 q['vgfpm']=np.log(1.e6*(U[q.grp,ix]+.5)/(q.tot_umi+1))
 out=[];reg=[]
 for nm,t in q.groupby('region'):
  t=t.set_index('id');h=P.loc[t.index]
  for name,y,cov in [('tau',t.tau.rank(pct=True),h[AGE]),('casi',h.casi.where(t.act),h[BASE]),('memoria',h.memoria.where(t.act),h[BASE]),('casi_Sst',h.casi.where(t.act),h[BASE].assign(fraccion=t.fraccion)),('SST',t.deteccion,h[AGE]),('SST_calidad',t.deteccion,h[AGE+Q].join(t[['lg_prof','mito','dbl']]))]:
   if (y.notna()&cov.notna().all(axis=1)).sum()<12:continue
   b=family(y,t[['vgf','vgfpm']],cov,9999,118)
   b['region']=nm;b['contraste']=name;reg.append(b)
 g=pd.concat(reg);g['q_todas']=bh(g.p_perm);g['q_contraste']=g.groupby('contraste').p_perm.transform(bh);save(g,'vgf_areas')
 for name,tt in [('todo',q),('31',q[q.grupo=='31']),('HT',q[q.grupo=='HT']),('multi',q[q.grupo=='multi'])]:
  for cov in [[],['lg_prof','mito','dbl'],['lg_t','lg_a','lg_prof','mito','dbl']]:
   out+=fe(tt,name,'deteccion',['vgf','vgfpm'],cov)
 a=pd.DataFrame(out,columns=['grupo','regiones','x','control','gen','n','obs','completos','r','b','li','ls','p','pmax']);a['q']=bh(a.p)
 save(a,'vgf_pares')
 print(a[(a.gen=='vgf')][['grupo','control','n','obs','r','b','li','ls','p','q']].round(4).to_string(index=False),flush=True)
def global_adjustment():
 q,E,U=import_data();out=[]
 for regions in [['MTG','DFC'],['MTG','DFC','MEC']]:
  genes,ar,cs,slices=pick(q,E,U,regions)
  j=genes.index[genes.simbolo=='SST'][0];k=genes.index[genes.simbolo=='VGF'][0]
  test=~genes.simbolo.isin(['SST','VGF','FGF1','GAD1','GAD2','CHGB','SCG2','CHGA','NPY'])
  for form,X in ar.items():
   H,df=proj(cs['amplio'])
   W=[H@stats.zscore(x[:,test],axis=0) for x in X]
   # Autovectores de expresión por persona sin los genes de interés. No se usa el desenlace clínico.
   W=[np.nan_to_num(x) for x in W];cov=sum(a@a.T/len(W) for a in W)
   d,B=np.linalg.eigh(cov);B=B[:,::-1]
   for pcs in [0,1,3,5,10]:
    ctrl=np.c_[cs['amplio'].to_numpy(),B[:,:pcs]];R0,_=proj(ctrl)
    for a,z in enumerate(X):
     for b,y in enumerate(X):
      if a==b:continue
      score=pr(z[:,j],y[:,k],ctrl,True)
      out.append(['_'.join(regions),form,regions[a],regions[b],pcs,*score[:5]])
 out=pd.DataFrame(out,columns=['zonas','escala','SST','VGF','pc','n','r','p','li','ls'])
 save(out,'vgf_componentes')
 print(out[(out.zonas=='MTG_DFC')&out.escala.eq('log')].round(5).to_string(index=False),flush=True)
def chrom(modo='excluir'):
 a=pd.read_parquet(DATA/'diez_cromatina.parquet');v=pd.read_parquet(DATA/'vgf_atac.parquet')
 assert np.allclose(v.SST,a.SST)
 t=pd.read_parquet(DATA/'diez_resumen.parquet');D1,E,U=import_data();gen=read(I/'genes.tsv')
 t['vgf']=np.log((E[t.grp,gen.index[gen.simbolo=='VGF'][0]]+.5)/(t.n4+1))
 t=t[t.main&t.ok][['id','region','vgf','deteccion']]
 a['vv']=v.VGF;a['ss']=v.SST
 a=ajuste_sage.revision(a,modo)
 g=a.groupby(['id','region','method']).agg(n=('vv','size'),chrom_s=('ss','mean'),chrom_v=('vv','mean'),depth=('lg_peaks','median')).reset_index()
 g=g[g.n>=20].merge(t,on=['id','region'],how='left')
 out=[]
 for (reg,channel),z in g.groupby(['region','method']):
  z=z.set_index('id');h=P.loc[z.index]
  for what in ['vgf','deteccion','chrom_s']:
   x=z[what];targets=['chrom_v'] if what=='chrom_s' else ['chrom_s','chrom_v']
   for key,qc in [('base',h[AGE]),('calidad',h[AGE+Q].join(z.depth))]:
    if (qc.notna().all(axis=1)&x.notna()).sum()<13:continue
    tmp=family(x,z[targets],qc,9999,761);tmp['origen']=what;tmp['region']=reg;tmp['metodo']=channel;tmp['control']=key;out.append(tmp)
 f=pd.concat(out);f['q_todas']=bh(f.p_perm);save(f,'vgf_cromatina'+ajuste_sage.suffix(modo))
 print(f[(f.region=='MTG')&(f.metodo=='10xATAC_v1.1')][['origen','tipo','control','n','r','p_perm','q_todas']].round(4).to_string(index=False))
if __name__=='__main__':heterogeneity();global_adjustment();chrom();same()
