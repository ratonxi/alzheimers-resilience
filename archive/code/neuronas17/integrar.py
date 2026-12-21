from base import *
a=read(O/'principal.tsv',keep_default_na=False).sort_values('columna_0').reset_index(drop=True)
b=read(D/'chicago/proteinas.tsv')
assert a.gen.str.strip().str.upper().is_unique and b.gen.str.strip().str.upper().is_unique
sym=dict(zip(a.gen.str.strip().str.upper(),a.gen))
b['gen']=b.gen.str.strip().str.upper().map(sym)
b=b[b.gen.notna()]
path=next((B/'mit/427/cognition_gpath_corrected/cogng_random_slope').glob('Exc L2-3*'))
m=pd.read_csv(path);m=m[m.gene.notna()&~m.gene.duplicated(keep=False)]
m=m[['gene','logFC','p_val','p_adj.glb']].rename(columns={'gene':'gen','logFC':'b_MIT','p_val':'p_MIT','p_adj.glb':'q_MIT'})
gen=read(D/'genetica/Seattle_todos.tsv').set_index('ENSG')
c=a.merge(b[['gen','d6','p6','q6','d37','p37','q37','b_yu','b_zammit']],on='gen',how='left',validate='1:1').merge(m,on='gen',how='left',validate='1:1')
c=c.merge(gen[['estado','n_variantes','COGRES_p_min','COGRES_p_bonf_gen','COGRES_p_bonf_genoma','COGRES_SNP_min']],left_on='Ensembl',right_index=True,how='left',validate='1:1')
assert c.Ensembl.tolist()==a.Ensembl.tolist() and not c.estado.isna().any()
t,y,i,F,f=principal()
assert np.allclose(f['r'],c.r)
Z=perm(f)
lip=read(O/'vias.tsv.gz').iloc[0].genes.split(',')
tab=[];diagn=[]
for col in ['d6','d37','b_MIT']:
 keep=np.isfinite(c[col].values)
 w=unit(center(rank(c[col].values[keep])))
 G=f['G'][:,keep]
 # Proyección de todos los coeficientes permutados en los mismos pesos predefinidos.
 mu=G.mean(axis=1,keepdims=True)
 B0=G-mu
 num=B0@w
 Q=B0@B0.T
 def concordancia(p):
  return (p@num)/np.sqrt(((p@Q)*p).sum(axis=-1))
 r=concordancia(f['v'])
 null=concordancia(Z)
 assert np.isclose(r,np.corrcoef(c.loc[keep,'r'],w)[0,1])
 tab.append([col,keep.sum(),r,(1+sum(abs(null)>=abs(r)))/(1+len(null)),np.quantile(null,.025),np.quantile(null,.975)])
 for k,sub in [('50',c.puesto<=50),('trigliceridos',c.gen.isin(lip)),('seis',c.gen.isin(six)),('todos',c.puesto>0)]:
  mask=keep&sub
  pcol={'d6':'p6','d37':'p37','b_MIT':'p_MIT'}[col]
  qcol={'d6':'q6','d37':'q37','b_MIT':'q_MIT'}[col]
  agree=c[col]*c.r>0
  diagn.append([k,col,int(sub.sum()),mask.sum(),(mask&agree).sum(),(mask&agree&(c[pcol]<.05)).sum(),(mask&agree&(c[qcol]<.05)).sum(),(mask&(c[col]<0)).sum(),(mask&(c[pcol]<.05)).sum()])
s=pd.DataFrame(tab,columns=['medida','genes','concordancia','p_perm','nulo025','nulo975'])
s['p_holm']=holm(s.p_perm)
save(s,'perfiles_externos.tsv')
e=pd.DataFrame(diagn,columns=['grupo','medida','total','con_datos','signo_igual','igual_p05','igual_q05','negativos','p05'])
save(e,'direccion_externa.tsv')
print(s.to_string(index=False),e.iloc[:,:7].to_string(index=False),sep='\n')
c['trigliceridos']=c.gen.isin(lip)
c['historicos']=c.gen.isin(six);c=c.sort_values('puesto')
save(c,'cruce_total.tsv.gz')
save(c[c.puesto<=50],'cruce_50.tsv')
save(c[c.historicos],'cruce_seis.tsv')
save(c[c.trigliceridos],'cruce_trigliceridos.tsv')
print(c[c.trigliceridos][['gen','r','p','d6','d37','b_MIT','COGRES_p_bonf_gen']].round(4).head(6).to_string(index=False))
print('lip',len(lip),'COGRES',c[c.trigliceridos].COGRES_p_bonf_gen.agg(['count','min']).to_dict())
