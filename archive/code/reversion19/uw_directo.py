from uw_datos import *
USYN=['SYN1','SYN2','SYT1','STXB1']
SPECIAL=['SNP25','CD47','SYPH','GATM','DLG4','NCAM1','NRN1','VAMP2','GAMT','NPTX2','PARK7','SV2A','BIN1','GPHN','VGF','HOMER1','PSD1','SYT2']
COMPARE=['SNP25_CD47','DLG4_SYPH','GATM_REFER','SNP25_REFER','CD47_REFER','SNP25_NCAM1','CD47_NCAM1','NRN1_REFER','VAMP2_REFER','NRN1_CD47','DLG4_REFER','VGF_REFER']
def measures(region):
 d,t,g=single(region)
 sub=t[[k for k in SPECIAL+USYN if k in t]].copy()
 sub['REFER']=sub[USYN].mean(axis=1,skipna=False)
 for key in COMPARE:
  a,b=key.split('_')
  if a in sub and b in sub:sub[key]=sub[a]-sub[b]
 assert sub.loc[d.alta,['SNP25','CD47','GATM','DLG4','SYPH']].notna().all().all()
 f=d.join(sub)
 return f,list(sub)
def grid(f):
 d=f[f.alta].copy()
 base=['edad','mujer']
 yield 'crudo',d,[]
 yield 'base',d,base
 yield 'patologia',d,base+['bcat','cerad']
 yield 'con_PMI',d,base+['pmi']
 yield 'estudio',d,base+['cohorte']
 yield 'origen_ACT',d[d.cohorte==1],[]
 yield 'sinapsis',d,base+['REFER']
 yield 'b3',d[d.bcat.eq(3)],[]
 yield 'b3_base',d[d.bcat.eq(3)],base
 yield 'b3_c3',d[d.bcat.eq(3)&d.cerad.eq(3)],[]
 yield 'b3_ACT',d[d.bcat.eq(3)&d.cohorte.eq(1)],[]
 v=pd.get_dummies(d.lote,drop_first=True,prefix='tanda',dtype=float)
 yield 'con_lote',d.join(v),base+list(v)
 v=d.groupby('rad').edad.agg(['min','max'])
 yield 'edad_comun',d[d.edad.between(v['min'].max(),v['max'].min())],[]
 r=f[f.grupo.isin(['HC','RAD'])]
 yield 'RAD_HC',r,[]
 r=f[f.grupo.isin(['HC','ADD'])].copy()
 r['rad']=r.grupo.eq('ADD').astype(float)
 yield 'ADD_HC',r,[]
def qc():
 info=s2().query("contraste=='RAD vs ADD'")
 qc=[];detail=[]
 for reg in REGIONS:
  d,x,w=single(reg)
  t=info[info.region.eq(reg)].dropna().set_index('nombre')
  kk=x.columns.intersection(t.index)
  k=kk[x.loc[d.alta,kk].notna().all().values]
  a=x.loc[d.grupo=='RAD',k].values;b=x.loc[d.grupo=='ADD',k].values
  fc=a.mean(0)-b.mean(0);fc2=np.log2(a).mean(0)-np.log2(b).mean(0)
  rr=stats.ttest_ind(a,b,equal_var=True,axis=0)
  e_fc=abs(fc2-t.loc[k].fc);e_t=abs(rr.statistic-t.loc[k].t);e_p=abs(rr.pvalue-t.loc[k].p)
  assert e_fc.max()<1.e-6 and e_t.max()<.0002 and e_p.max()<.0001
  qc.append(dict(region=reg,n=len(k),err_fc=e_fc.max(),err_t=e_t.max(),err_p=e_p.max(),mediana_t=e_t.median(),
     dentro_1e5_p=(e_p<1.e-5).sum(),dentro_1e5_t=(e_t<1.e-5).sum()))
  for j,key in enumerate(k):
   if key not in SPECIAL+USYN:continue
   detail.append(dict(region=reg,x=key,tabla=t.loc[key].fc,calculado=fc2[j],dif_3B=fc[j],pct_3B=100*np.expm1(fc[j]*np.log(2)),p=t.loc[key].p,q=t.loc[key].q,p_3B=rr.pvalue[j]))
 save(qc,'uw_auditoria');save(detail,'uw_ejemplos')
def main():
 rows=[];tabs=[];lic=[];controls=[]
 for reg in REGIONS:
  f,signals=measures(reg)
  for tag,d,adj in grid(f):
   for j,w in d.groupby('rad'):
    tabs.append(dict(region=reg,muestra=tag,categoria_comparacion=j,n=len(w),edad=w.edad.mean(),mujeres=w.mujer.sum(),nivel3=w.bcat.eq(3).sum(),placas=w.cerad.eq(3).sum(),cohorte=w.cohorte.sum()))
   for y in signals:
    if y in adj:continue
    v=d.dropna(subset=[y,'rad']+adj)
    n=v.rad.value_counts()
    if len(n)!=2 or n.min()<2 or len(v)<=len(adj)+5:continue
    u=v[y][v.rad.eq(1)];z=v[y][v.rad.eq(0)]
    basic=dict(region=reg,modelo=tag,senal=y,n1=len(u),n0=len(z),media1=u.mean(),media0=z.mean())
    try:r=regress(v,'rad',y,adj)
    except AssertionError:continue
    if not adj:
     b=stats.ttest_ind(u,z,equal_var=False)
     r.update(p_welch=b.pvalue,p_t=stats.ttest_ind(u,z,equal_var=True).pvalue)
    rows.append(dict(**basic,**r,**scale(r,np.log(2))))
  z=f[f.alta]
  for y in ['SNP25','CD47','GATM','DLG4','NRN1','REFER','SNP25_CD47']:
   for x in ['REFER','SNP25','CD47']:
    if x==y:continue
    for g,w in list(z.groupby('grupo'))+[('alta',z)]:
     a=w[[x,y]].dropna()
     if len(a)>3:controls.append(dict(region=reg,y=y,x=x,grupo=g,n=len(a),r=a.corr().iloc[1,0]))
 t=pd.DataFrame(rows)
 a=t[t.modelo.eq('crudo')&t.senal.eq('SNP25_CD47')].copy()
 assert len(a)==4
 a['holm']=holm(a.p);a['holm_welch']=holm(a.p_welch)
 save(a,'uw_principal');save(t,'uw_modelos');save(tabs,'uw_soporte');save(controls,'uw_referencias')
 print(report(a,'region n1 n0 b cambio cambio_li cambio_ls p p_welch holm'))
 print(report(t[t.senal.eq('SNP25_CD47')&t.modelo.isin(['base','b3','origen_ACT'])],'region modelo n1 n0 cambio p'))
 qc()
if __name__=='__main__':main()
