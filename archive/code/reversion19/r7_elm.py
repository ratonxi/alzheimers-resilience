"""Relectura independiente desde la hoja por accesión. Sin salida personal."""
from auditar_elmkvist import *
from scipy import stats
GENS='VGF RPH3A SNAP25 SYN1 SYT1 STXBP1 RAB3B SYP SCG2 CHGA CHGB SCG3'.split()
ACC='O15240 Q9Y2J0 P60880 P17600 P21579 P61764 P20337 P08247 P13521 P10645 P05060 Q8WXD2'.split()
REF='SYP SYN1 SYT1 SNAP25 STXBP1'.split()
def summarize(x,m):
 a=x[m];b=x[~m];d=np.mean(a)-np.mean(b)
 r=stats.ttest_ind(a,b,equal_var=False)
 l,h=r.confidence_interval()
 return dict(b=d,cambio=100*np.expm1(np.log(2)*d),li=100*np.expm1(np.log(2)*l),ls=100*np.expm1(np.log(2)*h),t=r.statistic,p=r.pvalue,menor=stats.ttest_ind(a,b,equal_var=False,alternative='less').pvalue)
def main(src,out):
 path=src/'pr5c01160_si_002.zip'
 assert hashlib.md5(path.read_bytes()).hexdigest()=='cdee35ae17405fe98ec597fbb86f5d6b'
 tests=[];joins=[]
 for k in ORD:
  v=table(path,k)
  z,m=amounts(v,k);z=z.to_numpy()
  ix={n:i for i,n in enumerate(v.iloc[:,0])}
  d={g:z[ix[a]]for g,a in zip(GENS,ACC)if a in ix}
  meta={g:dict(uniprot=a,articulo=v.iloc[ix[a],10 if k in [2,5]else 4],FDR_autores=v.iloc[ix[a],11 if k in [2,5]else 6 if k==3 else 5])for g,a in zip(GENS,ACC)if a in ix}
  refs={'SSV5':np.mean([d[g]for g in REF],axis=0),'CHGA_B':(d['CHGA']+d['CHGB'])/2,'SCG2':d['SCG2']}
  if 'SCG3'in d:refs['SCG23']=(d['SCG2']+d['SCG3'])/2
  p=dict(tabla=f'S{k}',fraccion={2:'Insoluble',5:'Sinaptosomas F4',3:'Insoluble',6:'Sinaptosomas F3'}[k],n_ad=int(sum(m)),n_c=int(sum(~m)))
  for g in d:tests.append(dict(**p,analito=g,ref='ninguna',**summarize(d[g],m),**meta[g]))
  for ref,x in [('ninguna',0),*refs.items()]:
   a,b=d['VGF']-x,d['RPH3A']-x
   if ref!='ninguna':
    for g in ['VGF','RPH3A','RAB3B','SCG2','SCG3','CHGA','CHGB']:
     if g in d and ref!=g:tests.append(dict(**p,analito=g,ref=ref,**summarize(d[g]-x,m)))
   def rem(y):return y-np.where(m,y[m].mean(),y[~m].mean())
   joins.append(dict(**p,ref=ref,p_ambas=max(summarize(a,m)['menor'],summarize(b,m)['menor']),r_con_grupo=stats.pearsonr(a,b).statistic,r_sin_grupo=stats.pearsonr(rem(a),rem(b)).statistic,r_dentro_ad=stats.pearsonr(a[m],b[m]).statistic,r_dentro_c=stats.pearsonr(a[~m],b[~m]).statistic))
 a=pd.DataFrame(tests);c=pd.DataFrame(joins)
 for name,y in [('pruebas',a),('conjuntas',c)]:y.to_csv(out/('r7_elm_'+name+'.tsv'),sep='\t',index=False)
if __name__=='__main__':
 import sys
 here=Path(__file__).parent
 main(Path(sys.argv[1])if len(sys.argv)>1 else here/'fuentes',Path(sys.argv[2])if len(sys.argv)>2 else here/'res')
