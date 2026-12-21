from boston_analizar import *
import openpyxl
from scipy import stats
YGENES=['RPS4Y1','DDX3Y','KDM5D','UTY','EIF1AY']
def excel2():
 p=C/'1322211_Table_S1.xlsx'
 a=openpyxl.load_workbook(p,read_only=True,data_only=True)
 h=CalamineWorkbook.from_path(str(p))
 out=[]
 for k,sheet in enumerate(a.worksheets):
  p1=h.get_sheet_by_index(k).to_python()
  p2=list(sheet.iter_rows(values_only=True))
  nz=diff=0
  for i,row in enumerate(p1):
   for j,x in enumerate(row):
    y=p2[i][j]
    if x=='' and y is None:continue
    nz+=1
    if isinstance(x,(int,float)) and isinstance(y,(int,float)):same=np.isclose(x,y)
    else:same=bool(x==y)
    diff+=not same
  out.append(dict(hoja=k+1,filas=len(p1),cols=len(p1[0]),lectores=2,celdas=nz,diferencias=diff))
 a.close()
 return out
def qm():
 p=C/'1322211_Table_S1.xlsx'
 a=openpyxl.load_workbook(p,read_only=True,data_only=True)
 def table(i):
  b=list(a.worksheets[i].values);return pd.DataFrame(b[1:],columns=b[0]).dropna(how='all').dropna(axis=1,how='all')
 d=table(0);t=table(1)
 d=d.set_index('Donor ID')
 t['mujer2']=t.Donor_ID.map(d.Sex).map({'M':0,'F':1})
 t=t.rename(columns={'Donor_ID':'DonorID','Brain_Region':'Region','Median_UMI_Counts_per_Nucleus':'medumi','Median_Genes_per_Nucleus':'medg','Estimated_Number_of_Nuclei':'estimadas','Number_Nuclei_Sorted':'clasificadas'})
 t.DonorID=t.DonorID.astype(int).astype('str')
 f=t.set_index(['DonorID','Region'])
 assert f.index.is_unique and np.array_equal(f.mujer2,clinical().reindex(f.index).mujer)
 a.close()
 return f[['mujer2','medumi','medg','estimadas','clasificadas']].apply(pd.to_numeric,errors='coerce')
def scores():
 q,x,g,dx=parts();h=['XIST']+YGENES
 assert set(h).issubset(g)
 a=q[['n','suma_X']].join(pd.DataFrame(x[:,g.get_indexer(h)],columns=h,index=q.index)).groupby(level=[0,1]).sum()
 d=dx.join(a).join(qm())
 assert len(d)==125 and d.mujer.eq(d.mujer2).all() and d.n.sum()==1111850
 d['X']=np.log2(d.XIST/d.suma_X*1.e6+.5)
 d['Y']=np.log2(d[YGENES].sum(axis=1)/d.suma_X*1.e6+.5)
 d['delta']=d.X-d.Y
 for k in ['X','Y','delta']:
  v=d[k].to_numpy()
  h=np.sort(v);s=np.cumsum(h);u=np.cumsum(h*h);cnt=np.arange(1,len(h))
  var=u[:-1]-s[:-1]**2/cnt+u[-1]-u[:-1]-(s[-1]-s[:-1])**2/(len(h)-cnt)
  ix=var.argmin()
  th=h[ix:ix+2].mean()
  d['sg_'+k]=((d[k]>th) if k!='Y' else (d[k]<th)).astype(int)
 d['discordante']=(d.sg_X!=d.mujer)&(d.sg_Y!=d.mujer)
 d['acuerdo']=d.sg_X==d.sg_Y
 return d
def technique(d):
 u=pd.read_parquet(BOSTON/'probes.parquet',columns=['DonorID','Region','suma_X','dets','total_counts','n_genes_by_counts'])
 w=u.groupby(['DonorID','Region'],observed=True).agg(umi=('suma_X','median'),genes=('dets','median'),nucleos=('dets','size'))
 w.index=pd.MultiIndex.from_tuples(w.index.tolist(),names=['DonorID','Region'])
 assert d.n.eq(w.nucleos).all()
 t=d.join(w)
 rows=[]
 for reg in ['todas']+list(t.index.get_level_values(1).unique()):
  f=t if reg=='todas' else t.xs(reg,level=1)
  for tag,k in [('n','estimadas'),('n','clasificadas'),('umi','medumi'),('genes','medg')]:
   v=f[[tag,k]].dropna()
   if v[k].nunique()<2:continue
   r=stats.spearmanr(v[tag],v[k]);a=stats.pearsonr(v[tag],v[k])
   sc=v[tag]/v[k]
   rows.append(dict(region=reg,medida=tag,referencia=k,n=len(v),r=a.statistic,rho=r.statistic,mediana_razon=sc.median(),p25=sc.quantile(.25),p75=sc.quantile(.75),coinciden=(v[tag]==v[k]).sum()))
 return rows
def audit(d):
 rows=[];co=[];ids=[]
 for region in ['todas']+list(d.index.get_level_values(1).unique()):
  g=d.copy() if region=='todas' else d.xs(region,level=1)
  desc=dict(region=region,n=len(g),acuerdo_XY=int(g.acuerdo.sum()),discordantes=int(g.discordante.sum()),r=g.X.corr(g.Y))
  for var in ['X','Y','delta']+YGENES:
   ind=g.mujer.eq(1)
   z=g[var] if var in ['X','delta'] else (-g[var] if var=='Y' else -np.log2(g[var]/g.suma_X*1.e6+.5))
   auc=stats.mannwhitneyu(z[ind],z[~ind]).statistic/(ind.sum()*(~ind).sum())
   desc['auc_'+var]=auc
   if 'sg_'+var in g:desc['dif_'+var]=(g['sg_'+var]!=g.mujer).sum()
  rows.append(desc)
 for x in ['sg_X','sg_Y','sg_delta','mujer']:
  v=d.reset_index().pivot(index='DonorID',columns='Region',values=x)
  m=v.count(axis=1)
  for tag,mask in [('todos',m.ge(1)),('varias',m.ge(2)),('cinco',m.eq(5))]:
   ss=v.loc[mask];ok=ss.nunique(axis=1).eq(1)
   ids.append(dict(metodo=x,panel=tag,grupos=len(ss),varios=(~ok).sum(),estables=ok.sum(),observaciones=ss.count().sum(),cambios_min=pd.concat([ss.sum(axis=1),ss.count(axis=1)-ss.sum(axis=1)],axis=1).min(axis=1).sum()))
  for j,k in itertools.combinations(v,2):
   g=v[[j,k]].dropna()
   co.append(dict(metodo=x,region1=j,region2=k,n=len(g),acuerdo=(g[j]==g[k]).sum(),dif=(g[j]!=g[k]).sum()))
 return rows,co,ids
import itertools
def sensitivity(d):
 u=d.xs('ITG',level=1)
 t,m=markers()
 w=pd.read_parquet(BOSTON/'n.parquet').xs('ITG',level=1)
 t['L23']=w[T0]/w.sum(axis=1)
 t['concorde']=(u.sg_X==u.mujer)&(u.sg_Y==u.mujer)
 t['discrepa']=u.discordante
 t['estable']=d.groupby(level=0).sg_delta.nunique().eq(1)
 rows=[]
 for label,g in [('todos',t),('sin_discrepancia_doble',t[~t.discrepa]),('concorde',t[t.concorde]),('estable',t[t.estable]),('estable_concorde',t[t.estable&t.concorde])]:
  for x in ['AT180','tau_bio','siembra','braak']:
   for y,cc in [('MPC2',C0),('L23',[]),('L23',C0[:-1])]:
    r=estimates(g,x,y,cc)
    if r:rows.append(dict(panel=label,lesion=x,objetivo=y,cc=','.join(cc) or 'sin',**r))
 return rows
def main():
 d=scores()
 cross=excel2();print(cross)
 a,b,c=audit(d)
 print(report(pd.DataFrame(a),'region n acuerdo_XY discordantes r auc_X dif_X auc_Y dif_Y auc_delta dif_delta'))
 print(report(pd.DataFrame(c).query('panel=="varias"')))
 e=technique(d)
 print(report(pd.DataFrame(e).query('region in ["todas","ITG"]')))
 f=sensitivity(d);print(report(pd.DataFrame(f).query('lesion=="AT180" and objetivo=="MPC2"'),'panel n r p r_rangos'))
 for data0,tag in [(a,'firmas'),(b,'pares'),(c,'consistencia'),(cross,'lectura'),(e,'tecnico'),(f,'sensibilidad')]:save(data0,'boston_control_'+tag)
if __name__=='__main__':main()
