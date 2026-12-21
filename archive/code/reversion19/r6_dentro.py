from r6_geo import *
META='SST VGF NPTXR GAD2 GAD1 SCG3 NTRK2 SLC32A1 SCG2 SYT1 SYP NPTX2 NRN1 LHX6'.split()
LIST=META+['GAD2_GAD1','VGF_SCG2','SST_GAD1','NPTXR_SYT1','NPTXR_NPTX2','nuevos','dos']
TYPES={'Sst':0,'Pvalb':1,'Vip':2,'Lamp5':3,'L23-IT':9,'L4-IT':10}
def block(n,t,mode,ctype):
 c=n==A46
 if n=='GSE147528': t=t[t.region==('SFG' if mode=='SFG' else 'EC')]
 if n==A46 and mode=='BA9':t=t[t.region=='BA9']
 mask=t.qc&t.cl.eq(TYPES[ctype])
 if mode=='segura':mask&=t.sel
 if mode=='1500':mask&=t.n.between(1500,15000)
 z=t[mask].copy()
 z=z[z.groupby('i',observed=True).dx.transform('size')>=(10 if c else 5)]
 g=z.groupby('i',observed=True)
 d=g.agg(nuc=('n','size'),x=('dx','first'),dep=('n','median'),lib=('n','sum'),g=('g','median'),mt=('mt','median'))
 ctrl=['dep']
 if c:
  add=['age','sex','v2','v3','pre','vis']
  d=d.join(g[add].mean());d['age']=d.age.fillna(t.groupby('i',observed=True).age.first().median())
  ctrl+=['age','sex']
  if mode in ['ajuste','amplio']:ctrl+=add[2:]
 if mode=='amplio':ctrl+=['mt','g']
 if mode=='simple':ctrl=[]
 agg=np.log2((g[META].sum(min_count=1)+.5).div(d.lib+1,axis=0)*1.e6)
 v=d.join(agg)
 for i in ['GAD2_GAD1','VGF_SCG2','SST_GAD1','NPTXR_SYT1','NPTXR_NPTX2']:
  a,b=i.split('_');v[i]=v[a]-v[b]
 v['nuevos']=(v.NPTXR+v.SCG3+v.GAD2)/3
 v['dos']=(v.SST+v.VGF)/2
 return v,ctrl
def fit(t,cc,cols,n,mode,typ,cond):
 if not len(cols) or len(t)<6 or t.x.nunique()<2:return []
 cc=[x for x in cc if t[x].nunique()>1]
 t=t.dropna(subset=cc+cols)
 if len(t)<6:return []
 H,df=component(t,cc)
 if df<3:return []
 y=t[cols].to_numpy(float)
 a=unit(H@stats.rankdata(t.x));b=unit(H@stats.rankdata(y,axis=0))
 if np.linalg.norm(a)<.99:return []
 R=a@b
 p=np.clip(2*stats.t.sf(abs(R)*np.sqrt(df/np.maximum(1.-R*R,1.e-9)),df),1.e-12,1.)
 hi=t.x>=5 if n==A46 else t.x.eq(6 if n=='GSE147528' else 1);lo=t.x<=2 if n==A46 else t.x.eq(0)
 dif=y[hi].mean(0)-y[lo].mean(0) if hi.sum()>0 and lo.sum()>0 else np.full(len(cols),np.nan)
 rows=[]
 for j,g in enumerate(cols):
  if np.linalg.norm(b[:,j])<.9:continue
  rows.append(dict(serie=n,modelo=mode,clase=typ,ajuste=cond,variables='+'.join(cc),medida=g,n=len(y),nucleos=t.nuc.sum(),gl=df,cambio=dif[j],r=R[j],p=p[j],varia=True))
 return rows
def aggregate(r):
 ans=[]
 for (cl,c),b in r.groupby(['clase','ajuste']):
  q=combine(b)
  if len(q):ans.append(q.assign(clase=cl,ajuste=c))
 a=pd.concat(ans,ignore_index=True)
 s=a[(a.ajuste=='base')&(a.modelo=='principal')].copy()
 flag=(s.clase=='Sst')&s.medida.eq('GAD2_GAD1')|(s.clase=='Sst-Pvalb')&s.medida.isin(['VGF','NPTXR','GAD2','SCG3','GAD2_GAD1'])|(s.clase=='Sst-L23-IT')&s.medida.isin(['VGF','NPTXR','SCG3'])
 assert flag.sum()==9
 k=s[flag].index;a.loc[k,'holm9']=holm(a.loc[k,'p'])
 return a
def main():
 rows=[]
 for n in SERIES:
  t=link(n)
  for mode in ['principal','simple','segura','ajuste','amplio','1500','SFG','BA9']:
   for cl in TYPES:
    z,cc=block(n,t,mode,cl)
    if cl=='Sst':
     first=z
     if mode in ['principal','segura','ajuste','simple','BA9']:
      for label,nuis in [('SST',['SST']),('VGF',['VGF']),('SST_VGF',['SST','VGF']),('nuevos',['nuevos']),('GAD1',['GAD1']),('SST_VGF_GAD1',['SST','VGF','GAD1'])]:
       z0=z.copy()
       for key in nuis:z0[key]=z0[key].rank()
       rows.extend(fit(z0,cc+nuis,[i for i in LIST if i not in nuis],n,mode,cl,label))
    rows.extend(fit(z,cc,LIST,n,mode,cl,'base'))
    if cl=='Sst':continue
    ix=z.index.intersection(first.index);x=first.loc[ix].copy()
    assert x.x.equals(z.loc[ix,'x'])
    x[LIST]=x[LIST]-z.loc[ix,LIST]
    extra=[]
    for c in cc:
     if c not in ['age','sex']:
      x[c+'_otra']=z.loc[ix,c];extra.append(c+'_otra')
    rows.extend(fit(x,cc+extra,LIST,n,mode,'Sst-'+cl,'base'))
  print(n,len(rows),flush=True)
 a=pd.DataFrame(rows);save(a,'r6_gse_clases')
 b=aggregate(a);save(b,'r6_gse_clases_meta')
 print(report(b[b.holm9.notna()],'clase medida k n r_neg z p holm9 p_peor',6))
 print(report(b.query("modelo=='principal' and ajuste in ['SST_VGF','nuevos'] and medida in ['SST','VGF','NPTXR','GAD2','nuevos','SCG3']"),'ajuste medida k n r_neg z p p_peor',6))
if __name__=='__main__':main()
