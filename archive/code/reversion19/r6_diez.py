from r6_pan import readfull,SERIES,A46,ADJUST,component,unit,combine,trained,config
from r6_tres_otras import PRIMARY,load,rowset,design
from r6_puente_frontal import useplus,GENES,TRIPLE,SEEDS
from base import *
from scipy.special import ndtr,ndtri
import warnings
CL={0:'Sst',1:'Pvalb',9:'L23-IT'}
G0=list(dict.fromkeys(GENES+SEEDS+'NRXN1 NRXN2 NRXN3 VAMP2 GRIN1 SYN2 NPTX2 SST GAD2 SLC32A1 GAD1 NPY CORT SLC6A1 CALB2 PVALB VIP LHX6 PPP1R15A ATF3 ATF4 ATF5 HSPA5 HSPD1 CLPP HSPA9 DDIT4 ASNS CHAC1 TRIB3 HMOX1 JUN EGR1 FOS SCG2 SCG3 PCSK2 CPE GABRA1 GABRB2 GABRG2 GPHN CFL1 CFL2 STMN2 RPH3A SNCA THY1 MIAT APLP2 GPX3 COL5A2'.split()))
PAIR=['/'.join(z)for z in TRIPLE]
TEST=['VGAT_GAD','GAD2/GAD1','VGAT_ves']
def features(z):
 f=useplus(z)
 pairs={'VGAT_GAD':('SLC32A1',['GAD1','GAD2']),'VGAT_ves':('SLC32A1',['SYP','SYN1','SYT1','SNAP25','STXBP1']),'VGAT_ves6':('SLC32A1',['SYP','SYN1','SYT1','SNAP25','STXBP1','VAMP2']),'NRXN3_rel':('NRXN3',['NRXN1','NRXN2'])}
 sets={'sintesis':['GAD1','GAD2'],'vesicula':['SYP','SYN1','SYT1','SNAP25','STXBP1'],'granulos':['VGF','SCG2','SCG3'],'granulosS':['VGF','SCG2','SCG3','SST']}
 needs={g:g.split('/')for g in f}
 for key,(a,bb)in pairs.items():
  if set([a]+bb)<=set(z):
   f[key]=z[a]-z[bb].mean(axis=1);needs[key]=[a]+bb
 for name,gs in sets.items():
  if set(gs)<=set(z):
   f[name]=z[gs].mean(axis=1);needs[name]=gs
 for name in ['granulos','granulosS']:
  if name in f:
   f[name+'_ves']=f[name]-f.vesicula
   needs[name+'_ves']=sets[name]+sets['vesicula']
 for a,b in [('THY1','DDIT3'),('MIAT','DDIT3'),('MIAT','LONP1'),('COL5A2','GPX3'),('SLC32A1','GAD1'),('SLC32A1','GAD2'),('SLC32A1','SLC6A1'),('DDIT3','ATF4'),('CAP2','CFL1')]:
  if a in z and b in z:f[a+'/'+b]=z[a]-z[b];needs[a+'/'+b]=[a,b]
 return f,needs
def groups(sens):
 for h in SERIES:
  for j in CL:
   mode='principal'
   if sens=='firme':mode='segura'
   if sens=='autor'and h==A46:mode='autor'
   d,x=readfull(h,j,mode)
   cols=x.columns.intersection(G0)
   if len(d)<5 or len(d.x.unique())<2:continue
   adj=ADJUST.copy()if h==A46 else['dep']
   if sens=='sinprof':adj=[c for c in adj if c!='dep']
   yield 'inicial',h,j,d,adj,x[cols],d.lib,mode
 for k,(area,dx,ref)in PRIMARY.items():
  q,x=load(k,allg=True);x=x[x.columns.intersection(G0)]
  uk=k=='297004';base='autor'if uk else'modelo'
  mode=('autor_qc'if uk else 'segura')if sens=='firme'else('alternativa'if uk and sens=='autor'else base)
  cut=10 if uk else 5
  for j in CL:
   t=q[q.region.eq(area)&q.modo.eq(mode)&q.clase.eq(j)&q.dx.isin([dx,ref])&q.nuc.ge(cut)]
   if len(t)<6 or len(t.dx.unique())<2 or t.dx.value_counts().min()<2:continue
   d,z,w=rowset(q,x,[j],area,mode,cut,[dx,ref])
   if uk:
    d,adj=design(d,[j],'dx')
    if d is None:continue
   else:d=d.assign(x=d.dx.eq(dx).astype(float),dep_r=d.dep.rank());adj=['dep_r']
   if sens=='sinprof':adj=[c for c in adj if 'dep'not in c]
   v=x.loc[t.index].set_axis(t.idp).reindex(d.index)
   lib=t.set_index('idp').lib.loc[d.index]
   assert np.allclose(z[j].loc[d.index],np.log2((v+.5).div(lib+1,axis=0)*1.e6))
   yield 'nueva',k,j,d,adj,v,lib,mode
def score(d,cc,x,lib,pc):
 H,df=component(d,cc)
 if df<2:return
 cond=d.x.to_numpy(float)
 u=unit(H@stats.rankdata(cond))
 if np.linalg.norm(u)<.9:return
 if pc==0:
  x=x.loc[:,x.min(axis=0)>0]
  if not {'SYP','SYN1','SYT1','SNAP25','STXBP1'}<=set(x):return
 z=np.log2((x+pc).div(lib+pc*2,axis=0)*1.e6)
 f,need=features(z)
 a=f.to_numpy()
 B=unit(H@stats.rankdata(a,axis=0))
 r=np.clip(u@B,-1.,1.)
 p=np.clip(2*stats.t.sf(abs(r)*np.sqrt(df/np.maximum(1.-r*r,1e-14)),df),1.e-14,1.)
 b=cond@H@a/(cond@H@cond)
 mn=x.median().to_dict();pct=x.gt(0).mean().to_dict();lo=x.min().to_dict()
 out=pd.DataFrame(dict(senal=f.columns,n=len(d),df=df,gl_max=len(d)-2,r=r,p=p,b=b,abrev=100*np.expm1(b*np.log(2)),z=-np.sign(r)*ndtri(p*.5),varia=np.linalg.norm(B,axis=0)>.9))
 for tag,d0 in [('mediana',mn),('frac',pct),('minimo',lo)]:out[tag]=[min(d0[h]for h in need[g])for g in out.senal]
 out['entrena']=[max(trained().get(h,0)for h in need[g])for g in out.senal]
 return out,(u,B,H,cond)
def analyze():
 out=[];probes=[]
 for sens in ['base','firme','autor','sinprof']:
  for group,h,cl,d,cc,x,lib,mode in groups(sens):
   for pc in ([.5,0.,.1,1.]if sens=='base'else[.5]):
    res=score(d,cc,x,lib,pc)
    if res is None:continue
    f,o=res
    if pc==.5 and sens=='base'and group=='inicial':
     a=config(h,CL[cl],sub=G0)[0];m=f.set_index('senal').reindex(a.index)
     assert np.allclose(a.r,m.r,atol=1.e-6)
    out.append(f.assign(serie=h,bloque=group,clase=CL[cl],version=sens,pc=pc,modo=mode))
  print(sens,len(out),flush=True)
 a=pd.concat(out,ignore_index=True);a.loc[a.mediana==0,'alerta']='mediana cero'
 save(a,'r6_diez_datos')
 return a
def met(a):
 rows=[]
 for labels,s in a[a.varia].groupby(['bloque','version','pc','clase','senal']):
  if len(s)<2:continue
  assert s.serie.is_unique
  b=combine(s.z.values[:,None],s.r.values[:,None],s.n.values).iloc[0].to_dict()
  rows.append(dict(zip(['bloque','version','pc','clase','senal'],labels),**b,mediana=s.mediana.min(),frac=s.frac.min(),minimo=s.minimo.min(),pico=s.r.abs().max(),maximo=s.r.max(),bajo=s.r.min(),sin_falta=int((s.minimo>0).sum())))
 q=pd.DataFrame(rows)
 for sel,n,col in [(q.clase.isin(['Sst','Pvalb'])&q.senal.isin(TEST),6,'holm6'),(q.clase.eq('L23-IT')&q.senal.isin(SEEDS+PAIR),8,'holm8'),(q.clase.isin(['Sst','Pvalb'])&q.senal.isin(SEEDS+PAIR),16,'holm16')]:
  def hp(x):return holm(np.r_[x,np.ones(n-len(x))])[:len(x)]
  q.loc[sel,col]=q[sel].groupby(['bloque','version','pc']).p.transform(hp)
 q['q_panel']=q.groupby(['bloque','version','pc']).p.transform(bh)
 save(q,'r6_diez_meta')
 v=q[(q.version=='base')&(q.pc==.5)]
 print(report(v[v.holm6.notna()],'bloque clase senal k n neg mediana z p holm6',4))
 print(report(v[v.holm8.notna()],'bloque clase senal k n neg mediana z p holm8',4))
 return q
if __name__=='__main__':met(analyze())
