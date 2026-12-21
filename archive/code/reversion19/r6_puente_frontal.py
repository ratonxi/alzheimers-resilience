from r6_puente_sea import *
from r6_somas_cruce import calc
from r6_somas import cmp
from r6_rsrp_pares import detect
from collections import Counter
import itertools as it
GENES=list(dict.fromkeys(CORE+['STMN2','MAP1B','NRXN1','NRXN2','VGF','SLC6A1','SLC17A7','PVALB','CAMK2A','GPHN','SYT1','SYP','SNAP25','STXBP1','SYN1','SCG2']))
RAT=TRIPLE+[('DDIT3','LONP1'),('CAP2','FBXW7'),('GAD2','GAD1')]
def useplus(y):
 t=y.copy()
 for a,b in RAT:
  if a in y and b in y:t[a+'/'+b]=y[a]-y[b]
 for key,g,v in [('NRXN3_rel','NRXN3',['NRXN1','NRXN2']),('VGAT_GAD','SLC32A1',['GAD1','GAD2']),('VGAT_ves','SLC32A1',['SYT1','SYP','SNAP25','STXBP1','SYN1'])]:
  if g in y and set(v)<=set(y):t[key]=y[g]-y[v].mean(axis=1)
 return t
def picks(t):
 for method in ['si','qc','si_hide','qc_hide','si_v50','qc_v50']:
  mask=t['qc'if method.startswith('qc')else method]
  code=t['cl'+method[2:]]
  for name,k in [('Sst',0),('Pvalb',1),('L23',9),('L4',10),('L5',11),('L6',12),('Vip',2),('Lamp5',3),('inhi',-2),('exci',-3),('total',-1)]:
   if k==-1 and method!='qc':continue
   hit=code.eq(k)if k>=0 else code.between(0,8)if k==-2 else code.between(9,17)if k==-3 else t.qc
   yield method,name,mask&hit
def joint(t):
 s=(t[GENES]>0)
 ss=s.SST;s1=s.VGF;r=s.RSRP1;g=s.GAD1|s.GAD2
 k=s.SLC32A1
 return dict(n=len(t),personas=t.idp.nunique(),**s.sum().to_dict(),sst_vgf=int((ss&s1).sum()),ninguno=int((~ss&~s1).sum()),ninguno_gad2=int((~ss&~s1&s.GAD2).sum()),ninguno_rsrp1=int((~ss&~s1&r).sum()),ninguno_gad_rsrp=int((~ss&~s1&g&r).sum()),gad=int(g.sum()),gad2_vgat=int((s.GAD2&k).sum()),excitador=int((s.SLC17A7|s.CAMK2A).sum()),ambos=int((g&(s.SLC17A7|s.CAMK2A)).sum()),sst_vgf_rsrp_gad2=int((ss&s1&r&s.GAD2).sum()),sst_vgf_rsrp_gad2_lonp=int((ss&s1&r&s.GAD2&s.LONP1).sum()),sst_vgf_rsrp_gad2_nr=int((ss&s1&r&s.GAD2&s.NRXN3).sum()))
def compareblocks(t,method,name):
 a=t[t.grupo.eq('AT8')];b=t[t.grupo.eq('MAP2')]
 columns=pd.Index(range(1,9))
 cnt=pd.concat([d.groupby('idp').size()for d in [a,b]],axis=1).fillna(0)
 fb=[]
 for cut in [1,3,5,10]:
  use=cnt.index[cnt.min(axis=1)>=cut]
  sa=a[a.idp.isin(use)];sb=b[b.idp.isin(use)]
  fb.append(dict(modo=method,clase=name,corte=cut,personas=len(use),AT8=len(sa),MAP2=len(sb),donantes_AT8=a.idp.nunique(),donantes_MAP2=b.idp.nunique(),AT8_total=len(a),MAP2_total=len(b)))
 def panel(d):
  w=d[GENES].groupby(d.idp).sum()
  lib=d.n.groupby(d.idp).sum()
  dep=d[['n','mt','genes']].groupby(d.idp).mean()
  pct=d[GENES].gt(0).groupby(d.idp).mean()*100
  z=np.log2((w+.5).div(lib+1,axis=0)*1.e6)
  return w,pct,useplus(z),dep
 aa,pa,la,da=panel(a);bb,pb,lb,db=panel(b)
 reach=[]
 for info in fb:
  cut=info['corte']
  idx=cnt.index[cnt.min(axis=1)>=cut]
  if len(idx)<3:continue
  ar=aa.loc[idx];br=bb.loc[idx]
  avail=(ar+br)>0
  paired=(ar>0)&(br>0)
  for m,y0 in [('log2',la.loc[idx]-lb.loc[idx]),('dif_det',pa.loc[idx]-pb.loc[idx])]:
   # Cada gen con doble cero se deja como empate. Los cocientes con ausencia se diagnostican por separado.
   y=y0.copy()
   y[GENES]=y[GENES].where(avail,0.)
   seen=paired.sum().to_dict()
   for g,h in RAT:
    if g in paired and h in paired:
     seen[g+'/'+h]=int((paired[g]&paired[h]).sum())
   out=calc(y).reset_index(names='gen')
   if m!='log2':out['delta']=np.nan
   out['completos']=out.gen.map(seen)
   out['min_AT8']=out.gen.map(ar.min().to_dict())
   out['min_MAP2']=out.gen.map(br.min().to_dict())
   out['lect_AT8']=out.gen.map(ar.sum().to_dict())
   out['lect_MAP2']=out.gen.map(br.sum().to_dict())
   out['observado']=int(len(idx))
   reach.append(out.assign(**info,medida=m))
 return fb,reach
def run():
 t=frontal();t=t[t.grupo.ne('control')].copy()
 assert t.idp.nunique()==8 and t.qc.sum()==34904
 assert set(GENES)<=set(t)
 counts=[];nr=[];rows=[]
 for method,name,ok in picks(t):
  d=t[ok]
  for k,sub in d.groupby('grupo'):
   counts.append(dict(modo=method,clase=name,grupo=k,**joint(sub)))
  fb,bb=compareblocks(d,method,name)
  nr+=fb;rows+=bb
 cov=pd.DataFrame(nr);c=pd.DataFrame(counts);b=pd.concat(rows,ignore_index=True)
 b['q']=bh(b.p)
 save(c,'r6_puente_presencia');save(cov,'r6_puente_cobertura');save(b,'r6_puente_frontales')
 sel=c.clase.isin(['Sst','Pvalb','L23'])&c.grupo.eq('AT8')&c.modo.isin(['si','qc','si_v50'])
 print(report(c[sel],'modo clase n personas SST VGF RSRP1 GAD2 SLC32A1 excitador sst_vgf_rsrp_gad2'))
 print(report(cov[cov.clase.isin(['Sst','Pvalb','L23'])&cov.corte.eq(5)&cov.modo.isin(['si','qc','si_v50'])],'modo clase personas AT8 MAP2'))
 print(report(b[(b.medida=='log2')&b.clase.eq('L23')&(b.modo=='si')&(b.corte==5)&b.gen.isin(SEEDS+['STMN2','VGF','NRXN3','GAD2','CAP2/DDIT3','FBXW7/DDIT3'])],'gen delta fneg n p completos min_AT8 min_MAP2',4))
if __name__=='__main__':run()
