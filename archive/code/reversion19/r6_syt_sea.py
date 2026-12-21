from r6_pan_sea import prepare,V3,HT,MULTI,join0,ANAT,massfit,BASE_SEA,STEMS
from base import *
P='SYTL2 SYT2 STOML2 SYP SYN1 SYN2 SYT1 SNAP25 STXBP1 DLG4 MAP2 CAMK2A GRIA1 GRIA2 VGF SST GAD1 NRXN3 NRXN1 NPTX2 NRN1 SCG2 SCG3 BDNF FOS ARC EGR1 NPAS4 NTRK2 RAB3A SHC3 TANC1 LGI2 ADCY2 NPPC'.split()
def calculate(cl):
 z=prepare(cl,P)
 out={};rows=[]
 for (a,tech),(q,r,h,m) in z.items():
  g=m.SYTL2
  rows.append(dict(clase=cl,zona=a,tecnica=tech,n=len(q),nuc=q.n.sum(),mediana=g.median(),positivos=(g>0).sum(),total=g.sum(),cpm=1.e6*g.sum()/q.suma_X.sum(),m_cpm=(1.e6*g/q.suma_X).median()))
  for j,mat in enumerate([r,h]):
   k=mat.copy()
   for tag,li in [('pre','SYP SYN1 SYN2 SYT1 SNAP25 STXBP1'),('post','DLG4 MAP2 CAMK2A GRIA1 GRIA2'),('activo','FOS ARC EGR1 NPAS4'),('granos','VGF SCG2 SCG3')]:
    c=[g for g in li.split() if g in mat];assert len(c)>=2
    k[tag]=mat[c].mean(axis=1)
    k['SYTL2_'+tag]=mat.SYTL2-k[tag]
   out[a,tech,j]=q,k
 for a,b,t in [('MTG','DFC',V3),('ITG','STG',HT),('MTG','DFC',MULTI)]:
  for i in [0,1]:
   if (a,t,i)not in out or (b,t,i)not in out:continue
   v,y=out[a,t,i];w,h=out[b,t,i]
   ix=v.index.intersection(w.index)
   out[a+'+'+b,t,i]=(v.loc[ix]+w.loc[ix])/2.,(y.loc[ix]+h.loc[ix])/2.
 return out,rows
def analyses(x,y,cl,a,t,i,pair=False):
 quality=['balance','ln','rinlocal'];cc=['edad','mujer','prof']+(['prof2'] if pair else [])
 d=join0(x.join(y))
 d['bajos']=d.braak.le(2).astype(float);d['altos']=d.braak.ge(5).astype(float)
 d['intermedios']=d.braak.between(3,4).astype(float)
 d['temprano']=d.braak.between(2,3).astype(float)
 tasks=[('braak','principal',cc),('memoria','principal',ANAT),
        ('braak','calidad',cc+quality),('memoria','calidad',ANAT+cc[2:]+quality),
        ('braak','placas',cc+['cerad']),('tau_r','local',cc),
        ('tau_r','global',cc+['am_r','braak']),('memoria','minima',BASE_SEA)]
 if not pair and cl=='Astrocyte':
  tasks+=[('intermedios','medio',cc),('temprano','medio',cc),('altos','alto',cc)]
 if not pair and cl=='L23-IT':
  tasks+=[('braak','perfil',cc+['pre','post','activo','granos']+quality)]
 if '+'not in a:tasks=[r for r in tasks if r[1] in ['principal','local','medio','alto']]
 names=list(y);rows=[];cor=[]
 for var,label,adj in tasks:
  w=d[d.con_mri] if var=='memoria' else d
  adj=[g for g in adj if w[g].std()>1e-10]
  r=massfit(w,[k for k in names if k not in adj],var,adj,invert=var!='memoria')
  if len(r):rows.append(r.assign(region=a,tecnica=t,subtipo=i,clase=cl,modelo=label,variable=var,par=int(pair)))
 if not pair and a in ['MTG+DFC','ITG+STG'] and cl in ['L23-IT','Astrocyte']:
  for label,adj in [('minimo',cc),('patologia',cc+['braak','cerad','tau_r','am_r']),('calidad',cc+['braak','cerad','tau_r','am_r']+quality),('pre',cc+['braak','cerad','pre','post']+quality)]:
   adj=[g for g in adj if d[g].std()>1e-10]
   r=massfit(d,[k for k in names if not k.startswith('SYTL2') and k not in adj],'SYTL2',adj,invert=True)
   if len(r):cor.append(r.assign(region=a,tecnica=t,subtipo=i,clase=cl,modelo=label))
 return rows,cor
def main():
 allz={};desc=[]
 for c in STEMS:
  z,r=calculate(c);allz[c]=z;desc.extend(r)
  print(c,len(z),flush=True)
 a0=allz['L23-IT'];rows=[];cor=[]
 for cl,z in allz.items():
  for (a,t,i),(v,y)in z.items():
   r,c=analyses(v,y,cl,a,t,i);rows+=r;cor+=c
   if cl=='L23-IT' or (a,t,i)not in a0 or '+'not in a:continue
   q,w=a0[a,t,i]
   ix=q.index.intersection(v.index)
   u=q.loc[ix].copy();u['prof2']=v.loc[ix,'prof']
   for p in ['ln','balance','rinlocal']:u[p]=(u[p]+v.loc[ix,p])/2
   r,c=analyses(u,w.loc[ix]-y.loc[ix],cl,a,t,i,True);rows+=r;cor+=c
 f=pd.concat(rows,ignore_index=True);g=pd.concat(cor,ignore_index=True)
 keep=f.par.eq(1)&f.region.eq('MTG+DFC')&f.tecnica.eq(V3)&f.modelo.eq('principal')&f.subtipo.eq(0)&f.senal.eq('SYTL2')
 assert keep.sum()<=20
 f.loc[keep,'holm20']=holm(np.r_[f.loc[keep,'p'],np.ones(20-keep.sum())])[:keep.sum()]
 f['qtotal']=bh(f.p.fillna(1));g['qtotal']=bh(g.p.fillna(1))
 save(f,'r6_syt_sea');save(g,'r6_syt_sea_cor');save(desc,'r6_syt_sea_cobertura')
 print(report(f[keep].nsmallest(6,'p'),'clase variable n b r p holm20 p_rangos mejora',5),flush=True)
if __name__=='__main__':main()
