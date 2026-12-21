from ndu_recortes import *
from auditar_tamano import booknum
from collections import Counter
import re
KY=dict(zip('IVLFCMAGTSWYPHEDNQKR',[4.5,4.2,3.8,2.8,2.5,1.9,1.8,-.4,-.7,-.8,-.9,-1.3,-1.6,-3.2,-3.5,-3.5,-3.5,-3.5,-3.9,-4.5]))
PHYS=['largo','hidro','lisina','arginina','acido','cys','met','aroma','carga','prop_try','tramos','fraccion','interior']
def descriptor(seq):
 c=Counter(seq.upper());n=sum(c[k] for k in KY)
 if n<12:return {}
 q={k:c[k]/n for k in KY}
 v=sum(KY[k]*q[k] for k in KY)
 charge=q['K']+q['R']-q['E']-q['D']
 seg=re.split('[KR](?!P)',seq)
 return dict(largo=np.log2(n),hidro=v,lisina=q['K'],arginina=q['R'],acido=q['E']+q['D'],cys=q['C'],met=q['M'],aroma=q['F']+q['Y']+q['W'],
   carga=charge,prop_try=sum(6<=len(z)<25 for z in seg)/n,tramos=len(seg)/n,fraccion=sum(len(z) for z in seg if 6<=len(z)<25)/n,
   interior=max(np.convolve([KY.get(y,0) for y in seq],np.ones(19)/19,mode='valid')))
def extra_s1():
 w=booknum();s=pd.DataFrame(w.get_sheet_by_index(1).to_python()[5:])
 s=s[[1,11,12,13]];s.columns=['proteina','AD_NCI','MCI_NCI','AD_MCI']
 assert s.proteina.is_unique and np.allclose(s.AD_NCI-s.MCI_NCI,s.AD_MCI)
 s['ac']=s.proteina.str.split('|',regex=False).str[1]
 s['gen']=s.proteina.str.split('|',regex=False).str[0]
 s['pico']=s.MCI_NCI-s.AD_NCI/2
 return s[~s.ac.duplicated(keep=False)].set_index('ac')
def physical(ann):
 q=pd.read_parquet(C/'pep_hurst_desc.parquet',columns=['Accession','Sequence']).set_index('Accession').Sequence
 return pd.DataFrame([descriptor(q[i]) if i in q and isinstance(q[i],str) else {} for i in ann.uniprot],index=ann.index).reindex(columns=PHYS)
def personal(xt,table,outcomes):
 # Target-free protein property associations within each sample, coefficients scaled to 1SD.
 ok=table.largo.notna()&xt.notna().all()&(~table.uniprot.isin(outcomes))&(~table.gen.str.match(r'^NDU|^ATP5|^COX[45678]|^UQCR|^SDH[ABCD]$',na=False))
 z=xt.loc[:,ok].values
 cols=PHYS+['media','dispersion']
 a=table.loc[ok,cols].copy()
 Q=st(a)
 r=st(z-z.mean(axis=0)).T
 corr=(Q.T@r)/(len(z)-1)
 # Use slope in log2 per SD without dividing by the within-protein SD.
 f=pd.DataFrame((z-z.mean(axis=0))@Q/len(a),index=xt.index,columns=['sesgo_'+k for k in cols])
 f['cobertura']=xt.notna().mean(axis=1)
 f['mediana']=xt.median(axis=1)
 f['rango']=xt.quantile(.9,axis=1)-xt.quantile(.1,axis=1)
 return f
def measure():
 d,a,b,ann,_=inputs()
 ac=ann.uniprot
 h=physical(ann);h['media']=b.mean();h['dispersion']=b.std();h['cobertura']=b.notna().mean()
 h['disponible']=b.notna().all()
 t=ann.join(h)
 out=set(idsmain().values())|set(wanted())|set(['P14136','O15061','P02649','P05067','P10636','P61764','P21579','P17600','Q92777'])
 personal_scores=personal(b,t,out)
 assert len(personal_scores)==len(d) and personal_scores.index.equals(d.index)
 q=b.groupby(d.dx).mean().T
 for key,g,v in [('AD_NCI','AD','Control'),('MCI_NCI','MCI','Control'),('AD_MCI','AD','MCI')]:t[key]=q[g]-q[v]
 t['pico']=t.MCI_NCI-t.AD_NCI/2
 t['pico_extremo']=np.where(t.MCI_NCI>0,np.minimum(t.MCI_NCI,-t.AD_MCI),np.minimum(-t.MCI_NCI,t.AD_MCI))
 s=extra_s1()
 for g in ['AD_NCI','AD_MCI','MCI_NCI','pico']:t['F_'+g]=t.uniprot.map(s[g])
 z=t[t.disponible&~t.gen.isna()].copy()
 for s in ['AD_NCI','AD_MCI','MCI_NCI','pico']:
  z['orden_'+s]=stats.rankdata(-abs(z[s]),method='min')
 for k in ['NDUFS8','NDUFS4','GRHPR','HNRNPR','VGF','PAFAH1B2','PAFAH1B3']:
  assert k in z.gen.values
 return d,b,t,z,personal_scores
def run():
 d,b,t,z,f=measure()
 print('proteínas',len(z),z.largo.notna().sum(),'pico fuera de extremos',z.pico_extremo.gt(0).sum(),flush=True)
 comp=[]
 for key,u in [('todas',z),('NDU',z[z.gen.str.match(r'^NDUF[ABCSV]\d+$')]),('otras',z[~z.gen.str.match('^NDU')])]:
  for s in ['AD_NCI','AD_MCI','MCI_NCI','pico']:
   v=u.dropna(subset=['F_'+s]).copy()
   comp.append(dict(panel=key,contraste=s,n=len(v),r=v[s].corr(v['F_'+s]),rho=v[s].corr(v['F_'+s],method='spearman'),concordancia=(v[s]*v['F_'+s]>0).sum(),med_temporal=v[s].abs().median(),med_frontal=v['F_'+s].abs().median()))
 base_cols=['pico','MCI_NCI','AD_MCI','AD_NCI']
 items=[]
 for factor in PHYS+['media','dispersion']:
  for y in base_cols+['F_'+j for j in base_cols]:
   v=z.dropna(subset=[factor,y])
   items.append(dict(atributo=factor,contraste=y,n=len(v),r=v[y].corr(v[factor]),rho=v[y].corr(v[factor],method='spearman')))
 print(report(pd.DataFrame(comp).iloc[:8],None,3))
 print(pd.DataFrame(items).query("contraste in @base_cols").pivot(index='atributo',columns='contraste',values='rho').round(3).to_string())
 print(report(z[z.gen.isin(['NDUFS8','NDUFS4','HNRNPR','GRHPR','VGF','PAFAH1B2','PAFAH1B3','SCG2'])],'gen AD_NCI MCI_NCI AD_MCI pico F_pico orden_pico',4))
 d=d.copy();d['lpmi']=np.log(d.pmi)
 q=d.join(f)
 scores=[]
 for label,ok,v in groups0(2026,d):
  cv=CORE0 if label=='AD_MCI' else CORE0[:-1]
  p=massfit(q[ok],list(f),v,cv,True)
  scores.append(p.assign(grupo=label))
 qc=pd.concat(scores,ignore_index=True);qc['holm']=holm(qc.p)
 print(report(qc.nsmallest(10,'p'),'grupo senal n r p holm mejora',4))
 save(z,'pico_perfil');save(items,'pico_atributos');save(qc,'pico_control');save(comp,'pico_compara')
 f.to_parquet(C/'ndu_qc.parquet',index=False)
if __name__=='__main__':run()
