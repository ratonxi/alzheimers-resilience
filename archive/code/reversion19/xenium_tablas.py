from base import *
from fuentes_extra import new
from functools import lru_cache
import itertools
from razon_composicion import names_annot
XEN='13779340'
PR='NRN1 VGF SCG2 PDHA1 PDHB PRKCG MYH10'.split()
AUX='MPC1 MPC2 PDHA1 PDHB DLAT VGF NRN1 SCG2 GRHPR NDUFS8 DBT PAFAH1B3 S100B PRKCG ATP8A1 MYH10 SARM1'.split()
KNOWNP='CCK CCT7 EEF1A2 NPTN PCDH10 PGK1 PPP3CA SESN3 TRRAP TSHZ2 TSPAN7 VSNL1'.split()
KNOWNN='GRIN2B DHCR24 PIN1 PRICKLE2 SH3BP5 MEG3 NORAD MIAT'.split()
def sheet(index,s=0,skip=0):
 a=new(XEN,index-1).get_sheet_by_index(s).to_python()
 t=pd.DataFrame(a[skip+1:],columns=a[skip])
 return t.replace({'NA':np.nan,'':np.nan})
def convert(z):
 return z.apply(pd.to_numeric,errors='coerce')
@lru_cache(None)
def combined():
 x=sheet(7,skip=1).set_index('gene')
 y=sheet(2,skip=1)
 w=sheet(3,skip=1).set_index('gene')
 s=sheet(6).set_index('gene')
 z=sheet(6,1).set_index('gene')
 assert all(t.index.is_unique for t in (x,w,s,z))
 assert s.index.difference(z.index).empty
 assert len(x)==2040 and len(s)==1736 and len(w)==3407 and len(y)==9268
 out=[]
 for a,k in [('L23','L2/3.Ex'),('L4','L4.Ex'),('L5','L5.Ex')]:
  u=convert(x[[a+'_'+m for m in ['log2FoldChange','pvalue','padj','baseMean']]])
  u.columns=[a,a+'_p',a+'_q',a+'_media'];out.append(u)
 for a in ['L23','L4','L5','L6']:
  k='L2/3.Ex' if a=='L23' else a+'.Ex'
  u=convert(y[y.layer.eq(k)].set_index('gene')[['log2FoldChange','log2FoldChange_shrunk','pvalue','padj']])
  u.columns=['libre_'+a+r for r in ['','_shrunk','_p','_q']];out.append(u)
 for key,r in [('soma',s),('placa_soma',z),('placa_neurita',w)]:
  u=convert(r[['coef','p_val','p_adj'] if key=='placa_neurita' else ['logFC','p_lrt','fdr_lrt']])
  u.columns=[key,key+'_p',key+'_q'];out.append(u)
 v=pd.concat(out,axis=1);v['estres']=x.tau_stress_signature
 v['citado']=0;v.loc[v.index.isin(KNOWNP),'citado']=1;v.loc[v.index.isin(KNOWNN),'citado']=-1
 v['panel']=v.index.isin(PR)
 return v.rename_axis('gen')
def main():
 t=combined()
 m=sheet(1,s=1)
 labels=set(m.gene_name)
 save([dict(gen=s,panel=s in labels,estado=s in t.index and np.isfinite(t.at[s,'L23']),soma=s in t.index and np.isfinite(t.at[s,'soma'])) for s in sorted(set(AUX+list(names_annot())+KNOWNP+KNOWNN))],'xenium_cobertura')
 a=t.loc[t.index.isin(PR+KNOWNP+KNOWNN)]
 save(t.reset_index(),'xenium_base')
 save(a.reset_index(),'xenium_panel')
 print(report(a.reset_index(),'gen citado L23 L4 L5 soma placa_soma placa_neurita',4))
 assert (a.loc[a.citado.ne(0),['L23','L5']].mul(a.loc[a.citado.ne(0),'citado'],axis=0).sum(axis=1)>0).mean()>.75
 rows=[];summary=[]
 for label,x,y,sign in [('estados','L23','L5',1),('localizacion','placa_soma','placa_neurita',-1),('capa4_5','L4','L5',-1),('capa4_23','L4','L23',-1),('carga_propia','soma','placa_neurita',-1),('respuesta','soma','placa_soma',1),('estado23','L23','soma',-1),('estado5','L5','soma',-1)]:
  u=t.dropna(subset=[x,y,x+'_p',y+'_p']).copy()
  co=u[x]*u[y]*sign>0
  z=np.where(co,np.maximum(u[x+'_p'],u[y+'_p']),1.)
  u['conj']=z;u['holm']=holm(z);u['q']=bh(z)
  sr=dict(contraste=label,x=x,y=y,signo=sign,n=len(u),direccion=co.sum(),r=u[x].corr(u[y]),rho=stats.spearmanr(u[x],u[y]).statistic,
          nominal=(z<.05).sum(),p_min=z.min(),fdr=(u.q<.05).sum(),holm=(u.holm<.05).sum())
  summary.append(sr)
  m=u[['panel','citado',x,y,x+'_p',y+'_p',x+'_q',y+'_q','conj','q','holm']].copy()
  m.columns=['panel','citado','b1','b2','p1','p2','q1','q2','conj','q','holm']
  m['direccion']=co;m['contraste']=label
  rows.append(m.sort_values('conj').reset_index())
 v=pd.concat(rows,ignore_index=True);v['holm_global']=holm(v.conj);v['q_global']=bh(v.conj)
 save(v,'xenium_conjuncion');save(summary,'xenium_resultado')
 print(report(pd.DataFrame(summary),'contraste n direccion r rho nominal fdr holm'))
 for tag in ['localizacion','estados','capa4_5']:
  print(tag,report(v[v.contraste.eq(tag)].head(6),'gen b1 b2 conj q holm holm_global',5))
if __name__=='__main__':main()
