from gabitto import *
from perfil_clin import *
from itertools import combinations
def publ():
 v=tab('gabitto_st4')
 sets=[set(g.loc[g.publicado & g.tipo.str.match('Sst_'),'tipo']) for _,g in v[v.fuente.str.startswith('MTG_RNAseq')].groupby('fuente')]
 assert len(sets)==2 and sets[0]==sets[1] and HIGH<=sets[0] and len(sets[0])==10
 return sets[0]
VUL=publ();REST=VUL-HIGH
def inputs(name):
 if name=='MERFISH':
  v=pd.read_parquet(OLD/'merfish.parquet',columns=['id','layer','good','Subclass','Supertype','conf']).rename(columns={'Subclass':'sub','Supertype':'sup'})
  v=v.loc[v.good&v['sub'].isin(INH+EXC)].copy()
  v['layer']=v.layer.astype(str)
 else:
  file='atac_orden' if name=='ATAC' else 'rna_final'
  u=pd.read_parquet(OLD/(file+'.parquet'),columns=['sub','sup','id','multi','ok'])
  v=u.loc[u.ok&u.multi.eq(name=='Multi')&u['sub'].isin(INH+EXC)]
 return v
def abc(v):
 d=derived(group(v))
 s=v.loc[v['sub'].eq('Sst')]
 z=s.groupby(['id','sup'],observed=True).size().unstack(fill_value=0).reindex(d.index,fill_value=0)
 assert np.array_equal(d.S,z.sum(axis=1))
 d['A']=d.H;d['B']=z.reindex(columns=sorted(REST),fill_value=0).sum(axis=1);d['V']=d.H+d.B
 d['C']=d.S-d.V;d['otrasI']=d.I-d.S;d['N']=d.I+d.E
 assert d.C.ge(0).all() and d.otrasI.ge(0).all()
 for lab in ['A','B','C','V','S']:
  d['f'+lab]=np.log((d[lab]+.5)/(d.otrasI+.5))
  d['p'+lab]=np.log((d[lab]+.5)/(d.N-d[lab]+.5))
  d['n'+lab]=d[lab]/d.N
 for l,r in [('B','A'),('B','C'),('A','C'),('V','C')]:
  d[l+r]=np.log((d[l]+.5)/(d[r]+.5))
 d['lnS']=np.log(d.S+.5)
 return d,z
def stain(saveqc=False):
 s=remap(gd(1).set_index('Donor ID'))
 sa=s['Severely Affected Donor'].eq('Y')
 assert sa.sum()==11
 v=remap(gd(2).set_index('Donor ID'))
 assert len(v)==84 and set(s.index)==set(v.index)==set(P.index)
 d=pd.DataFrame(index=v.index)
 d['SA']=sa.astype(int)
 rows=[];tabs={}
 for label,field in [('gr','Grey matter'),('u2','Layer2'),('u3','Layer3'),('iv','Layer4'),('profunda','Layer5-6')]:
  t=pd.DataFrame(index=v.index)
  for col,part in [('n',''),('floja','weak '),('media','moderate '),('alta','strong ')]:
   t[col]=pd.to_numeric(v['number of NeuN '+part+'positive cells_'+field])
  t['area']=pd.to_numeric(v['NeuN area analyzed_'+field])
  assert np.allclose(t.n,t.floja+t.media+t.alta) and t.area.gt(0).all() and t.n.gt(0).all()
  ref=pd.to_numeric(v['number of NeuN positive cells per area_'+field])
  mx=(ref-t.n/t.area).abs().max()
  mr=(t.n/t.area/ref-1).abs().max()
  assert mx<5.e-8 and mr<.0025,(label,mx,mr)
  rows.append(dict(capa=label,n=len(t),min_marcadas=t.n.min(),mediana=t.n.median(),error=mx,error_pct=mr*100))
  tabs[label]=t
 tabs['alta']=tabs['u2']+tabs['u3']
 for lab,w in tabs.items():
  d['dens_'+lab]=1.e6*w.n/w.area
  d['logD_'+lab]=np.log(d['dens_'+lab])
  d['int_'+lab]=(w.alta+.5*w.media)/w.n
  d['weak_'+lab]=w.floja/w.n
  d['strong_'+lab]=w.alta/w.n
  d['lnarea_'+lab]=np.log(w.area)
 for tag in ['int','logD','strong','weak']:
  d[tag+'_delta']=d[tag+'_alta']-d[tag+'_profunda']
 p=qnp()['MTG'].NeuN
 vq=d.dens_gr/1.e6
 t=pd.DataFrame({'n':[len(vq)],'r':[vq.corr(p)],'mediana_error_pct':[100*(vq/p-1).abs().median()],'sin_cambio':[((vq-p).abs()<2.e-8).sum()]})
 if saveqc:
  save(t,'neu_fuentes');save(rows,'neu_calidad')
  print(t.to_string(index=False))
 cp=xdata('sea-ad_global_and_local_cps_050126.xlsx',1)
 z=pd.DataFrame(cp[1:],columns=cp[0])
 z=remap(z.loc[z['Brain Region']=='MTG'].set_index('Donor ID'))
 d['cps']=pd.to_numeric(z.CPS_Local,errors='coerce')
 return d
def get_d(source):
 h,z=abc(inputs(source))
 u=clin().join(stain()).join(h,how='inner')
 return u,z
if __name__=='__main__':
 d=stain(True)
 for name in ['ARN','ATAC','Multi','MERFISH']:
  v=inputs(name)
  h,z=abc(v)
  print(name,len(h),z.shape,h[['A','B','C','V']].sum(axis=0).to_dict())
