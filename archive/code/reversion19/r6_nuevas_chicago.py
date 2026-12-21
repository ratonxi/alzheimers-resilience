from r6_nuevas import *
B=D.parent/'datos16'
PRIMARY='cognition_gpath_corrected';SLOPE='cogng_random_slope'
def extract():
 a=tab('MIT_indice',B/'integrado');assert len(a)==1552 and a.duplicada.sum()==192
 s=a[a.archivo.str.contains(' SST | PVALB |L2-3 CBLN2')&~a.duplicada&~a.archivo.str.contains('Chandelier')]
 assert s.sha256.is_unique
 rows=[];coherence=[];names=set(terms().gen)|set(GENES)
 for v in s.itertuples():
  path=B/v.archivo
  assert digest(path)==v.sha256
  d=pd.read_csv(path,encoding='utf-8-sig',keep_default_na=False,na_values=['','NA','NaN'],usecols=lambda c:not c.startswith('Unnamed:'))
  assert d.cluster_id.nunique()==1 and d.coef.nunique()==1
  cl=d.cluster_id.iloc[0];var=v.variable;term=d.coef.iloc[0]
  typ='Sst' if ' SST 'in cl else 'Pvalb' if ' PVALB 'in cl else 'L23-IT'
  assert not d.gene.duplicated().any()
  if var=='cognition_gpath_corrected'and term in [SLOPE,'cogn_global_lv']:
   idx=(d.logCPM>=1)&d.p_val.notna()
   coherence.append(d.loc[idx,['gene','logFC']].assign(tipo=cl,term=term))
  r=d[d.gene.isin(names)].copy();r['variable']=var;r['clase']=typ;r['hash']=v.sha256;r['url']=v.url;r['publicado']=v.coleccion
  rows.append(r.rename(columns={'p_adj.glb':'q_original','p_adj.loc':'q_local','p_val':'p','gene':'gen','cluster_id':'subclase'}))
 h=pd.concat(coherence,ignore_index=True)
 v=h.pivot(index=['tipo','gene'],columns='term',values='logFC').dropna().reset_index()
 ro=[]
 for name,m in v.groupby('tipo'):
  ro.append(dict(subclase=name,n=len(m),rho=stats.spearmanr(m.cogn_global_lv,m.cogng_random_slope).statistic,iguales=(m.cogn_global_lv*m.cogng_random_slope>0).mean()))
 f=pd.concat(rows,ignore_index=True)
 print(len(s),len(f),flush=True)
 save(f,'r6_nuevas_chicago_detalle');save(ro,'r6_nuevas_chicago_signos')
 return f
def pconj(x,cl):
 n=1 if cl=='L23-IT'else 3
 assert x.subclase.nunique()==len(x)<=n
 v=x.dropna(subset=['logFC','p'])
 sign=np.sign(v.logFC.to_numpy())
 p_up=np.where(sign>0,v.p.to_numpy()*.5,1.-v.p.to_numpy()*.5)
 p_down=1.-p_up
 # La resta 1-p redondea las colas extremas. Calcular cada dirección expresamente.
 p_down=np.where(sign<0,v.p.to_numpy()*.5,1.-v.p.to_numpy()*.5)
 def side(a):
  if n==1:return float(a[0]) if len(a)else 1.
  return min(1.,2.*np.sort(a)[1]) if len(a)>=2 else 1.
 a=side(p_up);b=side(p_down)
 return dict(k=len(v),subtipos=n,p=min(1.,2*min(a,b)),p_mayor=a,p_menor=b,direccion=1 if a<b else -1 if a>b else 0,mediana=v.logFC.median(),minimo=v.logFC.min(),maximo=v.logFC.max(),acuerdo_mayor=int((v.logFC>0).sum()),acuerdo_menor=int((v.logFC<0).sum()),q_publicado_min=v.q_original.min(),q_local_min=v.q_local.min())
def test(f):
 s=terms()
 marker={(c,g) for c,g in zip(s.clase,s.gen) if c in ['Sst','Pvalb','L23-IT']}
 directions={(c,g):-int(np.sign(z))for c,g,z in zip(s.clase,s.gen,s.z)}
 assert len(marker)==68
 ls=sorted(marker|set(SEVEN)|{(c,g)for c in ['Sst','Pvalb','L23-IT']for g in ['SST','NRXN3','VGF','GAD1','GAD2','SLC32A1','NPTXR','NPPC','SYTL2','NRN1','SCG2','NRXN1','NOCT','MACROD1']})
 rows=[]
 for (v,w),d in f.groupby(['variable','coef']):
  for c,g in ls:
   x=d[(d.gen==g)&(d.clase==c)]
   o=pconj(x,c)
   k=(c,g)
   sig=directions.get(k, -1 if g=='NPPC' else 1 if k in SEVEN else 0)
   rows.append(dict(variable=v,coef=w,clase=c,gen=g,panel=k in marker,siete=k in SEVEN,hipotesis_trayectoria=sig,coincide=o['direccion']*sig>0,**o))
 a=pd.DataFrame(rows)
 for keys,b in a.groupby(['variable','coef']):
  ys=b[b.panel];idx=ys.index
  assert len(ys)==68
  a.loc[idx,'q102']=bh(np.r_[ys.p,np.ones(34)])[:68]
  a.loc[idx,'q68']=bh(ys.p)
  j=b[b.siete];assert len(j)==7
  a.loc[j.index,'holm7']=holm(j.p)
 a['q_global']=bh(a.p)
 z=a[(a.variable==PRIMARY)&(a.coef==SLOPE)]
 print(report(z[z.siete|z.q102.le(.05)],'clase gen k mediana minimo maximo p q102 holm7 coincide',7))
 print('n',len(z[z.panel]),int(z[z.panel].coincide.sum()),'mínima q',z.q102.min(),flush=True)
 save(a,'r6_nuevas_chicago')
def prot():
 d=tab('r6_syt_prot');rows=[]
 for k,mode in [('BA37','cel_sin'),('P2_3_alta','basico')]:
  s=d[d.area.eq(k)&d.modelo.eq(mode)&d.variable.eq('libre')]
  for cl,g in SEVEN:
   v=s[s.senal==g]
   assert len(v)<=1
   r=dict(clase_hipotesis=cl,proteina=g,serie=k,medida=int(len(v)>0))
   if v.empty:rows.append(dict(**r,p=1.));continue
   cols=['n','n1','cambio','cambio_li','cambio_ls','p','b','r','controles','gl']
   rows.append(dict(**r,**v.iloc[0][cols].to_dict()))
 a=pd.DataFrame(rows);assert len(a)==14
 a['holm14']=holm(a.p)
 print(report(a[a.medida.eq(1)],'serie proteina n cambio cambio_li cambio_ls p holm14',4))
 save(a,'r6_nuevas_chicago_prot')
if __name__=='__main__':
 f=extract()if 'cache'not in sys.argv else tab('r6_nuevas_chicago_detalle')
 test(f);prot()
