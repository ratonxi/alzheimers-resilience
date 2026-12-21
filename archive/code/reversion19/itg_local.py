from itg_datos import *
KEYS_ITG=['R_flip','lib_flip']
OLI_MARK=['MOG','PLP1','CLDN11','CNP','MOBP','MBP']
def scale_itg():
 v=sheetitg(2);out=[]
 for block,j in zip(['MCI','AD','MCIc','ADc'],[4,11,18,25]):
  filter0=v.iloc[:,j+6].eq('+')
  hit=v.iloc[:,j+5].eq('+')
  t=pd.to_numeric(v.iloc[:,j+3],errors='coerce').abs()
  for k,log in [('log2',np.log2),('ln',np.log),('log10',np.log10)]:
   pred=filter0&t.gt(log(1.5))
   out.append(dict(contraste=block,escala=k,n=len(v),reales=hit.sum(),calculadas=pred.sum(),discordancia=(pred!=hit).sum(),
             max_no=t[filter0&~hit].max(),min_si=t[hit].min()))
 return pd.DataFrame(out)
def signals_itg():
 d,a,b,ann,_=inputs()
 x=pd.concat([a[d.alta],b],ignore_index=True)
 v,des=select_fields(x,ann.gen,ann.uniprot)
 z,cv=composite(v)
 assert 'liberacion' in z and 'flip' in z and 'PRE' in z
 full,lab=reduce_proteins(x,ann.gen,ann.uniprot)
 for name in ['APP','MAPT','APOE','VGF','LAMP1','C3','GFAP','HDLBP','ATG9A','NPTX1','PLD3','OLFM3','CPE','SYP','RAB5A','SCG5','CHGA','SHISA7','NCAM1','NEFL','NEFM','BIN1','SNCA','RIMS1','GABRA1','AMPH']:
  if name in full and name not in z:z[name]=full[name]
 for ref in ['MAPT','APP']:
  col=ann.index[ann.uniprot.eq('P10636' if ref=='MAPT' else 'P05067')]
  assert len(col)==1
  z[ref]=x[col[0]]
 for name,gg in [('mielina',OLI_MARK),('Oli',ann.gen[ann.celula=='Oli'].tolist()),('neu',ann.gen[ann.celula.isin(['Neuron','Ex','In'])].tolist()),
        ('neurofil',['NEFL','NEFM','NEFH','TUBB3','INA']),('traza',['PLD3','ATG9A','LAMP1']),('matriz',['MDK','SMOC1','COL25A1','APCS','CLU'])]:
  g=sorted(set(gg)&set(full)-set(['TMEM30A','ATP8A1','RPH3A','SEPT5','STX1A','DOC2B']))
  assert len(g)>=2,(name,len(g))
  cv.append(dict(panel=name,n_total=len(set(gg)),n_disponibles=len(g),incluidos=','.join(g),completo=1))
  z[name]=full[g].mean(axis=1)
 z['calidad']=x.notna().mean(axis=1)
 z['mediana']=x.median(axis=1)
 z['lib_flip']=z.liberacion-z.flip
 z['F1']=z.TMEM30A-z.PRE;z['F2']=z.ATP8A1-z.PRE
 z['lib_PRE']=z.liberacion-z.PRE
 comp=['TMEM30A','ATP8A1','flip','liberacion','RPH3A','SEPT5','STX1A','PLD3','VGF','ATG9A','PRE','traza']
 values={name+'__'+g:z[name]-z[g] for name in comp for g in ['AMPA','VES','POST','TIS','mielina','Oli','neu','neurofil','mediana','PRE','traza'] if g in z and name in z and name!=g}
 z=pd.concat([z,pd.DataFrame(values)],axis=1)
 z,pcs,ps=add_scores(z,full,'ITG')
 return d,z,des,cv,pcs,ps
def split(d,v):
 delta=v.iloc[:d.alta.sum()].copy().set_axis(d.index[d.alta])
 bg=v.iloc[d.alta.sum():].copy().set_axis(d.index)
 return delta,bg,delta-bg.loc[delta.index]
def center(x):
 f=x.dropna().to_numpy(dtype=float)
 n=len(f);m=f.mean();se=f.std(ddof=1)/np.sqrt(n)
 if n<4 or se<1.e-10:return None
 h=stats.t.ppf(.975,n-1)*se
 p=stats.t.sf(abs(m/se),n-1)*2
 psgn=stats.binomtest((f>0).sum(),(f!=0).sum()).pvalue
 alt=(n*m-f)/(n-1)
 return dict(n=n,b=m,se=se,li=m-h,ls=m+h,p=p,mediana=np.median(f),mas=(f>0).sum(),menos=(f<0).sum(),
             p_signos=psgn,omite_min=alt.min(),omite_max=alt.max(),mismo_signo=np.sum(alt*m>0))
def comparisons(d,v):
 a,b,h=split(d,v)
 rows=[]
 for col in h:
  if col.startswith(('alto_','bajo_','R_alto','R_bajo','R_NR','seis')):continue
  for group in ['MCI','AD','ambas']:
   z=h[col] if group=='ambas' else h.loc[d.loc[h.index,'dx'].eq(group),col]
   r=center(z)
   if r:rows.append(dict(senal=col,contraste=group,**r,**scale(r,np.log(2))))
  s=d.loc[h.index].assign(local=h[col])
  if s.local.std()>1.e-9:
   r=regress(s,'dem','local')
   rows.append(dict(senal=col,contraste='AD-MCI',**r,**scale(r,np.log(2))))
 y=pd.DataFrame(rows)
 u=y[y.senal.isin(KEYS_ITG)&y.contraste.ne('ambas')].copy()
 assert len(u)==6
 u['holm']=holm(u.p)
 return y,u
def main():
 t=scale_itg();save(t,'itg_escala');print(report(t,'contraste escala reales calculadas discordancia min_si max_no',4))
 d,v,labels,sets,pcs,ps=signals_itg()
 print('campos',len(v.columns),flush=True)
 a,p=comparisons(d,v)
 for name,x in [('elige',labels),('panel',sets),('cobertura',pcs),('pesos',ps),('principal',p),('local',a)]:save(x,'itg_'+name)
 v.to_parquet(C/'itg_senales.parquet')
 print(report(p,'senal contraste n cambio cambio_li cambio_ls p holm p_signos mas',6))
 print(a[a.senal.isin(['flip','TMEM30A','ATP8A1','razon_flip','liberacion','PRE','PLD3','ATG9A','R_flip','lib_flip','traza','mielina','neu','directo','fondo','VGF','RPH3A','SEPT5','STX1A'])].pivot(index='senal',columns='contraste',values='cambio').round(2).to_string())
if __name__=='__main__':main()
