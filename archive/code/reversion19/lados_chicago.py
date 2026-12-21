from pruebas_motores import *
CHTR=['DLG4_SYP','SNAP25_CD47','GATM_REFER']
GENES=['DLG4','SYP','SNAP25','CD47','GATM','NCAM1','SLC6A8','GAMT','VAMP2','PARK7','CASP3','MAPT','SYN1','SYN2','NRN1','SV2A','NPTX2','SYNGR3','STXBP1','SYT1','GPHN','HOMER1','SHANK3','SYT2']
def unlog(vals,meta,raw):
 g=meta.GeneName
 v=pd.DataFrame(raw,columns=g)
 v=v.loc[:,g.isin(GENES).values].T.groupby(level=0).mean().T
 assert v.notna().all().all()
 return v
def cont(d):
 out=d[[k for k in GENES if k in d]].copy()
 out['REFER']=out[[k for k in SY6 if k not in ['SYP','SNAP25'] and k in d]].mean(1)
 for key in CHTR+['GATM_SNAP25','DLG4_REFER','SYP_REFER','CD47_REFER','SNAP25_REFER','GATM_SYP','SNAP25_NCAM1','CD47_NCAM1','SYNGR3_SYP','PARK7_REFER','GAMT_REFER','SLC6A8_REFER','NRN1_REFER','VAMP2_REFER','NPTX2_REFER','MAPT_REFER']:
  left,right=key.split('_')
  if left in out and right in out:out[key]=out[left]-out[right]
 return out
def go():
 rr=[];counts=[];diag=[]
 for num in [3,5]:
  d,vals,bb,ww,meta,raw=chicago(num)
  for g in GENES:
   counts.append(dict(panel=num,y=g,n=(meta.GeneName==g).sum()))
  for tag,u in [('abundancia',unlog(vals,meta,raw)),('tipificado',vals)]:
   sig=cont(u)
   g=d.copy()
   for k in sig:g[k]=sig[k]
   for sample,d0 in [('alta',g[g.alta].copy()),('todos',g)]:
    basic=adjust(d0,bb)
    for y,adj in [('cog',basic),('cog',basic+COPS),('cog',basic+['sinapsis']),('mmse',basic)]:
     when=['basico','lesiones','sinapsis','mmse'][0 if adj==basic and y=='cog' else 1 if adj==basic+COPS else 2 if y=='cog' else 3]
     for x in sig:
      if x not in CHTR and (adj!=basic or sample=='todos' or y!='cog'):continue
      f,cc,n0=clean_design(d0,x,y,adj)
      r=regress(f,x,y,cc)
      rr.append(dict(panel=num,escala=tag,muestra=sample,modelo=when,senal=x,y=y,n0=n0,**r))
   if tag=='abundancia':
    for k in sig:
     for gr in g.grupo.unique():
      valsk=g.loc[g.grupo==gr,k]
      diag.append(dict(panel=num,senal=k,grupo=gr,n=len(valsk),media_centrada=valsk.mean()-g[k].mean(),sd=valsk.std()))
 t=pd.DataFrame(rr)
 pri=t.query("panel==3 and escala=='abundancia' and muestra=='alta' and modelo=='basico' and senal in @CHTR").copy()
 if len(pri):
  pri['holm']=holm(np.r_[pri.p,np.ones(3-len(pri))])[:len(pri)]
  save(pri,'lados_chicago_principal')
  print(report(pri,'senal n r b li ls p holm mejora'))
 save(t,'lados_chicago');save(counts,'lados_cobertura');save(diag,'lados_contrastes')
 ext=tab('trayectoria_externa',A/'res');sel=ext[ext.gen.isin(GENES)].copy()
 sel=sel[[k for k in sel if k.startswith(('gen','unico','ajuste','beta_','p_','q_','iso'))]]
 save(sel,'lados_externa')
 print([r['y'] for r in counts if r['panel']==3 and not r['n']])
if __name__=='__main__':go()
