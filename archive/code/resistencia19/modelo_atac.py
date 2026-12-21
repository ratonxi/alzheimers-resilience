from picos import *
def normalized(xx,depth):
 return np.sqrt(xx.astype('float32')*np.float32(1.e4)/np.maximum(depth.astype('float32')[:,None],100))
def predict():
 u=pd.read_parquet(DATA/'atac_deep.parquet')
 v=pd.read_parquet(DATA/'pares_orden.parquet')
 flds=u.fold.to_numpy();mult=u.multi.to_numpy()
 y=encode(u['sub']);rna_ref=np.full(len(y),-1)
 rna_ref[v.aidx[v.rok].to_numpy()]=encode(v.loc[v.rok,'rsub'])
 assert ((y>=0)&(rna_ref>=0)).sum()==137138
 assert (y[(y>=0)&(rna_ref>=0)]==rna_ref[(y>=0)&(rna_ref>=0)]).all()
 npk=u.leidos.to_numpy();pm=np.load(DATA/'atac_proy.npy',mmap_mode='r')
 N=len(y)
 prob=np.empty((N,NC),np.float32);pair=np.empty((N,2),np.int16)
 tsel=np.zeros(N,bool);table=[];thresholds=[];stress=[]
 widths=[np.arange(WIDTH),np.arange(WIDTH//2),np.arange(WIDTH//2,WIDTH)]
 for f in range(7):
  t0=time.time();rng=np.random.default_rng(10899+f)
  tr0=np.flatnonzero((flds==(f+2)%7)&(y>=0)&~mult)
  ca=np.flatnonzero((flds==(f+1)%7)&(y>=0)&~mult)
  te=np.flatnonzero(flds==f)
  assert len(set(u.iloc[te].id)&set(u.iloc[tr0].id))==0
  tr=sample(y,tr0[(npk[tr0]>=2500) & (pm[2,tr0].sum(axis=1)>0)],rng,cap=10000)
  a=normalized(pm[2,tr],npk[tr]);b=normalized(pm[1,ca],npk[ca]);c=normalized(pm[0,te],npk[te])
  assert np.min(np.sum(a,axis=1))>0
  hs=[];mask=[]
  # Mezclas artificiales como control de ambigüedad, sin considerarlas etiquetas de referencia para núcleos rechazados.
  fil=(y[te]>=0)&~mult[te]&(npk[te]>=5000)
  first=rng.choice(te[fil],10000);other=rng.choice(te[fil],10000)
  while (wrong:=(y[first]==y[other])).any():other[wrong]=rng.choice(te[fil],wrong.sum())
  fake=normalized(pm[0,first].astype(float)+pm[0,other],npk[first]+npk[other]);vistas=[]
  for j,cc in enumerate(widths):
   x=a[:,cc];mu=x.mean(0);sd=x.std(0)+.075
   net=NN(len(cc),3951+f+10*j,72).train((x-mu)/sd,y[tr],epochs=14 if not j else 10)
   score=lambda vals:net.logits((vals[:,cc]-mu)/sd)
   z=score(b)
   pick=rng.choice(len(ca),min(len(ca),46000),replace=False)
   cal=calibrate(z[pick],y[ca[pick]])
   test=apply(score(c),cal)
   vistas.append(apply(score(fake),cal))
   if j==0:
    th,nn,prc=selective(apply(z,cal),y[ca])
    thresholds.extend([(f,k,th[i],nn[i],prc[i],cal[0]) for i,k in enumerate(CLASSES)])
    prob[te]=test;pred=test.argmax(axis=1)
    tsel[te]=test.max(axis=1)>=th[pred]
   else:pair[te,j-1]=test.argmax(1)
   np.savez(DATA/f'modelo_atac_{f}_{j}.npz',mu=mu,sd=sd,W=net.theta[0],b=net.theta[1],U=net.theta[2],d=net.theta[3],cal=cal,th=th)
  vote=(pair[te]==pred[:,None]).all(1);actual=tsel[te]&vote&(prob[te].max(axis=1)>=.90)&(npk[te]>=2500)
  st=np.argmax(vistas[0],axis=1);ok=(st==vistas[1].argmax(1))&(st==vistas[2].argmax(1))&(vistas[0].max(axis=1)>=np.maximum(th[st],.9))
  hard=((y[first]<len(INH))&(y[other]<len(INH)))|((y[first]>=len(INH))&(y[first]<18)&(y[other]>=len(INH))&(y[other]<18))|((y[first]>=18)&(y[other]>=18))
  for kk,sel in [('todos',np.ones(len(st),bool)),('misma_clase',hard),('distinta_clase',~hard),('sin_Sst',(y[first]!=0)&(y[other]!=0))]:
   stress.append((f,kk,sel.sum(),ok[sel].sum(),(ok[sel]&(st[sel]==0)).sum(),((st[sel]!=y[first][sel])&(st[sel]!=y[other][sel])&ok[sel]).sum()))
  q=rna_ref[te]>=0
  print(f,len(tr),len(ca),len(te),int(time.time()-t0),'RNA',np.mean(pred[q]==rna_ref[te][q]),'retenido',np.mean(actual[q]),np.mean(pred[q&actual]==rna_ref[te][q&actual]),flush=True)
 save(pd.DataFrame(thresholds,columns=['test','tipo','umbral','n_cal','vpp_cal','escala']),'umbrales_ATAC')
 save(pd.DataFrame(stress,columns=['test','mezcla','n','aceptadas','asignadas_Sst','tercera_identidad']),'dobletes_atac')
 pred=prob.argmax(axis=1)
 valid=tsel&(pair==pred[:,None]).all(axis=1)&(npk>=2500)&(prob.max(axis=1)>=.90)
 np.save(DATA/'p_atac.npy',prob)
 df=pd.DataFrame({'identidad':pred,'prob':prob.max(axis=1),'pSst':prob[:,0],'acepta':valid,'calibrado':tsel,'par':pair[:,0],'impar':pair[:,1]})
 df.to_parquet(DATA/'pred_atac.parquet',index=False)
 evaluate('ATAC',y,prob,{'soloATAC':(y>=0)&~mult,'multi':(y>=0)&mult,'multi_sin_ARN':(y>=0)&mult&(rna_ref<0)},valid)
 evaluate('ATAC_vs_ARN',rna_ref,prob,{'ARN_valido':rna_ref>=0,'ambos':(rna_ref>=0)&(y>=0),'sin_ATAC':(rna_ref>=0)&(y<0)},valid)
 print('OK')
if __name__=='__main__':predict()
