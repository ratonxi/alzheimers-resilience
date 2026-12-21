from patch_fondo import *
def main():
 t=dict(samples(readpatch()[0]))['revisada'];chan=readpatch()[1]
 _,grp=np.unique(t.Donor.to_numpy(),return_inverse=True)
 base=covars(t,'subtipo');Y=t[FEATURES].to_numpy()
 x,pan=generate(t,chan)
 repeats=25
 ref=read(R/'patch_repeticiones.tsv').query("modelo=='base_canales' and escala=='original' and referencia=='base'").set_index('variable').loc[FEATURES]
 expected=ref.media.to_numpy()
 B=np.stack([compute(base,Y,grp,it) for it in range(repeats)])
 def estimate(V):
  return (100*(1-np.stack([compute(np.c_[base,V],Y,grp,it) for it in range(repeats)])/B)).mean(axis=0)
 observed=estimate(t[chan].to_numpy())
 assert np.allclose(observed,expected)
 print('observado',observed,'n',len(pan),flush=True)
 start=time.time()
 pdir=PDIR/'parciales';pdir.mkdir(exist_ok=True)
 rs=[]
 for j,s in enumerate(pan):
  target=pdir/f'r{j:04d}.npy'
  if target.exists():score=np.load(target)
  else:
   score=estimate(x[:,s]);np.save(target,score)
  rs.append(score)
  if j%35==0:print(j,round(time.time()-start,1),flush=True)
 f=pd.DataFrame(rs,columns=FEATURES);save(f,'patch_fondo25')
 p=(1+(f.values>=observed).sum(axis=0))/(1+len(f));lo,mid,hi=np.quantile(rs,[.025,.5,.975],axis=0)
 a=pd.DataFrame({'variable':FEATURES,'mejora':observed,'fondo_lo':lo,'fondo_med':mid,'fondo_hi':hi,'p':p,'q':bh(p),'p2':np.r_[np.minimum(1,p[:2]*2),[np.nan]*4]})
 save(a,'patch_azar25');print(a.round(3).to_string(index=False))
if __name__=='__main__':main()
