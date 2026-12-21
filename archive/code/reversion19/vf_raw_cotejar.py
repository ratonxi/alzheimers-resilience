from vf_msf_raw import *
import opentfraw,time
def table(root,f,src):
 p=root/'raw'/f
 assert hashlib.sha1(p.read_bytes()).hexdigest()==names(src)[f]
 cache=root/'resumen_raw';cache.mkdir(parents=True,exist_ok=True)
 target=cache/(p.stem+'.parquet')
 if target.exists():return pd.read_parquet(target)
 h=opentfraw.RawFile(str(p))
 t=pd.DataFrame(h.scan_table())
 assert t.scan_number.is_unique and t.scan_number.is_monotonic_increasing
 d=t.loc[t.ms_level.eq(2),['scan_number','charge','isolation_target_mz','precursor_mz','retention_time','ion_injection_time_ms']].reset_index(drop=True)
 tmp=target.with_suffix('.tmp');d.to_parquet(tmp,index=False);tmp.replace(target)
 return d
def reporters(h,scan,c):
 s=h.scan(int(scan));assert s['ms_level']==2
 x=np.asarray(s['mz']);z=np.asarray(s['intensity'])
 if len(x)==0:return np.zeros(18),np.full(18,np.nan)
 j=np.searchsorted(x,c);lo=np.maximum(0,j-1);hi=np.minimum(len(x)-1,j)
 ix=np.where(abs(x[lo]-c)<abs(x[hi]-c),lo,hi)
 ppm=1e6*abs(x[ix]/c-1)
 return np.where(ppm<=10,z[ix],0),ppm
def readh(root,p,src,k):
 d=root/f'msf{k}'
 s=pd.read_parquet(d/'psm.parquet')
 s=s[s.PercolatorqValue.le(.01)&s.Rank.eq(1)&s.PercentIsolationInterference.lt(50)&s.fila.ge(0)]
 a=pd.read_parquet(d/'espectros.parquet').reset_index(names='spec')
 v=s.merge(a,on=['corrida','FirstScan'],validate='m:1',suffixes=['','_q'])
 v=v[v.Charge.eq(v.Charge_q)&(v.MassOverCharge_q-v.MassOverCharge).abs().le(.0001)&v.SpectrumFileId.eq(v.SpectrumFileID)]
 v=v[~v.spec.duplicated(keep=False)]
 mask=v.corrida.eq(p)
 v=v[mask].sort_values('FirstScan')
 assert len(v)>0
 dest=root/'resumen_raw'/(p+'_alturas.npz')
 if not dest.exists():
  h=opentfraw.RawFile(str(root/'raw'/(p+'.raw')))
  c=pd.read_csv(d/'masas.tsv',sep='\t').masa_mediana.values
  y=np.array([reporters(h,i,c)[0]for i in v.FirstScan])
  tmp=dest.with_suffix('.tmp.npz')
  np.savez_compressed(tmp,canales=y,idx=v.spec.values);tmp.replace(dest)
 with np.load(dest,allow_pickle=False)as h:
  assert np.array_equal(h['idx'],v.spec.values)
  hh=h['canales']
 h0=np.load(d/'altura.npy',mmap_mode='r')[v.spec]
 isp=h0>0;q=hh>0;eq=np.isclose(h0,hh,rtol=1e-5,atol=1e-7)
 return dict(lote=k,archivo=p,espectros=len(v),msf_pos=isp.sum(),raw_pos=q.sum(),ambos=(isp&q).sum(),msf_y_raw_iguales=(isp&q&eq).sum(),msf_sin_raw=(isp&~q).sum(),raw_de_cero=(q&(h0==0)).sum(),raw_de_nulos=(q&np.isnan(h0)).sum(),completos_msf=isp.all(axis=1).sum(),completos_raw=q.all(axis=1).sum(),completos_iguales=(isp&q&eq).all(axis=1).sum())
def run(root,src,out):
 d=pd.read_csv(src/'PXD037367_40-225_Labelplan.txt',sep='\t')
 el=d[['NR','Fraction','File Name_run1']].drop_duplicates()
 assert len(el)==36
 ms={};his=[];rr=[];signatures=[]
 for k in range(1,7):
  a=pd.read_parquet(root/f'msf{k}/espectros.parquet')
  for name,x in a.groupby('corrida'):
   assert x.FirstScan.is_unique
   ms[name]=x.set_index('FirstScan').RetentionTime.sort_index()
  tag='TMT'+str(k).zfill(2);info=sorted(el[el.NR.eq(tag)]['File Name_run1'])
  for (p,s),w in zip(sorted(a.groupby('corrida'),key=lambda a:a[0]),info,strict=True):
   now=time.monotonic();q=table(root,w+'.raw',src)
   r=q.set_index('scan_number').retention_time
   rr.append((w,r))
   v=s.merge(q,left_on='FirstScan',right_on='scan_number',validate='one_to_one')
   timeok=abs(v.RetentionTime-v.retention_time)<=.001
   mass=1e6*abs(v.MassOverCharge/v.precursor_mz-1)<=10
   z=v.Charge.eq(v.charge)
   precision=abs(v.RetentionTime-v.retention_time)<1.e-7
   signatures.append(dict(lote=k,archivo_published=p,archivo_raw=w,n_msf=len(s),n_raw=len(q),barrido_ms2=len(v),tiempo=timeok.sum(),tiempo_extremo=precision.sum(),carga=z.sum(),mz=mass.sum(),todos=(z&timeok&mass).sum()))
   print(p,w,len(s),len(q),timeok.sum(),(z&timeok&mass).sum(),round(time.monotonic()-now,1),flush=True)
   if p==w:
    assert timeok.sum()==len(s)==len(q)
    his.append(readh(root,p,src,k))
 rows=[]
 for w,r in rr:
  for p,s in ms.items():
   t=r.reindex(s.index)
   n=(abs(t-s)<=.001).sum()
   rows.append(dict(archivo_raw=w,archivo_msf=p,n_msf=len(s),n_raw=len(r),coinciden=n,porcentaje=100*n/len(s)))
 assert len(rows)==36**2
 for tab,values in [('cruces',rows),('alturas',his),('datos',signatures)]:
  pd.DataFrame(values).to_csv(out/('vf_raw_'+tab+'.tsv'),sep='\t',index=False)
if __name__=='__main__':
 from origenes import C,F,R
 run(C/'msf_21323',F,R)
