from diez_bajar import *
from estadistica import *
from identidad import rare
def neuro():
 q={}
 fields=['percent AT8 positive area','percent 6e10 positive area']
 z=pd.concat([pd.read_csv(x) for x in (B/'sea/patologia').glob('*.csv')])
 t=z[z['analysis region']=='Grey matter'].copy()
 t=t[t['brain region'].isin(T)]
 t['id']=t['Donor ID'].map(pd.Series(P.index,index=P['Donor ID']))
 assert t.id.notna().all() and not t.duplicated(['brain region','id']).any()
 t=t.rename(columns={'brain region':'region',fields[0]:'tau',fields[1]:'ab'})
 q=t[['region','id','tau','ab']].copy()
 for reg in ['HIP','MTG','DFC','STG']:
  f=q[q.region.eq(reg)].set_index('id')
  for k in ['tau','ab']:
   target=P.loc[f.index,k+'_'+reg]
   if not np.allclose(target,f[k],equal_nan=True,rtol=1.e-5):print('mismatch',reg,k,(target-f[k]).abs().describe().round(5).to_dict(),flush=True)
   assert np.allclose(target,f[k],equal_nan=True,rtol=1.e-5)
 return q
def path(code):return DATA/files['Sst_'+code]
def headers(code):
 with h5py.File(path(code)) as h:
  for k in ['X','layers','obs','var']:
   print(k,list(h[k].keys())[:120],h[k].attrs.get('shape'))
  if 'layers' in h:print(list(h['layers']))
  for key in ['Subclass','Supertype','class','Brain Region','method']:
   if key in h['obs']:print(key,pd.Series(readcol(h['obs'],key)).value_counts().to_dict())
  for k in ['X']+['layers/'+z for z in h['layers'].keys()]:
   s=h[k];print(k,s.attrs.get('encoding-type'),s.attrs.get('shape'),s['data'][:6])
  print('var',h['var'].attrs.get('_index'),h['var'][h['var'].attrs.get('_index')].asstr()[:6])
def countn():
 z=L[L.Class.str.startswith('Neuronal:',na=False)]
 a=z.groupby(['Brain Region','method','id'],observed=True).n.sum().to_frame('tot')
 a['nsst']=z[z.Subclass.eq('Sst')].groupby(['Brain Region','method','id'],observed=True).n.sum()
 a=a.reset_index().rename(columns={'Brain Region':'region'})
 return a
if __name__=='__main__':
 print(neuro().groupby('region').count())
 for key in sys.argv[1:]:headers(key)
