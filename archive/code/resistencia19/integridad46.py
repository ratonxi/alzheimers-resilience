from extra_l4 import *
with h5py.File(dst if dst.exists() else Remote(),'r') as h:
 for k in ['counts','spliced','unspliced']:
  g=h['layers'][k]
  data=g['data'][:155000]
  print(k,'no enteros',np.mean(data!=np.round(data)),np.min(data),np.max(data),g['data'].chunks)
  ptr=g['indptr'][:6]
  print('primeras',np.add.reduceat(data[:ptr[5]],ptr[:5]),pd.read_parquet(root/'meta.parquet').total.to_numpy()[:5])
  if k=='counts':print('orden',g['indices'][:10])
