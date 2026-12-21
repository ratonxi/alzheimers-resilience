from noct_sea_extrae import *
DIRE=['NOCT','MACROD1']
GLUT=['sintesis','GSR','SLC25A39']
MODS=[k for k in DG if k not in ['otras','estrategia'] and len(DG[k])>1]
FOCUS=['NOCT','NOCT_mito','MACROD1','MACROD1_mito','NOCT_MACROD1','NADK2','NOCT_NADK2','sintesis','GSR','SLC25A39','GPX4','GCLC','GCLM','GSS','SLC25A40','AFG3L2','SLC1A1','SLC7A11','NRN1','VGF','NADPH_mt','defensa_mt','mtFAS','liposintesis','lipoyl','pre','post']
def makepanel(z,mito,local=False):
 # z: genes in columns, log2 transformed. Orthogonal control panels exclude all genes reported by name.
 mt=sorted(set(mito)&set(z)-set(NAMES))
 b=[k for k in NAMES if k in z]
 out={k:z[k] for k in b}
 desc=[]
 for nm in MODS:
  k=DG[nm];inc=sorted(set(k)&set(z))
  desc.append(dict(modulo=nm,genes=len(k),presentes=len(inc),incluidos=' '.join(inc),ausentes=' '.join(sorted(set(k)-set(inc)))))
  if len(inc)==len(k):out[nm]=z[inc].mean(axis=1,skipna=False)
  elif len(inc)*2>=len(k) and len(inc)>=2:out[nm+'_incompleto']=z[inc].mean(axis=1,skipna=False)
 if len(mt)>=35:out['mito']=z[mt].mean(axis=1,skipna=False)
 for a in ['NOCT','MACROD1','NADK2','SLC25A39','SLC25A40','AFG3L2','pre','post','sintesis','GSR']+MODS:
  if a not in out:continue
  if 'mito' in out:out[a+'_mito']=out[a]-out['mito']
  if a!='NOCT' and 'NOCT' in out:out['NOCT_'+a]=out['NOCT']-out[a]
 if 'MACROD1' in out and 'NOCT' in out:out['NOCT_MACROD1_avg']=(out['NOCT']+out['MACROD1'])/2
 if 'SLC25A39' in out and 'AFG3L2' in out:out['SLC25A39_AFG3L2']=out['SLC25A39']-out['AFG3L2']
 return pd.DataFrame(out),desc+[dict(modulo='mito',genes=len(mito),presentes=len(mt))]
def adjust(df,sel,label,n):
 assert 0<sel.sum()<=n,(label,len(df),int(sel.sum()),n)
 for col in ['p','p_rangos','p_rango','p_perm']:
  if col not in df:continue
  vals=df.loc[sel,col].fillna(1).to_numpy(float)
  df.loc[sel,label+'_'+col]=holm(np.r_[vals,np.ones(n-sel.sum())])[:len(vals)]
def check_formula(r):
 x=r.set_index('senal').b
 for a,b,k in [('NOCT','MACROD1','NOCT_MACROD1'),('NOCT','mito','NOCT_mito'),('NOCT','NADK2','NOCT_NADK2'),('SLC25A39','AFG3L2','SLC25A39_AFG3L2')]:
  if set([a,b,k])<=set(x.index):assert abs(x[k]-(x[a]-x[b]))<1e-8
 if set(['GSS','GCLC','GCLM','sintesis'])<=set(x.index):
  assert abs(x.sintesis-x[['GSS','GCLC','GCLM']].mean())<1.e-8
