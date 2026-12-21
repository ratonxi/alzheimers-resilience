from analisis import *
def result(name):return pd.read_csv(out/(name+'.csv'),encoding='utf-8-sig',decimal=',',sep=';')
def control():
 p=result('principales');points=result('puntos')
 assert p.n.tolist()==[21,36,36,36,35] and p.holm.min()>.05 and p.holm_perm.min()>.05
 for r in p.itertuples():
  d=points[points.test==r.test]
  assert d.id.nunique()==r.n
  assert abs(d.x_aj.corr(d.y_aj)-r.r)<1e-8
  assert abs(100*(1-((d.y-d.pred1)**2).sum()/((d.y-d.pred0)**2).sum())-r.ahorro)<1e-6
 a=read('eeg');s=np.load(data/'alfa.npz')
 assert np.array_equal(a.id,s['id']) and (a.loc[a.Group=='C','MMSE']==30).all()
 ix=lambda z:[s['electrodos'].tolist().index(c) for c in z.split()]
 for var,channels in [('fp','F3 F4 Fz'),('tp','T3 T4 T5 T6')]:
  m=s['wpli2'][:,ix(channels)][:,:,ix('P3 P4 Pz')].mean(axis=(1,2))
  assert np.allclose(m,a[var],equal_nan=True)
 assert a[a.Group=='A'].neta.gt(0).sum()==34
 pairs=result('parejas');sel=pairs[pairs.dif_11<=5]
 assert len(pairs)==11 and len(sel)==5 and (sel.dif_70>10).sum()==2
 assert len(sel[sel.mismo_sexo==1].dropna(subset=['ab_t0','pt_t0','ab_t1','pt_t1']))==1
 true=read('lothian')
 assert np.allclose((true.mht1+true.mht3)/2,true.mht70)
 assert true.mht11.notna().sum()==21 and true.loc[true.mht11.notna(),'dem'].sum()==4
 h=result('hipocampo');p=result('paneles')
 assert h[h.banco=='sinai'].n.eq(55).all() and read('m_hip').id_mtg.notna().sum()==44
 assert np.allclose(h.r[:2],p[p.cohorte=='kentucky'].r)
 assert (p.holm<.05).sum()==2
 assert read('proteinas').protein_id.nunique()==3306
 cor=result('concordancia')
 assert (cor.n==2968).all() and cor.arn_sig[0]==92 and cor.prot_q05[0]==0
 print('Controles internos superados.')
if __name__=='__main__':control()
