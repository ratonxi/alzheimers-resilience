from base import *
PANEL_K=['BA2021','BA17']
COG=['LBC_g_w'+str(i) for i in range(1,5)]
def human():
 t=pd.read_csv(next(C.glob('d198*All_data.csv')),encoding='latin-1',low_memory=False)
 t=t[t.Region.ne('EC')].copy()
 assert t.Case_BBN.notna().all()
 t['id']=t.Case_BBN
 ts=t.groupby('id')
 assert len(ts)==47 and (ts.Cohort.nunique()==1).all()
 cs=ts.first()
 assert (ts[COG+['Sex','LBC_age_adjusted_mht1947','Braak_Stage','LBC_age_adjusted_mht_mean_w1_w3']].nunique().to_numpy()<=1).all()
 a=cs[['Cohort','Sex','Braak_Stage','Thal_Amyloid_Phase','Age_Years','PMI_Hours','Brain_pH']].copy()
 a['sexo']=a.Sex.eq('F')*1.
 a['infancia']=cs.LBC_age_adjusted_mht1947
 a['MHT']=cs.LBC_age_adjusted_mht_mean_w1_w3
 a['inicial']=cs.LBC_g_w1
 a['pendiente']=cs[COG].to_numpy(float)@np.array([-.3,-.1,.1,.3])
 a['gfinal']=cs.LBC_Last_g
 a['mht70']=cs.LBC_age_adjusted_mht_w1
 a['mht76']=cs.LBC_age_adjusted_mht_w3
 a['mht79']=cs.LBC_age_adjusted_mht_w4
 a['mhtcambio']=a.mht76-a.mht70
 a['braakt']=pd.to_numeric(cs.Braak_Stage,errors='coerce')
 a['intervalo']=pd.to_numeric(cs.Time_Y_Last_MHT_score_to_PM,errors='coerce')
 a['gintermedia']=cs.LBC_g_w3-cs.LBC_g_w1
 a['mtl']=cs.LBC_mht_banding.map({'Better':1.,'Worse':0.})
 a['AD']=(a.Cohort=='AD').astype(float)
 return t,a
def report_raw(t):
 tbl=t.assign(util=t.Syph_Density.notna()&t.PSD95_Density.notna())
 s=tbl.groupby(['Cohort','Region']).agg(n=('id','nunique'),registros=('id','size'),tomas=('util','sum')).reset_index()
 s=s.merge(tbl[tbl.util].groupby(['Cohort','Region']).id.nunique().rename('donantes').reset_index(),how='left').fillna(0)
 save(s,'king_cobertura')
def atlog(t):
 q=t[t.Region.isin(PANEL_K)&t.Syph_Density.notna()&t.PSD95_Density.notna()].copy()
 for name,col in [('A','Syph_Density'),('B','PSD95_Density'),('fA','Percent_Coloc_PSDSyph'),('fB','Percent_Coloc_SyphPSD'),('pa','SyphPSD_PairedDensity'),('pb','PSDSyph_PairedDensity')]:
  q[name]=pd.to_numeric(q[col],errors='coerce')/(100 if name.startswith('f') else 1.e9)
 for a in ('A','B'):
  f=q['f'+a]
  q['error'+a]=abs(q['p'+a.lower()]/q[a]-f)
  q['err_inv'+a]=abs(q['p'+a.lower()]/q[a]-q['f'+('A' if a=='B' else 'B')])
 m=q[['A','B','fA','fB','pa','pb']].gt(0).all(axis=1)&(q[['fA','fB']]<1).all(axis=1)
 q['valida']=m
 q['compatible']=m&q.errorA.lt(.01)&q.errorB.lt(.01)
 q['logA']=np.log(q.A.where(m));q['logB']=np.log(q.B.where(m))
 q['D']=(q.logA+q.logB)/2
 q['F']=np.log(q.fA.where(m)*q.fB.where(m))/2
 q['K']=q.F-q.D
 q['Ksat']=.5*np.log(np.log1p(-q.fA.where(m))*np.log1p(-q.fB.where(m)))-q.D
 q['P']=.5*np.log(q.pa.where(m)*q.pb.where(m))
 q['Karchivo']=q.P-2*q.D
 q['asym']=q.logB-q.logA
 q['Pcalc']=q.F+q.D
 q['Ks']=np.log(q.fA.where(m))-q.logB
 q['Kp']=np.log(q.fB.where(m))-q.logA
 q['grosor']=pd.to_numeric(q.Cortical_Thickness,errors='coerce')
 q['anti']=q.PSD95_Antibody.astype('category').cat.codes
 q['operador']=q.AT_Experimenter.astype('category').cat.codes
 return q
def check(t):
 q=atlog(t)
 r=[]
 for g,h in q.groupby(['Cohort','Region']):
  r.append(dict(grupo=g[0],zona=g[1],tomas=len(h),n=h.id.nunique(),validas=h.valida.sum(),estrictas=h.compatible.sum(),
    error_A=h.errorA.median(),error_B=h.errorB.median(),invertido_A=h.err_invA.median(),invertido_B=h.err_invB.median(),
    maxA=h.errorA.max(),maxB=h.errorB.max(),fA=h.fA.median(),fB=h.fB.median()))
 save(r,'king_calidad')
 o=[]
 for channel in ['Tau','AB']:
  for label,lado,X in [('Pre','A','Syph'),('Post','B','PSD')]:
   for a,b,tag in [(channel,X,'diccionario'),(X,channel,'inversa')]:
    names=['Percent_Coloc_'+a+b,'Percent_'+label+'Paired_'+channel,'f'+lado]
    s=q[names].apply(pd.to_numeric,errors='coerce').dropna()
    al,p,f=s.to_numpy().T
    pos=p*f;diff=al-pos
    npos=al>0
    impossible=(diff<-.00105)|(diff>100*(1-f)+.00105)
    o.append(dict(marca=channel,lado=label,orden=tag,total=len(s),ambas=(npos&(p>0)).sum(),variante=(npos|(p>0)).sum(),imposibles=impossible.sum(),sin_total=((al==0)&(pos>.00105)).sum(),
     error_max=max(-diff.min(),(diff-100*(1-f)).max()),exceso_01=np.sum(diff<-.01),exceso_10=np.sum(diff<-.10)))
 save(o,'king_logica')
 print(report(pd.DataFrame(r),'grupo zona tomas n validas estrictas error_A error_B maxA maxB'))
 print(report(pd.DataFrame(o),'marca lado orden total variante imposibles sin_total error_max exceso_01 exceso_10'))
 if len(q):
  print('Confusión técnica')
  print(pd.crosstab(q[q.Cohort=='LBC'].operador,q[q.Cohort=='LBC'].anti))
if __name__=='__main__':
 t,c=human();report_raw(t);check(t)
