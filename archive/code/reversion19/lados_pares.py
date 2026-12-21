from lados_interno import *
from king_datos import human,atlog
def summaries():
 x,_=rawdata();v,q=ados();t,c=human();a=atlog(t)
 u=pd.read_csv(next(C.glob('d62*Fig1-2-data.csv')))
 a=a[a.Cohort.isin(['AD','LBC'])&a.Region.eq('BA2021')&a.valida].copy()
 a['dx']=a.Cohort.eq('AD')*1.
 a['edad']=a.Age_Years
 a['mujer']=a.Sex.eq('F')*1.
 a['PMI']=a.PMI_Hours
 a['Dpre']=a.logA;a['Dpost']=a.logB;a['B']=a.asym
 x['Dpre']=np.log(x.dpre);x['Dpost']=np.log(x.dpost);x['B']=x.Dpost-x.Dpre
 x['edad']=x.age
 u['dx']=u.diagnosis.eq('AD')*1.
 u['edad']=u.age_at_death
 u['mujer']=u.sex.eq('f')*1.
 u['Dpre']=np.log(u.SYO_Density/1.e9);u['Dpost']=np.log(u.PSD95_density/1.e9)
 u['B']=u.Dpost-u.Dpre
 u['muestra']=pd.to_numeric(u.BBN,errors='coerce')
 z=u[u.B.notna()].copy()
 key='CaseID_SD.x'
 assert q.groupby(key).BBN.nunique().max()==1 and q.groupby('BBN')[key].nunique().max()==1
 unp=z.groupby('CaseID_SD').muestra.nunique()
 # use explicit study-specific code for this data release, BBN only when unambiguous in the subsets
 overlap=set(a.id)&set(x.BBN)
 s=a[~a.id.isin(overlap)]
 p=s[s.compatible]
 groups={'Colom_fig1':compact(x[x.zona.eq('Nothing')],'BBN'),'Colom_total':compact(x,'BBN'),
         'Colom_s4':compact(q,'BBN'),'Colom_21':compact(v[v.Area==21]),'Colom_17':compact(v[v.Area==17]),
         'King':compact(a,'id'),'King_limpia':compact(s,'id'),'King_estricta':compact(p,'id'),
         'King_sin_placa':compact(s[s.Stack_Plaque_Status.eq('N')],'id'),
         'King_anticuerpo':compact(s[s.PSD95_Antibody.eq('Old')],'id'),
         'TMEM97':compact(z,'CaseID_SD')}
 for l,w in groups.items():
  assert w.dx.nunique()==2 and w.index.is_unique and w.B.notna().all()
 links=[('Fig1_King',groups['Colom_fig1'],groups['King']),('Fig1_S4',groups['Colom_fig1'],groups['Colom_s4']),
  ('S4_TMEM97_todas',compact(q,key),compact(u,'CaseID_SD')),('S4_TMEM97',compact(q,key),groups['TMEM97'])]
 if unp.max()<=1 and z.groupby('muestra').CaseID_SD.nunique().max()==1:
  links.append(('Fig1_TMEM97',groups['Colom_fig1'],compact(z,'muestra')))
 return groups,links
def main():
 groups,links=summaries()
 results=[];overlap=[];reps=[]
 for source,d in groups.items():
  for y in ['B','Dpre','Dpost']:
   for tag,adj in [('bruto',[]),('ajuste',['edad','mujer','PMI'])]:
    if not set(adj)<=set(d.columns):continue
    try:r=regress(d,'dx',y,adj)
    except AssertionError:continue
    results.append(dict(fuente=source,medida=y,modelo=tag,**r,**scale(r)))
 for source,a,b in links:
  idx=a.index.intersection(b.index)
  diag=(a.dx.loc[idx]==b.dx.loc[idx])
  overlap.append(dict(fuente=source,n_A=len(a),n_B=len(b),en_ambos=len(idx),mismo_dx=diag.sum()))
  if len(idx)<6 or source.endswith('todas'):continue
  # Only match entries with consistent diagnosis metadata.
  idx=idx[diag]
  for y in ['B','Dpre','Dpost']:
   v=a.loc[idx,['dx',y]].rename(columns={y:'a'})
   v['b']=b.loc[idx,y];v['delta']=v.b-v.a
   n=v.dx.value_counts()
   if min(n)<2 or len(n)!=2:continue
   r=regress(v,'dx','delta')
   m=regress(v,'a','b',['dx'])
   reps.append(dict(fuente=source,medida=y,n1=int(n[1]),n0=int(n[0]),**r,**scale(r),corr=v.a.corr(v.b),r_aj=m['r'],
    grupo_a=regress(v,'dx','a')['b'],grupo_b=regress(v,'dx','b')['b']))
 for df,k in [(results,'metodos'),(reps,'paneles'),(overlap,'solape')]:save(df,'lados_'+k)
 print(report(pd.DataFrame(overlap)))
 print(report(pd.DataFrame(results).query("medida=='B'"),'fuente modelo n cambio cambio_li cambio_ls p',3))
 print(report(pd.DataFrame(reps),'fuente medida n corr r_aj cambio p',3))
if __name__=='__main__':main()
