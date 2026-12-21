from ovillos_compartimentos import *
from dbt_quimica import pm2
from gvd_cotas import one
def markers():
 v=CalamineWorkbook.from_path(str(F/'weiner_2026.xlsx')).get_sheet_by_index(10).to_python()
 w=pd.DataFrame(v[3:],columns=v[2])
 assert w['Case'].nunique()==11 and len(w)==84
 cols=list(w.columns[4:6]);k=['Preservation','Case','Condition'];cnt=w.groupby(k).size().unstack()
 assert (cnt.control==3).all() and (cnt.tangle==3).sum()==12
 assert w.groupby(k[:2])[cols].mean().abs().max().max()<1.e-10
 d=w.groupby(k)[cols].mean()
 v=d.xs('tangle',level=2)-d.xs('control',level=2)
 v.columns=['neuronal','astro']
 v['n_menos_a']=v.neuronal-v.astro
 rows=[]
 q=v.xs('FFPE');r=v.xs('Fresh-frozen')
 pairs=r.index.intersection(q.index)
 assert len(pairs)==3
 for label,x in [('fijado',q),('congelado',r),('fijado_3y3',v.loc[cnt.tangle.eq(3)].xs('FFPE')),('comunes_diferencia_FF_menos_FFPE',r.loc[pairs]-q.loc[pairs])]:
  for k,y in x.items():
   res=scalar(y)
   rows.append(dict(analisis=label,medida=k,**res))
 a=pd.DataFrame(rows);a['holm']=holm(a.p)
 save(a,'hipo_marcadores_weiner')
 return a
def permctrl(m,x,tipo):
 vals=[];b=[];c=[];n=[];r=[]
 for lt in ['A','B']:
  u=x[(m.type==tipo)&m.cohort.eq(lt)];v=x[m.type.eq('control')&m.cohort.eq(lt)]
  n.append(len(u));b.append(u.mean()-v.mean());c.append(pm2(len(u),len(v))@np.r_[u,v])
  r.append(np.median(u)-np.median(v))
 z=abs(c[0][:,None]+c[1][None,:])>=abs(sum(b))-1.e-10
 return dict(n=sum(n),b=np.mean(b),bA=b[0],bB=b[1],medianaA=r[0],medianaB=r[1],p=z.mean(),permutaciones=z.size)
def gvdctrl():
 m,rm,rf=specs();e=rm['mediana'].dropna(axis=1)
 ix=ind(m)
 refs0={k:v.dropna() for k,v in gr()[STRUCT+['Pur_buffer','Humano_raw']].items()}
 A=refs0|allsign()
 for k,r in {'nucleo':CHR,'sinapsis':SYN,'ribosoma':[z for z in e if re.fullmatch('RP[SL][AP0-9].*',z)],'neuronal':NEURO}.items():
  sel=e.columns.intersection(r);A[k]=pd.Series(e.columns.isin(sel).astype(float),index=e.columns)
 items=[]
 for tag,w in A.items():
  g,weight=weights(w,e.columns);x=e[g].to_numpy()@weight
  a=one(*[x[i] for i in ix]);c=permctrl(m,x,'AT8');d=permctrl(m,x,'GVD')
  items.append(dict(firma=tag,genes=len(g),**{'AT8_'+k:v for k,v in c.items()},**{'GVD_'+k:v for k,v in d.items()},**a))
 q=pd.DataFrame(items)
 for label in ['AT8_p','GVD_p','p_signo_max']:q['holm_'+label]=holm(q[label])
 q['q_tres']=bh(q[['AT8_p','GVD_p','p_signo_max']].to_numpy().ravel()).reshape(len(q),3).max(axis=1)
 save(q,'hipo_gvd_control')
 return q
def run():
 a=markers()
 print(report(a,'analisis medida n positivos b p'))
 q=gvdctrl()
 print(report(q[q.firma.isin(STRUCT+['nucleo','sinapsis','ribosoma','neuronal','hipocampo_AD','congelado_Original','fijado_Original'])],'firma genes AT8_b AT8_p GVD_b GVD_p b_min b_max p_signo_max',5))
if __name__=='__main__':run()
