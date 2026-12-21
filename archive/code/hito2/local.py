from datos import *
def local():
 ids=a.set_index('id');old=tabla('previas')
 q=tabla('emparejamientos')
 visits=pd.read_csv(d/'visitas.csv')
 out=[]
 for label,table in [('previas',old),('ambos',q[(q.origen=='ambos')&(q.tolerancia==1.2)])]:
  for pair in table.itertuples():
   row=dict(panel=label,par=pair.par)
   for suffix in ['a','b']:
    i=getattr(pair,'id_'+suffix)
    v=visits[visits.id==i].dropna().sort_values('anos')
    row['n_'+suffix]=len(v)
    row['primera_'+suffix]=v.memoria_visita.iloc[:2].mean()
    row['ultima_'+suffix]=v.memoria_visita.iloc[-2:].mean()
    row['pendiente_'+suffix]=stats.linregress(v.anos,v.memoria_visita).slope
    for k in qcols:row[k+'_'+suffix]=np.expm1(ids.loc[i,k])
   dif=abs(ids.loc[pair.id_a,qcols]-ids.loc[pair.id_b,qcols])
   row['media']=dif.mean();row['maximo']=dif.max();row['max_marca']=dif.idxmax()
   out.append(row)
 rows=pd.DataFrame(out)
 print(rows[rows.panel=='ambos'][['par','primera_a','primera_b','ultima_a','ultima_b','tau_HIP_a','tau_HIP_b','maximo','max_marca']].round(3).to_string(index=False))
 write(rows,'detalle')
 p=rows[rows.panel=='previas']
 details=[]
 for k in qcols:
  delta=p[k+'_a']-p[k+'_b'];lo=(delta<0).sum();hi=(delta>0).sum()
  details.append(dict(marca=k,menor=lo,igual=(delta==0).sum(),mayor=hi,p=stats.binomtest(lo,lo+hi).pvalue))
 s=pd.DataFrame(details);s['holm']=adjust(s.p)
 write(s,'signos_regionales');print(s.round(4).to_string(index=False))
def regions():
 adj=core+other
 H=matrix(a,adj);allM=matrix(a,adj+qcols)
 rows=[]
 for k in qcols:
  ph=matrix(a,adj+[k])
  reduced=matrix(a,adj+[v for v in qcols if v!=k])
  for tgt in ['casi','memoria']:
   y=a[tgt].to_numpy()
   r,p=partial(y,a[k],des(a,adj))
   rows.append(dict(marca=k,variable=tgt,parcial=r,p=p,solo=gain(y,H,ph),adicional=gain(y,reduced,allM)))
 df=pd.DataFrame(rows);df['holm']=adjust(df.p)
 print(df.nsmallest(4,'p').round(3).to_string(index=False));write(df,'regionales')
if __name__=='__main__':local();regions()
