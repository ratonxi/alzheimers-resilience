from syn_cola import *
def localdata():
 t=metadata()
 f=t[t.lado.eq('pre')&t.grupo.ne('tecnico')&t.region.isin(['BA9','Hipp','DLCau'])]
 ret=[]
 for h in ['extra','cola']:
  g=pd.concat(pd.read_parquet(S/(d.md5+'.'+h+'.parquet')) for d in f.itertuples(index=False))
  assert len(g.l.unique())==len(f)
  ret.append(g.merge(f,on='l'))
 return ret
def diff(s,keys):
 tab=s.pivot(index=['suj','serie','grupo']+keys,columns='region',values='coef').reset_index()
 return pd.concat([tab.dropna(subset=['Hipp',r]).assign(ref=r,coef=tab.Hipp-tab[r]) for r in ['BA9','DLCau']],ignore_index=True)
def exact(s,keys):
 z=s[s.grupo.isin(['PHAD','LowNo'])&s.serie.eq(2019)].copy()
 z['tr']=z.grupo.eq('PHAD')*1
 m=z.pivot(index=['tr','suj'],columns=keys,values='coef')
 m=m.dropna(axis=1)
 x=m.to_numpy();ix=m.index.get_level_values('tr').to_numpy()
 assert len(m)==12 and ix.sum()==6,(len(m),ix.sum())
 P=np.array(list(itertools.combinations(range(12),6)))
 Z=np.zeros((len(P),len(ix)),float)-1/6
 Z[np.arange(len(P))[:,None],P]=1/6
 dif=(2*ix-1)@x/6
 u=Z@x
 std=np.std(x,0,ddof=1);assert std.min()>0
 mx=np.max(abs(u)/std,axis=1)
 p=(abs(u)>=abs(dif)-1.e-12).mean(0)
 maxp=(mx[:,None]>=abs(dif)/std-1.e-12).mean(0)
 d=m.columns.to_frame(index=False)
 d=d.assign(hippo_phad=x[ix==1].mean(0),hippo_baja=x[ix==0].mean(0),delta=dif,p=p,p_max=maxp,m=len(d),q=bh(p))
 small=1.e-16
 d['estandar']=dif/std
 w=u.reshape(len(P),-1)
 d['holm']=holm(d.p)
 assert (d.p_max>=d.p-small).all()
 return d
def main():
 a,b=localdata()
 keys=['modo','ajuste','y']
 aa=diff(a,keys)
 g=group(aa,['serie','grupo','ref']+keys)
 save(g,'syn_delta_regional')
 xt=exact(aa,['ref']+keys);save(xt,'syn_delta_dx')
 xxt=exact(a,['region']+keys);save(xxt,'syn_directa_dx')
 s=group(b,['serie','grupo','region','ajuste','analisis','y'],lambda v:{**fit_sum(v),'min_eventos':v.n1.min(),'med_eventos':v.n1.median(),'med_base':v.n0.median(),'inicio':v.e0.median(),'fin':v.e1.median()})
 save(s,'syn_colas_series')
 se=group(b,['grupo','region','ajuste','analisis','y'],lambda v:{**fit_sum(v),'min_eventos':v.n1.min(),'med_eventos':v.n1.median(),'med_base':v.n0.median(),'inicio':v.e0.median(),'fin':v.e1.median()})
 save(se,'syn_colas')
 top=b[b.analisis.isin(['p98','p995','uno','positivo'])]
 dd=diff(top,['analisis','ajuste','y'])
 save(exact(dd,['ref','analisis','ajuste','y']),'syn_colas_delta')
 save(exact(top,['region','analisis','ajuste','y']),'syn_colas_directa')
 print(report(xt.query("y=='CD47' and ref=='BA9'"),'modo ajuste m hippo_phad hippo_baja delta p p_max',5))
 print(report(xt.sort_values('p').head(4),'modo ref ajuste y m delta p p_max'))
 print(report(se.query("grupo=='PHAD' and region=='Hipp' and ajuste=='ref' and y=='CD47'"),'analisis n media mediana positivos p',5))
if __name__=='__main__':main()
