"""Context specificity and alternative cellular markers. Animal-level comparisons only."""
from tau73_elli import *
from tau73_ratones import two
def describe():
 r=[];cross=[];b=[];stats0=[];ranges=[];sens=[]
 names=['wt','sin','doble'];coll={};yield0=[]
 for j,name in enumerate(names):
  a=c('6','6F',j);z=c('6','6G',j)
  for tag,row,x in [('aprendido',0,a),('neutro',1,z)]:
   y=group('S7','S7I',j,row)
   cross.append(matching(f'{name}_{tag}',x,y))
   assert len(x)==len(y)
   assert np.allclose(x,y,rtol=0,atol=.000001)
  assert len(a)==len(z)
  p=float(raw(F,'6','6H')[0].iloc[j,0])
  assert round((a>0).mean()*100)==p
  a,z=[group('S7','S7I',j,row)for row in [0,1]]
  coll[name]=(a,z)
  for scale in [1,2]:
   f=a**scale;u=z**scale
   for tag,x in [('aprendido',f),('neutro',u),('diferencia',f-u)]:
    r.append(dict(grupo=name,escala=scale,medida=tag,n=len(a),media=x.mean(),mediana=np.median(x),sd=x.std(ddof=1),
      positivas=sum(x>0),cero=sum(x==0),negativas=sum(x<0),minimo=x.min(),maximo=x.max()))
   b.append(dict(grupo=name,escala=scale,**paired(u,f)))
   # Bounds on the unidentified permutation variance of the difference from the rearrangement inequality.
   lo,hi=[(np.sort(f)-v).var(ddof=1)for v in [np.sort(u),np.sort(u)[::-1]]]
   assert lo-.000001<=(f-u).var(ddof=1)<=hi+.000001
   ranges.append(dict(grupo=name,escala=scale,menor_var=lo,mayor_var=hi,
           var_filas=(f-u).var(ddof=1),positivo_filas=sum(f>u),**rank_limits(f,u)))
 for scale in [1,2]:
  aa={k:(f**scale,s**scale)for k,(f,s)in coll.items()}
  for tag,v in [('aprendido',[a for a,t in aa.values()]),('neutro',[b for a,b in aa.values()]),('diferencia',[a-b for a,b in aa.values()])]:
   t=stats.f_oneway(*v)
   stats0.append(dict(escala=scale,medida=tag,F=t.statistic,p=t.pvalue))
   for j,k in [(2,1),(0,1),(2,0)]:
    x,y=v[j],v[k];rr=two(np.r_[x,y],np.r_[np.ones(len(x)),np.zeros(len(y))])
    if tag=='diferencia':
     d1=aa[names[j]];d0=aa[names[k]]
     low=uncertainty(d1,d0,False);high=uncertainty(d1,d0,True)
     sens.append(dict(escala=scale,grupo1=names[j],grupo0=names[k],d=rr['d'],p_igual_min=low[0],p_igual_max=high[0],
           variacion_unequal_extremo1=low[1],variacion_unequal_extremo2=high[1]))
    rr.update(grupo1=names[j],grupo0=names[k],escala=scale,medida=tag)
    rr['p_binaria']=stats.fisher_exact([[sum(x>0),sum(x<=0)],[sum(y>0),sum(y<=0)]]).pvalue
    rr['sin_mayor']=((np.sort(x)[:-1]).mean()-y.mean())
    if scale==1 and k==1 and tag=='aprendido':
     condx=x[x>0];condy=y[y>0]
     g=two(np.r_[condx,condy],np.r_[np.ones(len(condx)),np.zeros(len(condy))])
     rr.update(n_pos1=g['n1'],n_pos0=g['n0'],delta_pos=g['d'],p_pos=g['p_ex'])
    yield0.append(rr)
 h=pd.DataFrame(yield0)
 h['holm_escala']=h.groupby('escala').p_ex.transform(holm)
 h['holm_18']=holm(h.p_ex)
 h['holm_binaria_9']=h.groupby('escala').p_binaria.transform(holm)
 for key,r0 in [('conducta',r),('conducta_pares',b),('conducta_cotejo',cross),('conducta_pruebas',h),
                ('conducta_ordenes',ranges),('conducta_varianza',sens),('conducta_anova',stats0)]:out(r0,'elli_'+key)
 print(pd.DataFrame(cross)[['prueba','mismo_orden','mismos_valores']].to_string(index=False),flush=True)
 print(pd.DataFrame(stats0).round(5).to_string(index=False))
 print(h.query("grupo1=='doble'and grupo0=='sin'")[['escala','medida','d','li','ls','min_loo','max_loo','p_t','p_welch','p_ex','p_binaria','holm_18','p_pos']].round(5).to_string(index=False))
 print(pd.DataFrame(sens).round(4).to_string(index=False))
def rank_limits(x,y):
 from scipy.optimize import linear_sum_assignment
 w=(x[:,None]>y).astype(float);ans={}
 for mx,key in [(False,'min_pos'),(True,'max_pos')]:
  a,b=linear_sum_assignment(w,maximize=mx)
  ans[key]=sum(w[a,b])
 return ans
def uncertainty(x,y,inv=False):
 a,b=[np.sort(t)-(np.sort(c)[::-1] if inv else np.sort(c))for t,c in (x,y)]
 return [stats.ttest_ind(a,b,equal_var=v).pvalue for v in [True,False]]
def pert():
 vals={};r=[];s=[]
 for key,tag,idx in [('MK_WT','7E',0),('DCS_WT','7F_left',1),('DCS_APP','7F_right',2)]:
  for i,name in enumerate(['sup','prof','ca1']):
   if i<2:x,y=[group('7',tag,j,i)for j in [0,1]]
   else:x,y=[c('S7',['S7O','S7P_left','S7P_right'][idx],j)for j in [0,1]]
   assert len(x)==len(y)and len(x)==[3,4,3][idx]
   vals[key,name]=x,y
   r.append(dict(grupo=key,area=name,**paired(x,y)))
 for name in ['sup','prof','ca1']:
  x,y=vals['DCS_APP',name];u,v=vals['DCS_WT',name]
  for tag,a,b in [('individual',x,u),('rafaga',y,v),('resta',y-x,v-u)]:
   s.append(dict(area=name,medida=tag,**two(np.r_[a,b],np.r_[np.ones(len(a)),np.zeros(len(b))])))
 a=pd.DataFrame(r);b=pd.DataFrame(s)
 a['holm']=holm(a.p_signos);b['holm']=holm(b.p_ex)
 out(a,'elli_receptor');out(b,'elli_receptor_diferencia')
 print(a[['grupo','area','n','antes','tras','delta','p_signos','p_t']].round(5).to_string(index=False))
 print(b.query("medida=='resta'")[['area','d','p_ex','p_t','min_loo','max_loo']].round(5).to_string(index=False))
if __name__=='__main__':
 describe()
 pert()
