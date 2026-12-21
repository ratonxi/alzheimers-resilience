from base import *
from ovillos_tests import scalar
from python_calamine import CalamineWorkbook as CW
from zipfile import ZipFile
from io import BytesIO
def gvb(j):
 f=F/'PMC12965320__sciadv.aea8940_tables_s1_to_s3.zip'
 with ZipFile(f) as z:b=z.read('aea8940_table_s'+str(j)+'.xlsx')
 return CW.from_filelike(BytesIO(b))

PANELS={
 '1EG':(0,1,'day exp tau well n0 base p0 tot pt nm pm np pp'),
 '5D':(4,1,'exp tau well n0 a0 nm am np ap'),
 '6B':(5,1,'exp cond well nm am np ap'),
 '6C':(5,10,'exp cond well nm bm pm np bp pp'),
 '6F':(5,21,'exp tau cond well n0 a0 nm am np ap'),
 '6G':(5,33,'exp tau cond well n0 a0 nm am np ap'),
 **{'5'+c:(4,36+8*i,'exp well nm am np ap') for i,c in enumerate('GHIJK')}
}
def panel(z):
 j,left,cols=PANELS[z];cols=cols.split()
 t=[r[left:left+len(cols)] for r in gvb(2).get_sheet_by_index(j).to_python()]
 assert t[0][cols.index('well')].startswith('Well')
 d=pd.DataFrame(t[1:],columns=cols).replace('',np.nan)
 keep=cols[:cols.index('well')];d[keep]=d[keep].ffill()
 d=d.dropna(subset=['well']).copy()
 assert not d.duplicated(keep+['well']).any(),z
 assert not d[keep].isna().any().any()
 if 'cond' not in d:d['cond']='Ctr'
 if 'day' not in d:d['day']=''
 if 'tau' in d:
  assert (d['tau'].eq('tau-')==d['n0'].notna()).all()
  assert (d['tau'].eq('tau+')==d['np'].notna()).all()
 if 'np' in d:assert d['np'].isna().equals(d['nm'].isna())
 for k in cols[cols.index('well'):]:d[k]=pd.to_numeric(d[k])
 return d
def intensities(z,weighted=False):
 d=panel(z)
 out=[]
 for (e,c),t in d.groupby(['exp','cond']):
  row={'exp':int(e),'cond':c}
  for i in ['0','m','p'] if 'n0' in t else ['m','p']:
   n='n'+i;a='a'+i
   assert t[a].notna().equals(t[n].notna())
   u=t.loc[t[n].notna()]
   assert u[n].min()>0 and u[a].min()>0 and len(u)
   row['n'+i]=int(u[n].sum());row['w'+i]=len(u)
   row[i]=np.average(u[a],weights=u[n] if weighted else None)
  out.append(row)
 return pd.DataFrame(out).set_index(['exp','cond']).sort_index()
def summary(v,**kw):
 x=np.asarray(v,float);r=scalar(x)
 d=stats.t.ppf(.95,len(x)-1)*r['se'];b=r['b']
 et=kw.get('estimacion',kw.get('medida',''))
 ratio=(et in ['Incremento m','Incremento p','s_m','s_p','s','tau','Fraccion final m','Fraccion final p'] or et.startswith('Razon inhibida'))
 if ratio:
  rr=scalar(x-1)
  for t in ['positivos','negativos','p','pt','pw']:r[t]=rr[t]
 if et in ['menos','mas','fraccion','Fraccion basal p','Fraccion basal m'] and 'panel' not in kw:
  for t in ['positivos','negativos','p','pt','pw']:r[t]=np.nan
 return {**kw,**r,'nulidad':1 if ratio else (0 if pd.notna(r['p']) else np.nan),'minimo':x.min(),'maximo':x.max(),'li90':b-d,'ls90':b+d,'precision_equiv_1':abs(b-1)+d if ratio else np.nan}
def effects():
 out=[];rows=[];ends=[]
 for weighted in [False,True]:
  tipo='celulas' if weighted else 'pocillos'
  for panel0,marc in zip(['5D','5G','5H','5I','5J','5K','6B','6F','6G'],['Basal','RPS12','RPL15','RPL24','BYSL','LTV1','Bloqueo','ARC','c-FOS']):
   d=intensities(panel0,weighted)
   def add(n,x,primary=0):
    out.append(summary(x,metodo=tipo,fig=panel0,medida=marc,estimacion=n,primaria=int(primary and not weighted)))
   base=d.xs('Ctr',level='cond')
   for k,h in d.groupby(level='cond'):
    for g in ['0','m','p'] if '0' in d else ['m','p']:
     norm=d.xs('4BF',level='cond')['0'] if panel0 in ['6F','6G'] else (base['0'] if '0' in d else base[g] if panel0=='6B' else base['m'])
     x=h.droplevel('cond')[g].div(norm).dropna()
     ends.append(dict(metodo=tipo,fig=panel0,medida=marc,cond=k,clase=g,N=len(x),pocillos=h['w'+g].sum(),celulas=h['n'+g].sum(),norma=x.mean(),sem=x.sem()))
   if panel0.startswith('5'):
    x=np.log2(base.p/base.m);add('Log2 positivo/negativo',x,panel0=='5D')
    if '0' in d:
     for g in ['m','p']:add('Log2 '+g+'/control',np.log2(base[g]/base['0']))
     for j,v in x.items():rows.append(dict(metodo=tipo,medida=marc,replica=j,log2_p_m=v,razon_p=base.at[j,'p']/base.at[j,'0'],razon_m=base.at[j,'m']/base.at[j,'0']))
   if panel0=='6B':
    ani=d.xs('Ani',level='cond')
    r=ani[['m','p']]/base[['m','p']]
    for g in ['m','p']:add('Razon inhibida '+g,r[g])
    add('Log2 respuesta p/m',np.log2(r.p/r.m))
   if panel0 not in ['6F','6G']:continue
   ctrl=base[['0','m','p']];stim=d.xs('4BF',level='cond')[['0','m','p']]
   block=d.xs('4BF + Ani',level='cond')[['0','m','p']]
   inc=stim-ctrl;den=inc['0'];valid=den.where(den>0)
   lr=np.log2(stim/ctrl)
   add('Diferencia de incrementos',(inc.p-inc.m).div(valid).dropna(),1)
   add('Diferencia log2',lr.p-lr.m)
   add('Diferencia final',(stim.p-stim.m)/stim['0'])
   add('Diferencia basal',(ctrl.p-ctrl.m)/stim['0'])
   for g in ['m','p']:
    add('Incremento '+g,inc[g].div(valid).dropna())
    add('Log2 '+g,lr[g])
    add('Interaccion con bloqueo '+g,(stim[g]-block[g]).div(valid).dropna())
    add('Bloqueo residual '+g,(block[g]-ctrl[g]).div(valid).dropna())
    add('Fraccion basal '+g,ctrl[g]/stim['0'])
    add('Fraccion final '+g,stim[g]/stim['0'])
   for j in stim.index:
    vals={}
    for g in inc:
     for code,src in zip(['base','final','bloqueo','ganancia'],[ctrl,stim,block,inc]):
      vals[code+'_'+g]=src.at[j,g] if j in src.index else np.nan
    rows.append(dict(metodo=tipo,medida=marc,replica=j,**vals,den_ok=bool(den[j]>0),
      razon_m=inc.m[j]/valid[j],razon_p=inc.p[j]/valid[j],dif=(inc.p[j]-inc.m[j])/valid[j],dif_log2=lr.p[j]-lr.m[j]))
 f=pd.DataFrame(out)
 ok=f.primaria==1
 assert ok.sum()==3
 f.loc[ok,'holm3']=holm(f.loc[ok,'p'])
 save(f,'gvb_contrastes');save(rows,'gvb_replicas');save(ends,'gvb_niveles')
 return f

def balance(xm,xp,ym,yp):
 assert min(xm,xp,ym,yp)>0
 X=xm+xp;Y=ym+yp
 s=Y/X;z=s*xm-ym
 assert np.isclose(z,yp-s*xp)
 out=dict(xm=xm,xp=xp,ym=ym,yp=yp,s=s,s_m=ym/xm,s_p=yp/xp,z=z,z_X=z/X,z_Y=z/Y,z_m=z/(s*xm),z_p=z/yp)
 ok=Y<=X and ym<=xm
 out.update(sin_cambio=ok and yp<=xp,solo_m_a_p=ok,igual_solo_m_a_p=ok and z>=0,igual_ambas=Y<=X)
 for nom,H,ok0 in [('mono',min(xp,yp),ok),('libre',min(xp,Y),Y<=X)]:
  L=max(0,Y-xm);assert H>=L-1e-8 or not ok0
  for pref,Q in [('li',L),('ls',H)]:
   out[nom+'_'+pref+'_p']=Q/xp if ok0 else np.nan
   out[nom+'_'+pref+'_p_m']=Q/xp-(Y-Q)/xm if ok0 else np.nan
 return out
def counts():
 d=panel('6C')
 for i in ['m','p']:
  b=d['n'+i].where(d.cond=='Ctr').groupby(d.exp).transform('mean')
  assert np.allclose(d['p'+i],100*d['n'+i]/b)
  assert np.allclose(d['b'+i].fillna(b),b)
 h=d.groupby(['exp','cond'])[['nm','np']].mean()
 ini=h.xs('Ctr',level='cond');end=h.xs('Ani',level='cond')
 out=[dict(replica=int(i),**balance(*ini.loc[i],*end.loc[i])) for i in ini.index]
 save(out,'gvb_cotas')
 r=pd.DataFrame(out)
 t=[summary(np.log2(r.s_p/r.s_m),medida='Log2 relativo p/m')]
 for k in ['s_m','s_p','s','z_X','z_Y','z_m','z_p']:t.append(summary(r[k],medida=k))
 save(t,'gvb_6c')
 d=panel('1EG')
 assert (d.nm+d.np-d.tot).dropna().eq(0).all()
 keys=['day','exp']
 b=d.groupby(keys)['n0'].transform('mean')
 for i,j in zip(['p0','pt','pm','pp'],['n0','tot','nm','np']):
  assert np.allclose(d[i],100*d[j]/b,equal_nan=True),i
 assert np.allclose(d.base.fillna(b),b)
 rows=[]
 for dia,u in d.groupby('day'):
  z=u.groupby('exp')[['p0','pt','pm','pp']].mean()*.01
  assert np.allclose(z.p0,1)
  for k,val in {'tau':z.pt,'menos':z.pm,'mas':z.pp,'fraccion':z.pp/z.pt}.items():
   rows.append(summary(val,medida=k,dia=dia,pozos_tau=u.tot.count(),pozos_ctr=u.n0.count()))
 save(rows,'gvb_dias')
 a,b=pd.DataFrame(rows).query("medida in ['menos','mas']").groupby('dia')['b'].apply(list)
 save([dict(serie='15-22',**balance(*a,*b))],'gvb_dias_supuestos')
 return r
if __name__=='__main__':
 t=effects();rr=counts()
 print(t[t.primaria==1][['fig','b','li','ls','p','holm3']].round(5).to_string(index=False))
 print(rr[['s_m','s_p','s','z_X','z_m','igual_solo_m_a_p']].round(5).to_string(index=False))
