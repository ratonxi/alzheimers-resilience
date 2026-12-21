"""Cortes usados en la selección histórica y robustez del contraste con ChEMBL, sin afinarlos."""
from r8_distribucion_validar import *
def stats_for_cut(t,cut):
    y=t.y.to_numpy()>=-1.
    s=t.p.to_numpy()
    a=pcounts(y,s,cut)
    vals={}
    k,j=np.unique(t.componente.to_numpy(),return_inverse=True)
    sm=np.zeros((len(k),6),int)
    discard=s<cut
    np.add.at(sm,j,np.column_stack([y&discard,discard,y,~y&discard,~y,np.ones(len(y),bool)]))
    rng=np.random.default_rng(815006)
    pos,block,actual,neg,negative,n=sm.sum(0)
    # fp y fn siguen la convención habitual, aceptar BBB+ se considera positivo.
    for name,i,d in [('pos_entre_rechazadas',0,1),('omitidas_entre_positivas',0,2),('neg_entre_todas',4,5)]:
        v=sm.sum(0)
        vals[name]=v[i]/v[d]if v[d] else np.nan
        if not v[d] or len(k)<3:continue
        samples=rng.multinomial(len(k),np.full(len(k),1./len(k)),size=4999)@sm
        vals[name+'_li'],vals[name+'_ls']=interval(ratio(samples[:,i],samples[:,d]))
    vals['desechadas']=block
    vals['componentes_con_rechazo']=int(np.sum(sm[:,1]>0))
    return dict(**a,**vals)
def run_cuts(home,base,out):
    d=prepare(base)
    rows=[]
    for body,u in d[d.fuera].groupby('cuerpo'):
        for label,x in [('principal',u),('sin_familia',u[u.nuevo]),('estricta',u[u.fuente&u.medicion_unica]),
           ('hasta_10',u[u.standard_value<=10]),('2022_o_despues',u[u.year>2021]),
           ('tiempo',u[u.tiempo_h.notna()]),('total_expreso',u[u.total]),
           ('rata',u[u.especie=='rata']),('raton',u[u.especie=='raton'])]:
            if x.empty:continue
            z=combine(x)
            slices=[('todas',z)]
            if label=='principal':
                slices+= [('alejadas',z[(z.y<=np.log10(.05))|(z.y>=np.log10(.2))]),
                          ('sin_igualdad',z[abs(z.y+1.)>=1.e-10]),('consistentes',z[~z.cruza]),
                          ('un_valor',z[z.n==1])]
            for cond,w in slices:
                for cut in (.20,.25,.5):
                    rows.append(dict(serie=body,capa=label,exclusion=cond,corte=cut,**stats_for_cut(w,cut)))
    emit(pd.DataFrame(rows),out,'BPR_cortes')
if __name__=='__main__':run_cuts(*map(Path,sys.argv[1:4]))
