"""Atribución de cambios de ecuaciones, sin extrapolación farmacológica."""
from r8_cinco import *
from r8_reserva import *
from itertools import permutations,combinations
from math import factorial
from functools import reduce
from math import gcd
STEPS0={'plasticidad':4,'tres':3,'cinco':5}
def shapley(matrix):
    m,n=matrix.shape;d=int(np.log2(m))
    need(1<<d==m and d<=5 and matrix.dtype.kind=='i','Diseño')
    total=np.zeros((d,n),np.int64)
    for order in permutations(range(d)):
        v=0
        for k in order:
            w=v|(1<<k)
            total[k]+=matrix[w]-matrix[v]
            v=w
        need(v==m-1,'Cierre')
    np.testing.assert_array_equal(total.sum(0),factorial(d)*(matrix[-1]-matrix[0]))
    marginal={};inter={}
    for k in range(d):
        recompute=np.zeros(n,np.int64)
        for mask in range(m):
            if mask&(1<<k):continue
            val=matrix[mask+(1<<k)]-matrix[mask]
            before=mask.bit_count()
            weight=factorial(before)*factorial(d-before-1)
            marginal[k,mask]=val,weight
            recompute+=val*weight
        np.testing.assert_array_equal(recompute,total[k])
    for i,j in combinations(range(d),2):
        a,b=1<<i,1<<j
        z=np.stack([matrix[t+a+b]-matrix[t+a]-matrix[t+b]+matrix[t]for t in range(m)if t&(a+b)==0])
        inter[i,j]=z.sum(0),len(z)
    return total,marginal,inter
def load_vertices(root,task,series):
    start=COHORTS[series]
    original={}
    for name in ['alterada','referencia']:
        _,prm,op,mode=loadjob(root,name,keys=['seeds'])
        original[name]=(prm,op,mode)
    a=original['alterada'][0];b=original['referencia'][0]
    offset=24 if task=='tres'else 0
    if task=='plasticidad':
        need(series=='origen','Plasticidad de origen')
        labels=POST_TAGS
    else:labels=FACTOR[:STEPS0[task]]
    raw={};details=[];align=None
    for bit in range(1<<len(labels)):
        mask=bit+offset
        if task=='plasticidad':
            job='alterada' if mask==0 else('solo_plasticidad'if mask==15 else f'parte_{mask:02d}')
            expect=dict(a,**{k:b[k]for j,k in enumerate(POST_TAGS)if mask&(1<<j)})
            option=(expect,0,'equipo')
        else:
            job=target(series,mask)
            option=options(original,series,mask)
        v,prm,op,mode=loadjob(root,job,start)
        need((prm,op,mode)==option,'Parámetros imprevistos '+str(mask))
        checks(v['inputs'],mode)
        if align is None:align=v['inputs']
        np.testing.assert_array_equal(v['inputs'],align)
        if op==1:need(not v['audit'][:,:,:3].any(),'Conductancia')
        scores=maskwin(v)
        raw[bit]=scores
        for (c,h),u in scores.items():
            details.append(dict(serie=series,mascara=mask,trabajo=job,corriente=CURRENTS[c],pregunta=HELP[h],
                   bits=''.join(str((bit>>j)&1)for j in range(len(labels))),**des(u)))
    return raw,details,labels,offset
def small(z,den):
    vals=z.astype(float)/den
    return dict(redes=len(vals),diferencia=vals.mean(),minimo=vals.min(),maximo=vals.max(),
                 suben=int((z>0).sum()),bajan=int((z<0).sum()),iguales=int((z==0).sum()))
def careful(z,den):
    div=reduce(gcd,np.abs(z),int(den))
    v=detail(z//div,float(den//div))
    v.update(divisor_original=den,suma_original=z.sum(),factor=div)
    return v
def compute(root,out,task):
    main=[];slots=[];margins=[];cross=[];check=[]
    for series in (['origen']if task=='plasticidad'else COHORTS):
        raw,rec,labels,offset=load_vertices(root,task,series)
        slots+=rec
        for (c,h)in raw[0]:
            dims=len(labels)
            for label,den in [('margen_doble',4),('margen',8)]:
                def measure(u):return paired(u)if den==4 else(u.Aciertos-u.Fallos).to_numpy(np.int64)
                y=np.stack([measure(raw[j][c,h])for j in range(1<<dims)]).astype(np.int64)
                t,ef,comb=shapley(y)
                hdr=dict(serie=series,corriente=CURRENTS[c],pregunta=HELP[h],medida=label)
                check.append(dict(**hdr,ordenes=factorial(dims),redes=y.shape[1],inicial=y[0].mean()/den,
                     final=y[-1].mean()/den,suma=t.sum()/factorial(dims)/den/y.shape[1],error_entero=int(abs(t.sum(0)-factorial(dims)*(y[-1]-y[0])).max())))
                for j,q in enumerate(labels):
                    val=careful(t[j],den*factorial(dims))
                    main.append(dict(**hdr,variable=q,principal=(h==1 and den==4),**val))
                for (j,m),(e,wt)in ef.items():
                    margins.append(dict(**hdr,variable=labels[j],inicio=offset+m,fin=offset+m+(1<<j),ordenes=wt,**small(e,den)))
                for (i,j),(z,d)in comb.items():
                    cross.append(dict(**hdr,variable1=labels[i],variable2=labels[j],contextos=d,**careful(z,den*d)))
    m=pd.DataFrame(main);x=pd.DataFrame(cross)
    count=dict(tres=12,cinco=20,plasticidad=8)[task]
    need(m.principal.sum()==count,'Tamaño de familia')
    m.loc[m.principal,'holm']=holm8(m.loc[m.principal,'p'])
    m['holm_completo']=holm8(m.p)
    x['holm_interacciones']=holm8(x.p)
    for key,v in [('aportacion',m),('vertices',slots),('marginales',margins),('interacciones',x),('cierre',check)]:
        emit(pd.DataFrame(v),out,task+'_'+key)
    print(m.loc[m.principal,['serie','corriente','variable','diferencia','li','ls','p','holm']].round(6).to_string(index=False),flush=True)
def unit_test():
    for k in [3,4,5]:
        coeff=np.arange(-2,5)[:k,None]*np.array([-2,1,-1,0,3])[None,:]
        binary=np.array([[(i>>j)&1 for j in range(k)]for i in range(2**k)])
        a=binary@coeff
        t,ef,co=shapley(a)
        np.testing.assert_array_equal(t,coeff*factorial(k))
        need(all(not v.any()for v,r in co.values()),'Interacciones')
        b=np.arange(5)
        mix=a+binary[:,[0]]*binary[:,[1]]*b
        z,ef,g=shapley(mix)
        np.testing.assert_array_equal(z[:2],t[:2]+b*factorial(k)//2)
        np.testing.assert_array_equal(z[2:],t[2:])
        np.testing.assert_array_equal(g[0,1][0],b*g[0,1][1])
    val=careful(np.array([2,-6,8])*12,24)
    np.testing.assert_allclose(val['diferencia'],2./3.)
if __name__=='__main__':
    unit_test()
    root,out=map(Path,sys.argv[1:3])
    for task in sys.argv[3:]:compute(root,out,task)
