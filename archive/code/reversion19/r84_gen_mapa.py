"""Proyección de puntos de hg38 a hg19 y vuelta. Comprobación exhaustiva de ventanas de ATAC."""
from r84_gen_control import *
import gzip,functools,collections
from r84_gen_origen import getfile
@functools.lru_cache(maxsize=2)
def alignment(first):
    src,tgt=('hg38','Hg19') if first else('hg19','Hg38')
    name=src+'To'+tgt+'.over.chain.gz'
    loc='mapas/'+name
    path=SRC/loc
    expected={'hg38':'ff3031d93792f4cbb86af44055efd903','hg19':'b98bdc3f4942e6b0f8b55fd830edc206'}[src]
    assert hash0(path,'md5')==expected
    blocks=collections.defaultdict(list)
    starts=0;ends=0
    with gzip.open(path,'rt')as f:
        for st in f:
            w=st.split()
            if not w:continue
            if w[0]=='chain':
                assert starts==ends and w[4]=='+' and w[9]in ['-','+']
                starts+=1
                source=w[2];target=w[7]
                x,stop,ql,y,finish=map(int,[w[5],w[6],w[8],w[10],w[11]])
                strand=1 if w[9]=='+' else -1
                continue
            assert len(w)in(1,3)
            n=int(w[0]);assert n>0
            origin=y if strand==1 else ql-1-y
            blocks[source].append((x,x+n,origin,target,strand))
            x+=n;y+=n
            if len(w)==1:
                assert stop==x and finish==y
                ends+=1
            else:
                x+=int(w[1]);y+=int(w[2])
    assert starts==ends and starts>0
    z={}
    for c,values in blocks.items():
        a,b,d,e,h=zip(*values)
        z[c]=[np.array(t,dtype=dt)for t,dt in zip([a,b,d,e,h],[np.int64,np.int64,np.int64,object,np.int8],strict=True)]
    return z
def translate(c,x,first=True):
    # Para cada consulta, suma de los ID y número de bloques que la cubren. Emplea el ID solo cuando es único.
    block=alignment(first).get(c)
    n=len(x);out=np.full(n,'',object);bp=np.full(n,-1,np.int64);sg=np.zeros(n,np.int8)
    if block is None:return np.zeros(n,int),out,bp,sg
    a,b,d,e,h=block
    sort=np.argsort(x,kind='stable')
    xx=x[sort]
    i=np.searchsorted(xx,a);j=np.searchsorted(xx,b)
    ok=i<j
    i=i[ok];j=j[ok];idx=np.flatnonzero(ok)
    cnt=np.zeros(n+1,np.int64);lab=cnt.copy()
    np.add.at(cnt,i,1);np.add.at(cnt,j,-1);np.add.at(lab,i,idx);np.add.at(lab,j,-idx)
    cnt=cnt.cumsum()[:-1];lab=lab.cumsum()[:-1]
    sel=cnt==1
    k=sort[sel];r=lab[sel]
    assert np.all((a[r]<=x[k])&(x[k]<b[r]))
    out[k]=e[r];bp[k]=d[r]+(x[k]-a[r])*h[r];sg[k]=h[r]
    ns=np.empty(n,np.int64);ns[sort]=cnt
    return ns,out,bp,sg
def reciprocal(c,x):
    m,out,bp,sg=translate(c,x)
    ok=np.zeros(len(x),bool);rev=np.full(len(x),-1)
    for k in set(out[m==1]):
        ix=np.flatnonzero(out==k);n,q,r,h=translate(k,bp[ix],False)
        ok[ix]=(n==1)&(q==c)&(r==x[ix])&(h==sg[ix])
        rev[ix]=n
    auto=np.array([v in autos for v in out])
    return dict(n=m,back=rev,ok=ok,ctg=out,pos=bp,sg=sg,autosomal=auto)
autos={'chr'+str(i):i for i in range(1,23)}
def key19(mapped):
    ch=np.fromiter((autos.get(v,0)for v in mapped['ctg']),np.int64,len(mapped['ctg']))
    return ch*NA+mapped['pos']+1
def audit():
    rows=[]
    for first in [True,False]:
        for c,blk in alignment(first).items():
            if c not in autos:continue
            a,b,u,t,h=blk
            # Repetir por barrido explícito en extremos, interiores, huecos y puntos elegidos al azar.
            rng=np.random.default_rng(9521+autos[c])
            ii=rng.integers(len(a),size=10)
            x=np.r_[a[ii],b[ii]-1,b[ii],(a[ii]+b[ii])//2,rng.integers(b.max(),size=20)]
            m,o,r,s=translate(c,x,first)
            for i,v in enumerate(x):
                idx=np.flatnonzero((a<=v)&(v<b))
                assert len(idx)==m[i]
                if len(idx)==1:
                    k=idx[0]
                    assert (o[i],r[i],s[i])==(t[k],u[k]+h[k]*(v-a[k]),h[k])
            rows.append(dict(origen='hg38'if first else'hg19',chr=c,bloques=len(a),invertidos=(h<0).sum(),puntos=len(x),unicos=(m==1).sum(),ambiguos=(m>1).sum(),sin_bloque=(m==0).sum()))
    assert len(rows)==44
    emit(OUT,'gen_control_proyeccion',rows)
def atac():
    pos,alleles,probs,snp=load()
    picks=[]
    for kind in ['pfc','Pvalb','Sst','Vip','Lamp5']:
        tab=tabla(G/('r84_pfc_seleccion_atac.tsv'if kind=='pfc'else'r84_sea_ventanas_'+kind+'.tsv'))
        sel=tab[tab.objetivo|tab.control]
        print(kind,len(sel),tab.objetivo.sum(),tab.control.sum(),flush=True)
        assert tab.objetivo.sum()==1 and tab.control.sum()==50
        for r in sel.itertuples():
            picks.append(dict(juego=kind,c=r.chr,lo=r.lo,hi=r.hi,clase='objetivo' if r.objetivo else'control',reg=r.pico))
    picks.append(dict(juego='publicado',c='chr7',lo=101165142,hi=101166235,clase='objetivo',reg='chr7:101165142-101166235'))
    intervals={}
    for r in picks:intervals.setdefault(r['c'],{})[(r['lo'],r['hi'])]=None
    # Verifica todas las bases de los intervalos, no solo el inicio y fin. Solo se prueban SNP con ida y vuelta.
    for c,regions in intervals.items():
        xx=np.concatenate([np.arange(a,b) for a,b in regions])
        f=reciprocal(c,xx)
        ch=key19(f)
        k=0
        for a,b in regions:
            sl=slice(k,k+b-a)
            valido=(f['ok']&f['autosomal'])[sl]
            mapped=ch[sl][valido]
            assert len(mapped)==len(np.unique(mapped))
            r=np.searchsorted(pos,mapped)
            inrange=r<len(pos)
            r=r[inrange];r=r[pos[r]==mapped[inrange]]
            t=r[snp[r]]
            regions[a,b]=(dict(unicas_ida=int((f['n'][sl]==1).sum()),ida_y_vuelta=int(valido.sum()),n_total=len(r),n=len(t)),t)
            k+=b-a
        assert k==len(xx)
    summary=[];inside=[]
    for r in picks:
        z,m=intervals[r['c']][r['lo'],r['hi']]
        for j,k in enumerate(GW):
            w=dict(**r,**z,prueba=k)
            if len(m):
                ix=m[np.argmin(probs[m,j])]
                w.update(b37=pos[ix]%NA,chr37=pos[ix]//NA,alelos=alleles[ix].decode(),p=probs[ix,j],p_region=min(1.,probs[ix,j]*len(m)),p_todas=min(1.,probs[ix,j]*len(m)*len(picks)*len(GW)))
            summary.append(w)
        if r['clase']=='objetivo':
            for ix in m:
                m37,o,x,h=translate('chr'+str(pos[ix]//NA),np.array([pos[ix]%NA-1]),False)
                assert m37[0]==1 and r['c']==o[0] and r['lo']<=x[0]<r['hi']
                inside.append(dict(**r,b37=pos[ix]%NA,chr37=pos[ix]//NA,b38=x[0]+1,hebra=h[0],alelos=alleles[ix].decode(),**dict(zip(GW,probs[ix],strict=True))))
    tab=pd.DataFrame(summary)
    for name in ['p','p_region','p_todas']:
        if name not in tab:tab[name]=np.nan
    ctrl=[]
    for (group,g),t in tab.groupby(['juego','prueba']):
        d=t[t.clase=='objetivo'].iloc[0];u=t[(t.clase=='control')&t.p_region.notna()]
        ctrl.append(dict(juego=group,prueba=g,n=d.n,p=d.p,p_region=d.p_region,comparables=len(u),menor_igual=(u.p_region<=d.p_region).sum()if d.n and len(u)else np.nan))
    emit(OUT,'gen_ventanas',tab);emit(OUT,'gen_ventanas_controles',ctrl)
    if inside:emit(OUT,'gen_en_ventana',inside)
if __name__=='__main__':audit();atac()
