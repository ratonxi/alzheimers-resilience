"""Fijar listas externas en cultivos y computar contrastes reutilizables con las mismas listas."""
from r90_comparar import *
STRESS='HSPA1A HSPA1B BAG3 HSPB1 DNAJB1 HSP90AA1 HSPH1 DDIT3 ATF3 DDIT4 HMOX1 JUNB FOS JUN FOSB EGR1'.split()
REMOVE=set(STRESS+'XIST TSIX DDX3Y KDM5D UTY RPS4Y1'.split())
def excludes(g,skip):return g in skip or g.startswith(('RPL','RPS','MT-'))
def select_modules():
    z=pd.read_parquet(ROOT90/'parejas.parquet')
    a=z[z.serie_b.eq('4G')&z.ensamblaje_b.eq('GRCh38')].copy()
    panel=set(pd.read_csv('d84/res/r84_liu_lista.tsv',sep='\t').gen)
    skip=panel|REMOVE
    out=[]
    for group in ['GABA','Glu']:
        for time in [60,240]:
            x=a[a.clase_f.eq(group)&a.min_b.eq(time)&a.bh_dos.lt(.05)&a.acuerdo_lineas.eq(True)].copy()
            if x.empty:continue
            x=x.loc[~x.gen.map(lambda g:excludes(g,skip)).to_numpy(bool)]
            assert x.gen.is_unique
            for sign in [1,-1]:
                y=x[sign*x.log2_b>0].sort_values(['p_dos','gen']).copy()
                if not len(y):continue
                assert (y.log2_f*sign>0).all()
                y['puesto']=np.arange(1,len(y)+1)
                y['sentido']=sign
                y['modulo']=group+str(time)
                out.append(y)
    q=pd.concat(out,ignore_index=True)
    assert q.gen.notna().all()and not set(q.gen)&skip
    assert q[q.modulo.eq('GABA240')].groupby('sentido').size().min()>=100
    return q
def module_table():
    f=OUT90/'r90_act_modulos.tsv'
    if f.exists():return pd.read_csv(f,sep='\t')
    q=select_modules()
    emit90('act_modulos',q)
    return q
def lists(tab):
    q={}
    for mod,x in tab.groupby('modulo'):
        for cap in ([50,100,100000]if mod=='GABA240'else [100000]):
            p=x[x.puesto.le(cap)]
            pp=p.loc[p.sentido.eq(1),'gen'].to_list()
            nn=p.loc[p.sentido.eq(-1),'gen'].to_list()
            assert not set(pp)&set(nn)
            if not len(pp)+len(nn):continue
            base=mod+('_todo'if cap>1000 else '_'+str(cap))
            q[base]=(pp,nn)
            if base=='GABA240_100':
                q['GABA_mas']=(pp,[])
                q['GABA_menos']=(nn,[])
    q['estres']=(STRESS,[])
    assert 'GABA240_100'in q
    return q
def support(d,names):
    rows=[]
    for k,(pp,nn)in d.items():
        for side,zz in [('positiva',pp),('negativa',nn)]:
            for g in zz:rows.append(dict(modulo=k,lado=side,gen=g,disponible=bool(np.sum(names==g)==1)))
    return pd.DataFrame(rows)
def activity(y,names,unit,modules,whole=False):
    # y: cuentas, fila por muestra y columna por símbolo.
    def ii(g):
        ix=names.get_indexer(g)
        return ix[ix>=0]
    def mat(key):
        x=y[:,ii(key)].astype(float)
        return np.log2(.5+1.e6*x/unit[:,None])
    assert names.is_unique and np.asarray(unit).min()>0
    out={}
    for k,(pos,neg)in modules.items():
        p=mat(pos);n=mat(neg)
        if p.shape[1]+n.shape[1]==0:continue
        if whole and k=='GABA240_100':assert min(p.shape[1],n.shape[1])>=80
        if (len(pos)>0 and p.shape[1]<.5*len(pos))or(len(neg)>0 and n.shape[1]<.5*len(neg)):continue
        a=p.mean(1)if p.shape[1]else 0.
        b=n.mean(1)if n.shape[1]else 0.
        out[k]=a-b
    return out
def verify():
    mods=select_modules()
    print(mods.groupby(['modulo','sentido']).size().to_string(),flush=True)
    emit90('act_modulos',mods)
    for k,(a,b)in lists(mods).items():
        print(k,len(a),len(b),sorted(set(a+b)&set(PRIM)),flush=True)
    # Dos colecciones de células activadas y un control de ausencia de efecto de genes ajenos al índice.
    new=module_table()
    assert set(new.gen)==set(mods.gen)
    cols=pd.Index(sorted(set(new.gen)|set(STRESS)|set(PRIM)))
    z=np.ones((4,len(cols)))
    v=activity(z,cols,np.ones(4)*1000,lists(mods))
    z[:,cols.get_indexer(['VGF','SCG2'])]=1750
    w=activity(z,cols,np.ones(4)*1000,lists(mods))
    for k in v:np.testing.assert_array_equal(v[k],w[k])
if __name__=='__main__':verify()
