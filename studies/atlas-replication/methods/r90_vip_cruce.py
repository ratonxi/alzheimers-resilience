"""Conjunción de dos atlas por estadio. Emitir solo cifras por gen y clase."""
from r90_vip_genes import *
def registry():
    q=pd.read_csv(OUT90/'r90_vip_transcriptoma.tsv',sep='\t',keep_default_na=False)
    assert len(q)==421036
    cols=['gen','tipo','fase']
    t=q[q.lado.eq('sea')].merge(q[q.lado.eq('rna')],on=cols,suffixes=('_s','_l'),validate='one_to_one')
    t['mismo_signo']=t.b_s*t.b_l>0
    t['conj']=np.where(t.mismo_signo,np.maximum(t.p_s,t.p_l),1.)
    t['conj_dos']=stats.false_discovery_control(t.conj.to_numpy())
    rows=[];tests=[]
    for phase,g in t.groupby('fase',sort=True):
        u=g.copy()
        u['conj_bh']=stats.false_discovery_control(g.conj.to_numpy())
        u['rango']=stats.rankdata(u.conj,method='min').astype(int)
        both=u.bh_s.lt(.05)&u.bh_l.lt(.05)
        rows.append(dict(fase=phase,n=len(u),concordantes=u.mismo_signo.sum(),pasa_local_ambos=both.sum(),
                  concordantes_locales=(both&u.mismo_signo).sum(),pasa_conjunta=u.conj_bh.lt(.05).sum(),menor_bh=u.conj_bh.min(),
                  menor_bh_dos=u.conj_dos.min(),n_union=len(q),n_pares=len(t)))
        z=u[u.gen.isin(['VGF','SCG2','CCNT2-AS1','CCNT2','LGI2','UNC13A'])|both|u.rango.le(10)]
        tests.append(z.drop(columns=['lado_s','lado_l']).sort_values('rango'))
    both=pd.concat(tests,ignore_index=True)
    for k in ['s','l']:
        for name in ['b','t']:
            cc='puesto_'+name+'_'+k
            assert cc in both
    emit90('vip_conjuncion',both)
    emit90('vip_familias',rows)
    print(pd.DataFrame(rows).to_string(index=False),flush=True)
    print(both[both.fase.eq('avanzada')&both.tipo.eq('VIP')][['gen','rango','b_s','p_s','b_l','p_l','conj_bh']].round(6).to_string(index=False),flush=True)
if __name__=='__main__':registry()
