"""Solape de inicios canónicos y alternativos. Coordenadas de una base convertidas a BED."""
from r84_liu import *
def go():
    t=table('ld_18_transcritos')
    reg=t[t.gen.isin(['VGF','ATP8B1','NEDD4L'])][['gen','tss','chr']].drop_duplicates().copy()
    reg['canonico']=reg.tss.isin(t[t.canonico.eq(1)].tss)
    reg['plan']=False
    reg=pd.concat([reg,pd.DataFrame([dict(gen='VGF',tss=101165568,chr='chr7',canonico=False,plan=True)])],ignore_index=True)
    reg['lo']=reg.tss-1;reg['hi']=reg.tss
    marker=table('ld_18_anotacion')
    anchors={rs:int(marker.loc[marker.clave.eq(rs),'pos'].iloc[0])for rs in ['rs2571244','rs2571221','rs2571218','rs2437035']}
    batches=[]
    for _,f in tabfiles(table('liu_fuentes'),'03'):
        d=intervals(f)
        z=pd.concat([reg,nearest(reg,d)],axis=1)
        z['clase']=f.stem
        for rs,pos in anchors.items():z[rs]=z.chr.eq('chr18')&z.izquierda.lt(pos)&z.derecha.ge(pos)
        batches.append(z)
    q=pd.concat(batches,ignore_index=True)
    emit(OUT,'ld_18_inicio',q)
    sub=q[q.gen.eq('VGF')].pivot(index='clase',columns='tss',values='solape')
    a=sub[101165568];b=sub[101165569]
    print('VGF',a.sum(),b.sum(),'cambios',a.ne(b).sum(),flush=True)
    print(q[q.clase.eq('Union_PeakSet')&(q.canonico|q.plan|q.tss.eq(57803560))][['gen','tss','izquierda','derecha','solape','rs2437035']].to_string(index=False),flush=True)
    v=q[q.gen.eq('ATP8B1')&q.canonico]
    print('Consenso inicio',len(v),int(v.solape.sum()),int((v.solape&v.rs2437035).sum()),flush=True)
if __name__=='__main__':go()
