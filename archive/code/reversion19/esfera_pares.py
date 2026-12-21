"""Método independiente para todos los intercambios binarios de n participantes.
Cada patrón es un conjunto de signos esperados, con comodines para desacuerdos.
El programa conserva explícitamente ambos sentidos. No requiere información clínica.
"""
import numpy as np
from itertools import product
class Cubo:
    def __init__(self,n=28,loss=4):
        assert 6<=n<=30 and 0<=loss<=4
        self.n=n;self.loss=loss;self.last=(1<<n)-1
        self.size=1<<(n-6)
        self.states=np.zeros((loss+1,self.size),np.uint64)
        self.pos=(np.uint64(1)<<np.arange(64,dtype=np.uint64))
    def mark(self,i,u):
        # Los 64 escenarios de menor orden de cada bloque ocupan los 64 bits de un entero.
        u=u.astype(np.uint32)
        np.bitwise_or.at(self.states[i],u>>6,self.pos[u&63])
    def insert(self,sign,void,nmiss):
        for i in range(self.loss+1):
            where=nmiss==i
            if not where.any():continue
            u=sign[where].astype(np.uint32)
            v=void[where].astype(np.uint32)
            assert np.all((u&v)==0)
            exp=[u]
            for _ in range(i):
                assert np.all(v)
                swap=v&(~v+np.uint32(1))
                exp+=[a|swap for a in exp]
                v^=swap
            assert np.all(v==0)
            z=np.concatenate(exp)
            self.mark(i,z)
            self.mark(i,z^np.uint32(self.last))
    def cumulative(self):
        for i in range(self.loss):
            old=self.states[i]
            new=self.states[i+1]
            new|=old
            # Todas las coincidencias que cambian exactamente uno de los seis bits inferiores.
            for k in range(6):
                step=1<<k
                m=np.uint64(sum(((j&step)==0)<<j for j in range(64)))
                new|=((old&m)<<np.uint64(step))|((old&~m)>>np.uint64(step))
            # Las que cambian uno de los bits superiores intercambian bloques completos.
            for k in range(6,self.n):
                step=1<<(k-6)
                a=old.reshape(-1,2,step);b=new.reshape(-1,2,step)
                b[:,0,:]|=a[:,1,:];b[:,1,:]|=a[:,0,:]
        return self.states
def count(s):
    if hasattr(np,'bitwise_count'):return int(np.bitwise_count(s).sum())
    return int(np.unpackbits(s.view(np.uint8)).sum())
def check():
    rng=np.random.default_rng(4339)
    tested=0
    for n in range(6,13):
        for rep in range(6):
            w=rng.choice([-1,0,1],(rep*4+1,n),p=[.44,.12,.44])
            q=(w>0).astype(np.int32)@(2**np.arange(n))
            miss=(w==0).astype(np.int32)@(2**np.arange(n))
            h=Cubo(n)
            h.insert(q,miss,(w==0).sum(axis=1))
            cases=h.cumulative()
            signs=np.array(list(product([-1,1],repeat=n)))[:,::-1]
            maxima=np.zeros(len(signs),int)
            for v in w:
                maxima=np.maximum(maxima,np.maximum((signs==v).sum(axis=1),(signs==-v).sum(axis=1)))
            for i in range(5):
                assert np.array_equal(np.unpackbits(cases[i].view(np.uint8),bitorder='little'),maxima>=n-i)
                assert count(cases[i])==(maxima>=n-i).sum()
                tested+=1
    print('controles de la distribución exacta',tested,flush=True)
if __name__=='__main__':check()
