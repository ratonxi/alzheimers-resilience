"""Eight groups, irregular time and two distinct questions after an unchanged delay. CPU only."""
from types import FunctionType
import r74_enlace as ref
from r74_enlace import a,b,os,math,np,pd,sys,time,hist,change,STATES,ast,Path,torch,T0,START,END,PROBE
ROOT=b.F/'ocho'
LOCK=(94000,95000)
def adapt(s,x,y):
    s=change(s,x,y)
    if x!='    registro={}':return s
    s=change(s,"net['pulsos'][(t-1200)//128]","net['pulsos'][(t-1200)//8]")
    s=change(s,"    for t in range(prm['desde'],n_steps):",'''    track=prm['desde']==0
    if track:
        buf=torch.zeros((B,N_E,2,3))
        ms=torch.zeros((B,1294,8,2,3))
    for t in range(prm['desde'],n_steps):
        if track and t<10352 and t%8==0:buf.zero_()''')
    s=change(s,'            sf = spe.float()', '''            sf=spe.float()
            if track and t<10352:buf[:,:,:,0]+=sf''')
    s=change(s,'        s_na *= d_na','''        s_na *= d_na
        if track and t<10352:
            buf[:,:,:,1]+=Vd
            buf[:,:,:,2]+=ga
            if t%8==7:
                z=torch.bmm(net['priv_masks'],buf.reshape(B,N_E,6)).reshape(B,8,2,3)
                ms[:,t//8]=z''')
    return change(s,'    registro={}', '''    if track:prm['registro']=ms
    registro={}''')
def init():return FunctionType(ref.init.__code__,dict(ref.init.__globals__,change=adapt))()
def stimulus(seed):
    # All public group indices in the saved traces are in physical order 0...7. The split is private to the generator.
    g=np.random.default_rng(seed+7571581)
    groups=g.permutation(8)
    keys=groups[:4];values=groups[4:]
    durations=np.r_[16,g.permutation([8,12,12,20,20,24]),16]
    assert durations.sum()==128
    start,last=g.permutation([1,3])
    middle=g.permutation([0,0,0,0,1,3])
    order=g.permutation([0,2])
    series=np.zeros((2,8,544),dtype=np.uint8)
    series[:,:,:16]=1;series[:,:,-16:]=1
    pos=16
    for d,kind in zip(durations,[start,*middle,last],strict=True):
        for i in g.permutation(4):
            for h in range(2):
                v=values[(i+(kind or order[h]))%4]
                series[h,[keys[i],v],pos:pos+d]=1
            pos+=d
    assert pos==528 and (series.sum(-1)==160).all()
    assert np.array_equal(series[0,:,:80],series[1,:,:80])
    assert np.array_equal(series[0,:,-80:],series[1,:,-80:])
    assert np.array_equal(series[0,keys],series[1,keys])
    assert np.all(series[:,:,16:-16].sum(1)==2)
    truth=np.zeros((2,8),int)
    for h in (0,1):
        for i,k in enumerate(keys):
            j=values[(i+order[h])%4]
            truth[h,k]=j;truth[h,j]=k
    test=np.array([g.choice(keys),g.choice(values)])
    assert np.all(truth[0]!=truth[1]) and (truth[0,test[0]]!=test[0])
    return series,test,truth,durations
def check_physical(bits):
    # Read the maximum directly from delivered current over the 512 central milliseconds.
    z=bits[...,16:-16].astype('int64')
    assert np.all(z.sum(-1)==128) and np.all(z.sum(-2)==2)
    W=z@z.swapaxes(-2,-1)
    W[...,np.arange(8),np.arange(8)]=0
    a=np.sort(W,axis=-1)
    assert a[...,-1].min()>=52 and a[...,-2].max()<=40
    assert (np.count_nonzero(W,axis=-1)==3).all()
    y=W.argmax(axis=-1)
    assert np.all(np.take_along_axis(y,y,axis=-1)==np.arange(8))
    return y
def prepare(n):
    B=n['B'];assert B==32
    read=np.zeros((B,8,400),np.float32)
    test=np.zeros((2,B,400,2),np.float32)
    train=np.zeros((544,B,400,2),np.float32)
    meta=[]
    for j,key in enumerate(n['seeds']):
        rng=np.random.default_rng(key+951153)
        idx=np.random.default_rng(key).permutation(400)
        out=rng.permutation(idx[320:])
        sets=np.stack([rng.permutation(idx[35*k:35*k+35])for k in range(8)])
        assert np.all(n['patterns'][j,np.arange(8)[:,None],sets].numpy()==1)
        assert not n['patterns'][j,:,out].any()
        series,ask,y,d=stimulus(key)
        for k,r in enumerate(sets):
            read[j,k,r[24:]]=1
            train[:,j,r[:16],:]=series[:,k,:].T[:,None,:]
        train[:,j,out[:4],:]=1
        for a,k in enumerate(ask):
            test[a,j,sets[k,16:24],:]=1
            test[a,j,out[4:8],:]=1
        actual=train[:,j][:,sets[:,:16],:].sum(2).transpose(2,1,0)
        assert np.array_equal(actual,16*series)
        recovered=check_physical(actual//16)
        assert np.array_equal(recovered,y)
        meta.append([series,ask,y,d])
    assert np.all(test.sum(2)==12) and np.all(read.sum(2)==11)
    assert np.all(train[16:-16].sum(2)==36)and np.all(train[:16].sum(2)==132)and np.all(train[-16:].sum(2)==132)
    assert np.max(train.max(0)+test.max(0)+read.sum(1)[...,None])==1
    assert np.array_equal(test[:,:,:,0],test[:,:,:,1])
    n['priv_masks']=torch.from_numpy(read)
    n['mitades']=n['priv_masks']
    n['pulsos']=torch.from_numpy(train*820.)
    return list(map(np.stack,zip(*meta,strict=True))),torch.from_numpy(test)
def one(g,n,seed,ci,check=False):
    (bits,ask,truth,d),test=prepare(n)
    out=ROOT/f'ocho_{seed}_{ci}.npz'
    temp=out.with_suffix('.nuevo.npz')
    if out.exists():
        with np.load(out,allow_pickle=False) as t:
            for k,x in [('bits',bits),('preguntas',ask),('objetivos',truth),('anchos',d)]:assert np.array_equal(x,t[k])
        return
    def run(j,start=None):
        n['test']=test[j]
        p=dict(a.config()[0]['cambio'],ventanas=PROBE,control='original',desde=0 if start is None else T0,hasta=T0+6800,actual=None)
        if start is not None:p['entrada']=[v.clone()for v in start]
        if check:p.update(hasta=1224,ventanas=[('prueba',0,1224)])
        res=g['simulate_paired_arm_chunk'](n,p,'sust',ci)
        if check:return p,None
        counts=p['conteos']
        assert np.all(counts>=0)and np.array_equal(counts,np.rint(counts))and counts.shape==(32,3,8,2)
        assert np.array_equal(np.stack([res['lectura'][k][0]for k,_,_ in PROBE],axis=1),counts)
        if start is not None:assert all(torch.equal(x,y)for x,y in zip(p['captura'],start,strict=True))
        return p,counts.transpose(0,3,1,2).astype(int)
    original,first=run(0)
    if check:
        assert original['registro'].shape==(32,1294,8,2,3) and np.isfinite(original['registro'].numpy()).all()
        return
    states=original['captura'];assert len(states)==25
    mirror,second=run(1,states)
    if ci in [200,210]:
        r,repeat=run(0,states)
        assert np.array_equal(first,repeat) and np.array_equal(original['actual'],r['actual'])
    ms=original['registro'].numpy().transpose(0,3,2,4,1).copy()
    assert np.isfinite(ms).all() and (ms[:,:,:,2,:]>=0).all()
    assert np.array_equal(ms[:,:,:,0,:],np.rint(ms[:,:,:,0,:]))
    ms[:,:,:,1:,:]/=88
    assert (ms[:,:,:,1,:]>=-85.001).all()and(ms[:,:,:,1,:]<=35.001).all()
    output=np.stack([first,second],axis=2)
    assert output.shape==(32,2,2,3,8)
    np.savez_compressed(temp,semillas=n['seeds'],bits=bits,preguntas=ask,objetivos=truth,anchos=d,
        respuestas=output,senales=ms,repeticion=ci in [200,210],
        **{v:q.numpy()for v,q in zip(STATES+['rng'],states,strict=True)})
    temp.replace(out)
def main(seed,options):
    assert seed in LOCK and options in [[],['prueba'],['0'],['1']]
    ROOT.mkdir(exist_ok=True,parents=True)
    g=init();net=g['build_architectures'](list(range(seed,seed+64)))
    for i in range(2):
        if options and options[0]in ['0','1']and int(options[0])!=i:continue
        n=g['slice_arch'](net,i*32,i*32+32);ci=200+(seed-94000)//100+i
        start=time.monotonic();print('Inicio',seed,ci,flush=True)
        if options==['prueba'] and i==1:prepare(n)
        else:one(g,n,seed,ci,options==['prueba'])
        print('Hecho',seed,ci,round(time.monotonic()-start,1),'s',flush=True)
if __name__=='__main__':main(int(sys.argv[1]),sys.argv[2:])
