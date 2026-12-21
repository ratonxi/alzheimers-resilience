"""R8. Descomponer el efecto de grupos de constantes sin tratarlos como intervenciones médicas."""
from r8_reserva import *
import math
def dynamics(v,c,prm):
    sl=slice(4*c,4*c+4)
    d=dict(x_estudio=v['at_study'][:,sl,0].mean(1),x_consulta=v['xdcv_end_delay'][:,sl].mean(1),
           q_estudio=v['at_study'][:,sl,1].mean(1),q_consulta=v['qssv_end_delay'][:,sl].mean(1))
    u=v['signs'][:,sl,:].sum(1)
    need(np.array_equal(u[:,14],u[:,1]+u[:,2]+u[:,6]+u[:,7]),'Cambios sin signo')
    return d,u
def agg_signs(u):
    v=u.sum(0)
    return dict(registrado=(v[0]+v[5])>0,presentes=v[0],deprimidos_presentes=v[1],realzados_presentes=v[2],a_neg_pres=v[3],n_neg_pres=v[4],
       silenciosos=v[5],deprimidos_silenciosos=v[6],realzados_silenciosos=v[7],a_neg_sil=v[8],n_neg_sil=v[9],
       tope_sup=v[10],tope_inf=v[11],negativos_a_lector=v[12],lector=v[13],modificados=v[14],
       fraccion_neg_a=frac(v[3]+v[8],v[0]+v[5]),fraccion_neg_n=frac(v[4]+v[9],v[0]+v[5]),
       fraccion_topes=(v[10]+v[11])/v[14]if v[14]else None)
def frac(n,d):return n/d if d else None
def conduction(v,c,has_tag):
    a=v['audit'];n=len(a)
    for h in [-1,0,1,2]:
        if h==-1:ix=np.arange(4*c,4*c+4);pts=4800
        if h in [0,1]:ix=np.arange(16*c+8,16*c+24);ix=ix[(ix%4)//2==h];pts=6560
        if h==2:ix=np.r_[np.arange(4*c,4*c+4),np.arange(16*c+8,16*c+24)];pts=None
        x=a[:,ix,:];z=x.sum((0,1))
        m=n*140*(4*4800+16*6560 if h==2 else pts*len(ix))
        need(z[6]==z[8]+z[9],'Peso neto')
        if not has_tag:need(not np.any(x),'La lectura se desactiva sin plasticidad')
        for j in [0,1,2]:need(0<=z[j]<=m,'Integración')
        yield dict(fase={-1:'espera',0:'sin_apoyo',1:'con_apoyo',2:'total'}[h],registrado=has_tag,
             puntos=m if has_tag else 0,neg_a=z[0],neg_n=z[1],neg_combinada=z[2],ga_neg=z[0]/m if has_tag else None,
             gn_neg=z[1]/m if has_tag else None,ambas_neg_neta=z[2]/m if has_tag else None,
             minimo_a=x[...,3].min()if has_tag else None,minimo_n=x[...,4].min()if has_tag else None,
             aportes=z[5],peso_neg_a_previo=z[6],peso_neg_n_previo=z[7],a_sil_neg_previo=z[8],a_pre_neg_previo=z[9],
             prop_peso_neg_a=frac(z[6],z[5]),prop_peso_neg_n=frac(z[7],z[5]))
def record(root,out):
    alljobs=sum([jobs(s)for s in ('replica','factores','orden','signos')],[])
    need(len(set(alljobs))==len(alljobs),'Condiciones')
    data={};states={};phys=[];pre=[];trials=[];params={};choices=[];physall=[];src={}
    for job in alljobs:
        v,prm,op,mode=loadjob(root,job)
        params[job]=prm
        checks(v['inputs'],mode)
        if mode not in src:src[mode]=v['inputs']
        np.testing.assert_array_equal(src[mode],v['inputs'])
        choices.append(dict(condicion=job,calendario=mode,regla=op,**prm,dcv_efectivo=prm['dcv_scale']*prm['rph3a_girk_mult']))
        for c in range(2):
            keys=dict(condicion=job,corriente=CURRENTS[c],regla=op,calendario=mode)
            a,u=dynamics(v,c,prm)
            states[job,c]=a
            pre.append(dict(**keys,**{k:arr.mean()for k,arr in a.items()},**agg_signs(u)))
            phys.extend([dict(**keys,**row)for row in conduction(v,c,prm['eta_plast']>0)])
        physall.extend([dict(condicion=job,regla=op,calendario=mode,**row)for row in conduction_all(v,prm['eta_plast']>0)])
        if op>0:need(not np.any(v['audit'][:,:,:3]),'Conductancia con signo')
        for win,name in WINS.items():
            vals=maskwin(v,win)
            for (c,i),d in vals.items():
                trials.append(dict(condicion=job,ventana=name,corriente=CURRENTS[c],pregunta=HELP[i],**des(d)))
                if win=='sp_late':data[job,c,i]=paired(d)
        if job=='referencia':base=v
        if job in ('signo_no_negativo','sin_apoyo_post','sin_depresion','sin_ayuda_y_positivo'):
            for k in ('study_bins_in','study_bins_priv','at_study','tag_stats','signs'):np.testing.assert_array_equal(v[k],base[k])
        if job=='sin_apoyo_post':
            take=np.arange(32)%4<2
            for k in WINS:np.testing.assert_array_equal(v[k][:,:,take],base[k][:,:,take])
            np.testing.assert_array_equal(v['audit'][:,:8],base['audit'][:,:8])
    for key,allowed in [('solo_plasticidad',POST_TAGS),('solo_llenado',Q),('ambos',POST_TAGS+Q),
         ('p29',('rph3a_p_mult',)),('p29_reserva',('rph3a_p_mult','dcv_depl','tau_rec_dcv'))]:
        changed={k for k in params[key]if params[key][k]!=params['alterada'][k]}
        need(changed==set(allowed),'Factores '+key)
    for c in range(2):
        for j,j2 in [('solo_plasticidad','alterada'),('ambos','solo_llenado')]:
            for k in ('x_estudio','q_estudio'):np.testing.assert_array_equal(states[j,c][k],states[j2,c][k])
    primary=[];other=[]
    for c in range(2):
        for h in range(2):
            k=dict(corriente=CURRENTS[c],pregunta=HELP[h])
            def d(job):return data[job,c,h]
            r=d('referencia');y00=d('alterada');y01=d('solo_plasticidad');y10=d('solo_llenado');y11=d('ambos')
            for label,v,den in [('aplicar_suelo',d('signo_no_negativo')-r,4),('equilibrar_orden',d('equilibrada')-r,4),
                    ('retirar_cola',d('sin_apoyo_post')-r,4),('llenado',(y11-y01)+(y10-y00),8),
                    ('plasticidad',(y11-y10)+(y01-y00),8),('interaccion',y11-y10-y01+y00,4)]:
                if label=='retirar_cola'and h==0:
                    need((v==0).all(),'No varía sin apoyo')
                    continue
                primary.append(dict(**k,contraste=label,variable='margen_doble',**detail(v,den)))
            for job,ref in [('p29','alterada'),('p29_reserva','p29'),('descarga','p29_reserva'),('ambos','referencia'),
              ('sin_depresion','referencia'),('margen_sin_neg','equilibrada'),('margen_sin_neg','nula_sin_neg'),
              ('extremos_invertidos','referencia'),('equilibrada','nula')]:
                other.append(dict(**k,contraste=job,frente_a=ref,variable='margen_doble',**detail(d(job)-d(ref),4)))
        for job,ref,contr in [('p29','alterada','probabilidad'),('p29_reserva','p29','gasto_y_recarga')]:
            for key in ['x_consulta','x_estudio','q_estudio','q_consulta']:
                v=states[job,c][key]-states[ref,c][key]
                k=dict(corriente=CURRENTS[c],pregunta='previa',contraste=contr,variable=key,**detail(v,1,False))
                if key=='x_consulta':primary.append(k)
                else:other.append(dict(**k,frente_a=ref))
    tab=pd.DataFrame(primary)
    need(len(tab)==26,'Familia principal')
    tab['holm']=holm8(tab.p)
    print(tab[['corriente','pregunta','contraste','diferencia','li','ls','holm']].round(5).to_string(index=False),flush=True)
    for k,t in [('efectos',tab),('efectos_control',other),('corrientes',phys),('corrientes_media',physall),('factores',choices),('estados',pre),('tareas',trials)]:
        emit(pd.DataFrame(t),out,k)
def conduction_all(v,has_tag):
    a=v['audit']
    u={'audit':np.concatenate([a,np.concatenate((np.roll(a[:,:8],4,axis=1),np.roll(a[:,8:],16,axis=1)),axis=1)])}
    return conduction(u,0,has_tag)
if __name__=='__main__':record(*map(Path,sys.argv[1:3]))
