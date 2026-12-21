"""Regression, negative, and independent factorial tests. No network or GPU."""
import itertools,os,tempfile,unittest
from pathlib import Path
import numpy as np,pandas as pd
from scipy import stats
from plataforma75.circuit import cruce as seq
from plataforma75.circuit.tareas import windows,specs,validate,HZ,COUNT,RES
from plataforma75.vcell import multioma as om
from plataforma75.evidence import contexto as cx,documentos as doc

D=Path(__file__).parent
P=Path(os.environ.get('R75_CAJA',D/'calculo'))

class Factorial(unittest.TestCase):
    def test_base_con_interaccion(self):
        # Known main effects, higher-order interaction, and eye-catching control values.
        v=np.arange(64,dtype=float)*13;data={}
        for tag in seq.tasks():
            arm,q,t=tag.split('_')
            post=arm.startswith('posterior');release=arm.startswith('fusion')
            pos=arm.endswith('130');low=q=='q070';slow=t=='t80'
            y=v+low*8+slow*4+post*pos*3+release*pos*(10+low*6)
            data[tag]=y if not arm.startswith('control')else v+10**8
        est=seq.contrasts(data)
        for k,r in zip(seq.TESTS,[9.5,4,3,13,10,6],strict=True):
            np.testing.assert_array_equal(est[k],np.repeat(r,64))
        del data['fusion070_q070_t20']
        with self.assertRaises((ValueError,KeyError)):seq.contrasts(data)

    def test_contrastes_ortogonales(self):
        rng=np.random.default_rng(832)
        y={k:rng.integers(0,2,size=64).astype(bool) for k in seq.tasks()}
        actual=seq.contrasts(y)
        proof=np.zeros((6,64))
        for tag,t in y.items():
            a,q,h=tag.split('_')
            if a.startswith('control'):continue
            u=1 if q=='q070' else -1
            v=1 if h=='t80'else -1
            d=1 if a.endswith('130')else -1
            f=d*int(a.startswith('fusion')); p=d*int(a.startswith('posterior'))
            proof+=np.array([u/8,v/8,p/4,f/4,(f-p)/4,(f-p)*u/2])[:,None]*t
        np.testing.assert_array_equal(proof,np.stack([actual[k]for k in seq.TESTS]))

    def test_enumeracion_signos(self):
        weights=np.eye(64)
        for n in (0,1,7,10):
            x=np.zeros(64); x[:n]=np.array([1,-3,3,2,-1,1,2,-2,-1,-1][:n])/8.
            p=seq.effects(x,weights)
            alt=[abs(sum(a*b for a,b in zip(s,x)))>=abs(sum(x))for s in itertools.product((-1,1),repeat=n)]
            self.assertEqual(p['p_inversion'],np.mean(alt))
            self.assertEqual(p['p_signos'],stats.binomtest((x>0).sum(),n).pvalue if n else 1.)
        with self.assertRaises(ValueError):seq.effects(np.full(64,.13),weights)
        np.testing.assert_allclose(seq.holm([.007,.001,.04,.90,.04]),[.028,.005,.12,.90,.12])
        with self.assertRaises(ValueError):seq.holm([.01,np.nan])

    def test_empates_y_diferencias(self):
        a=np.zeros((6,8),int);b=a.copy()
        a[0,1]=1; b[0,0]=1
        a[1,0]=3; b[1,0]=1
        a[2,:2]=1; b[2,2:4]=4
        a[3,1]=3; b[3,2]=1
        a[4,3]=3; b[4,4]=2
        q=seq.measure(a,b)
        self.assertEqual(tuple(q[k].sum()for k in seq.READ),(2,2,1,1))
        self.assertEqual(tuple(q[k].sum()for k in ('cambio_empate','cambio_silencio','ambigua_empate','ambigua_silencio')),(1,1,1,1))
        zero=seq.cross_check(q,q)
        self.assertFalse(any(zero[k+'_diferencia'].any()for k in seq.READ))
        b[0,0]=0
        alt=seq.measure(a,b)
        self.assertEqual(seq.cross_check(q,alt)['ambas_especificas'].sum(),1)
        self.assertEqual(seq.cross_check(alt,q)['retiene_diferencia'].sum(),-1)

    def test_matriz_incompleta(self):
        with tempfile.TemporaryDirectory() as d:
            p=Path(d)
            with self.assertRaises(FileNotFoundError):seq.load(p,80000,'sana','par',False)
            self.assertIsNone(seq.load(p,80000,'sana','par',True))

    def test_reloj_historia_y_claves(self):
        tag='posterior130_q070_t20';params=specs()[tag];rows=[]
        for (window,l,h),trial,red in itertools.product(windows('par'),['cambio','distractor'],range(80000,80032)):
            row=dict(ventana=window,prueba=trial,red=red,inicio_ms=l/8,fin_ms=h/8,ruido=0,grupo=tag,modo='par',previa=0.,exc_total_hz=0.,
                    **{k:0 for k in HZ+COUNT+list(RES)},**params)
            rows.append(row)
        z=pd.DataFrame(rows)
        validate(z,80000,0,tag,'par',params)
        for key in ['inicio_ms','Q','n1','g_girk','previa','red','ruido']:
            y=z.copy();y.loc[0,key]+=1
            with self.assertRaises(ValueError,msg=key):validate(y,80000,0,tag,'par',params)

class Multiome(unittest.TestCase):
    def test_pares_y_ceros(self):
        x=pd.DataFrame(dict(person=[0]*7+[1]*4,loc=['L']*7+['I']*4,ad='A',assay='x',sub='y',
          both=[0,0,2,2,1,2,0,0,2,0,1],i=range(11),g=3000,u=10000,f=40000))
        x.loc[6,'g']=35000
        a,b=om.paired(x)
        self.assertEqual(set(a.i),{2,3})
        self.assertEqual(set(b.i),{0,1})
        self.assertEqual(a.person.nunique(),1)
        x.loc[1,'assay']='y'
        with self.assertRaises(ValueError):om.paired(x)

    def test_suma_y_media_no_se_confunden(self):
        t=pd.DataFrame(dict(i=[0,1,2],j=[2,0,1],u=[1000,9000,10000],peaks=[100,500,1200],person=[0,0,1]))
        y=np.array([[1.,2.],[1,1],[0.,0.]])
        x=np.log1p(y*10000./t.u.to_numpy()[:,None])
        v=np.zeros((3,4),int);v[0,0]=2;v[1,2]=1
        q=om.panels(t,y,x,v)
        np.testing.assert_array_equal(q['RNA_suma'],[[2.,3.],[0.,0.]])
        np.testing.assert_array_equal(q['RNA_log_correcto'],[x[:2].mean(0),x[-1]])
        np.testing.assert_allclose(q['ATAC_body_per10k_peaks'],[[20.,0.],[0.,0.]])
        np.testing.assert_allclose(q['ATAC_prom_per10k_peaks'],[[0.,0.],[1e4/1200,0.]])
        self.assertTrue(np.isnan(om.ratio(np.array([2.]),np.zeros(1))[0]))

    def test_spearman(self):
        r=np.random.default_rng(7).integers(0,5,size=(38,9));r[:,0]=0
        a=om.spearman(r)
        self.assertTrue(np.isnan(a[0]).all())
        for i,j in itertools.product(range(1,4),range(5)):
            self.assertAlmostEqual(a[i,j],stats.spearmanr(r[:,i],r[:,j+4]).statistic,13)

    def test_proteccion(self):
        for k in ['person','link','sample_id','Donor ID','i','j']:
            with self.assertRaises(ValueError):om.exported(pd.DataFrame({k:[1]}),D,'prohibido')

    def test_orden_definido_por_umi(self):
        y=om.exact_order(np.array([[1,0],[2,1],[9,0],[1,1]]),[3,6,27,6])
        self.assertEqual(len(np.unique(y[:3,0])),1)
        self.assertTrue(y[3,0]<y[2,0])
        self.assertEqual(y[1,1],y[3,1])
        for lib in ([1.,2.,3.,1.],[3.,5.5,27.,6.],[3,6,27,0.]):
            with self.assertRaises(ValueError):om.exact_order(np.array([[1,0],[2,1],[9,0],[1,1]]),lib)

    def test_csr_desorden_o_duplicado(self):
        import h5py
        with tempfile.TemporaryDirectory() as d:
            with h5py.File(Path(d)/'toy.h5','w') as f:
                g=f.create_group('X')
                g.attrs['encoding-type']='csr_matrix';g.attrs['shape']=[2,4]
                g['data']=[4.,1.,3.,9.]
                g['indices']=[3,0,2,0];g['indptr']=[0,2,4]
                np.testing.assert_array_equal(om.matrix(f,'X',0,2).toarray(),[[1.,0.,0.,4.],[9.,0.,3.,0.]])
                g['indices'][2]=0
                with self.assertRaises(ValueError):om.matrix(f,'X',0,2)

    def test_trayectorias_sinteticas(self):
        from plataforma75.vcell.trayectorias import allot,evaluate,G
        x=pd.DataFrame(dict(person=[0]*100+[1]*31,cl='Sst',r='ITG',i=range(131)))
        y=allot(x,60,'lineal')
        self.assertEqual(len(y),91)
        np.testing.assert_array_equal(y.iloc[:60].i,np.linspace(0,99,60,dtype=int))
        s=pd.DataFrame(np.ones((100,len(G))),columns=G)
        t=evaluate(s,np.arange(3000,3100),G)
        np.testing.assert_allclose(t.V,0)
        s['VGF']=10
        z=evaluate(s,np.arange(3000,3100),G)
        self.assertTrue(z.V.gt(0.).all())
        np.testing.assert_allclose(z.S,0,atol=1.e-14)
        np.testing.assert_allclose(z.G,z.V/3)

class Documents(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        rows=P/'ensayos'
        cls.x=pd.read_parquet(rows/'entrada.parquet')
        cls.t=pd.read_parquet(rows/'actividades.parquet')
        cls.l=pd.read_parquet(rows/'control_tres.parquet')
        cls.v=cx.mapread(cls.t)
        cls.z,cls.checks=cx.report(cls.x,cls.v,P)

    def test_ensayos(self):
        y=self.v
        keep=y[y.misma_clave&y.propia]
        self.assertEqual((len(y),y.assay.nunique(),len(keep),keep.clave_entrada.nunique(),keep.assay.nunique()),(134,91,32,16,14))
        self.assertEqual(set(keep.bomba),{'ABCB1'})
        self.assertTrue(y.uso_automatico.eq('NO').all())
        self.assertEqual(len(y[~y.misma_clave]),1)
        self.assertEqual((keep.relationship_type=='D').sum(),4)
        self.assertTrue(y.loc[~y.misma_clave,'control'].eq('MATERIAL_DIFERENTE').all())
        with self.assertRaises(ValueError):cx.mapread(pd.concat([self.t,self.t.iloc[:1]],ignore_index=True))
        with self.assertRaises(ValueError):cx.mapread(self.t[self.t.assay!='CHEMBL2077339'])
        with self.assertRaises(ValueError):cx.mapread(self.t.assign(bomba='ABCB1'))

    def test_evidencias(self):
        t=doc.study(self.z)
        self.assertEqual((len(t),t.clave_entrada.nunique(),t.url.nunique()),(52,23,34))
        x=doc.combine(self.z,self.v,t)
        self.assertTrue(x.exposicion_humana_validada_en_esta_revision.eq('UNKNOWN').all())
        self.assertTrue(x.uso_para_seleccion_automatica.eq('NO').all())
        self.assertTrue(self.z.equals(x[self.z.columns]))
        with self.assertRaises(ValueError):doc.study(self.z.assign(ABCB1_sustrato='UNKNOWN'))
        with self.assertRaises(ValueError):doc.combine(self.z.iloc[:-1],self.v,t)

    def test_etiqueta_en_dos_fuentes(self):
        a=cx.comparemid(self.v,D/'fuentes',self.l)
        self.assertTrue(a.coincidencia_local_y_web.all())
        self.assertEqual(a.incluido_en_las_452.sum(),1)
        self.assertEqual((a.atribucion_a_Pgp_por_autores=='NO_ATRIBUIDO').sum(),2)
        for k in ['documento','ensayo','material','anotacion','nombre','diana']:
            bad=self.l.copy();bad.loc[1,k]='OTRA'
            with self.assertRaises(ValueError,msg=k):cx.comparemid(self.v,D/'fuentes',bad)
        with self.assertRaises(ValueError):cx.comparemid(self.v,D/'fuentes',self.l.iloc[:-1])

    def test_columna_del_estudio(self):
        f=D/'res/r71_watanabe_comparacion.tsv'
        x=doc.watanabe(self.v,f)
        self.assertEqual(len(x),2)
        self.assertTrue(x.nearest_column.eq('L').all())
        rows=pd.read_csv(f,sep='\t')
        rows.loc[rows.activity.isin(x.activity_id),'nearest_column']='D'
        with tempfile.TemporaryDirectory() as d:
            p=Path(d)/'copia.tsv';rows.to_csv(p,sep='\t',index=False)
            with self.assertRaises(ValueError):doc.watanabe(self.v,p)


class Posiciones(unittest.TestCase):
    def test_fuera_y_centro(self):
        from plataforma75.vcell.localizacion import boundaries
        genome=pd.DataFrame([dict(gen=g,chrom='chr1',start=10000,end=13061,tss=13060)for g in om.G])
        w,d=boundaries(['chr1:7023-19489','chr1:20200-20800','chr2:12000-13000'],genome)
        self.assertEqual(list(w['VGF','TSS500']),[0])
        self.assertEqual(list(w['VGF','contiene_gen']),[0])
        self.assertEqual(list(w['VGF','interior']),[])
        self.assertEqual(list(w['VGF','amplia_sin_solapar_gen']),[1])
        self.assertEqual(d.query("gen=='VGF'and region=='TSS500'").max_bp.iloc[0],12466)
    def test_inicio_solapado_sin_centro_y_sin_pico(self):
        from plataforma75.vcell.localizacion import boundaries
        genome=pd.DataFrame([dict(gen=g,chrom='chr1',start=1054,end=110000,tss=1054)for g in om.G])
        w,d=boundaries(['chr1:0-12476'],genome)
        self.assertEqual(list(w['RPH3A','solapa_TSS']),[0])
        self.assertEqual(len(w['RPH3A','TSS2000']),0)
        self.assertTrue(d[d.region.eq('TSS2000')].min_bp.isna().all())
        with self.assertRaises(ValueError):boundaries(['chr1:12476-0'],genome)
    def test_ajuste_sin_los_dos_selectores(self):
        from plataforma75.vcell.localizacion import correct
        r=pd.read_csv(D/'res/r75_multioma.tsv',sep='\t')
        k=correct(r);r.loc[r.gen.isin(['SST','VGF']),'p']=.999999
        pd.testing.assert_frame_equal(k,correct(r))
        self.assertEqual(len(k),180)
        self.assertEqual(set(k.loc[k.holm180<.05,'gen']),{'SCG2'})
        x=pd.concat([k.iloc[:-1],k.iloc[:1]],ignore_index=True)
        with self.assertRaises(ValueError):correct(x)
    def test_conteos_y_proporciones(self):
        a=pd.read_csv(D/'res/r75_ventanas.tsv',sep='\t')
        z=a[a.gen.eq('VGF')].set_index(['estrato','region'])
        for name in om.STRATA:
            b=z.loc[name]
            for k in ('observados_cero','observados_ambos','cero','ambos'):
                self.assertAlmostEqual(b.loc['amplia',k],b.loc['solo_fuera_del_gen',k]+b.loc['solapa_gen',k],10)
        self.assertTrue(a[a.soporte=='NINGUN_INTERVALO'][['p','delta','ambos','cero']].isna().all().all())

if __name__=='__main__':unittest.main()
