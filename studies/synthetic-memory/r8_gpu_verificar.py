"""Reanalizar resultados sin invocar Colab ni descargar nada."""
from r8_kit import *
def verify_gpu(dest,no_cpu=False):
    files=check()
    dest=prepare(dest)
    import torch
    torch.set_num_threads(1)
    import r8_gpu_analisis as g
    import r8_gpu_independiente as v
    import r82_leer as e
    import r83_leer as f
    a=HERE/'datos/gpu'
    b=HERE/'datos/otro'
    c=HERE/'datos/umbral'
    g.process(a,dest)
    v.all_design(a,dest)
    e.summarize(b,dest)
    f.run_read(c,dest)
    expected={Path(i).name for i in files if i.startswith('res/')and i.endswith('.tsv')}
    if no_cpu:
        expected-={'r8_gpu_CPU.tsv','r8_gpu_permutaciones.tsv','r8_leer_CPU.tsv','r8_umbral_CPU.tsv','r8_gpu_completa.tsv'}
    else:
        g.check_cpu(a,dest)
        v.check_permutation(dest)
        e.sample(b,dest)
        f.cpu_check(c,dest)
        if 'r8_gpu_completa.tsv'in expected:v.full_compare(a,dest,HERE/'datos/gpu_cpu')
    audit(dest,files,expected)
if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('--salida',type=Path)
    ap.add_argument('--solo-tablas',action='store_true')
    a=ap.parse_args()
    if a.salida is None:check()
    else:verify_gpu(a.salida,a.solo_tablas)
