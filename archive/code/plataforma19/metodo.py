from pathlib import Path
import csv,markdown,re
d=Path(__file__).parent.resolve()
def read(n):
 with (d/'res'/(n+'.tsv')).open(encoding='utf-8-sig') as f:return list(csv.DictReader(f,delimiter='\t'))
def f(n,dec=3,sign=False):
 return (('{}{:.%df}'%dec).format('+' if sign and float(n)>0 else '',float(n))).replace('.',',').replace('-','−')
pairs=read('pares')
dens=read('denominador')
pr=[]
for t in ['Sst','Pvalb','Vip']:
 g={r['muestra']:r for r in pairs if r['par']=='nucleos_cortes' and r['tipo']==t and r['denominador']=='N'}
 rd=next(r for r in dens if r['tipo']==t and r['medida']=='tipo_por_area' and r['grupo']=='todos')
 fr=lambda x:f(x,2,True)
 h=g['todos']
 pr.append('| '+' | '.join([t,fr(h['rho']),fr(h['inf'])+' a '+fr(h['sup']),fr(g['elegibles']['rho']),fr(rd['rho'])])+' |')
ml=[]
bases={'media':'Media','basico':'Básica','ampliado':'Ampliada'}
blocks={'media':'—','referencia':'—','Sst':'Proporción Sst','sin_clase':'Fracción sin clase','18_fracciones':'Composición de 18 subclases','ARN_global':'ARN de L2/3 IT','Sst_ARN':'Proporción Sst y ARN de L2/3 IT'}
for r in read('modelos'):
 ml.append('| '+' | '.join([bases[r['base']],blocks[r['modelo']],f(r['MAE'],5),f(r['RMSE'],5),f(r['R2'])])+' |')
md=(d/'metodo_plantilla.md').read_text(encoding='utf-8-sig')
md=md.replace('@@PARES@@','\n'.join(pr)).replace('@@MODELOS@@','\n'.join(ml))
(d/'LEEME.md').write_text(md,encoding='utf8')
body=markdown.markdown(md,extensions=['tables'])
body=re.sub(r'href="(?!https?://)', 'href="../work/plataforma19/',body)
body=body.replace('<table>','<div class="twrap"><table>').replace('</table>','</table></div>')
css=(d/'estilo.css').read_text(encoding='utf-8-sig')
file=d.parents[1]/'outputs'/'Metodo_plataforma_20261219.html'
file.write_text(f'<!doctype html><html lang="es"><meta charset="utf-8"><meta name="viewport" content="width=device-width, initial-scale=1"><title>Métodos · Plataforma de resiliencia</title><style>{css}</style><body><nav><div class="wrap"><a href="Plataforma_resiliencia_20261219.html">← Volver a la propuesta</a><a href="Plataforma_resiliencia_20261219.html#ausencias">Explorar la selección</a></div></nav><main class="wrap method">{body}</main></body></html>',encoding='utf8')
print(file)
