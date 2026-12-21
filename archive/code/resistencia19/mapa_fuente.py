from mapa_segundo import *
t=read(R/'pmc_abierta.tsv');row=t[t.clave.str.contains('41467_2025_65350_MOESM6')].iloc[0]
with zipfile.ZipFile(Remote(row)) as f:
 with f.open('xl/worksheets/sheet9.xml') as r:
  data=r.read(4800)
  print(re.findall(b'<dimension.*?>',data),flush=True)
 with zipfile.ZipFile(NBB) as old:
  print('suplemento',re.findall(b'<dimension.*?>',old.open('xl/worksheets/sheet13.xml').read(4800)))
