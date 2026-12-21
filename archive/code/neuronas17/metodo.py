from pathlib import Path
import markdown,re
d=Path(__file__).parent.resolve()
body=markdown.markdown((d/'LEEME.md').read_text(encoding='utf-8-sig'))
body=re.sub(r'href="(?!https?://)', 'href="../work/neuronas17/',body)
css=(d/'estilo.css').read_text(encoding='utf-8-sig')
f=d.parents[1]/'outputs'/'Metodo_neuronas_20261217.html'
f.write_text(f'<!doctype html><html lang="es"><meta charset="utf-8"><meta name="viewport" content="width=device-width, initial-scale=1"><title>Método y reproducibilidad · Seattle</title><style>{css}</style><body><nav><div class="wrap"><a href="Neuronas_Seattle_20261217.html">← Volver al estudio</a><a href="Neuronas_Seattle_20261217.html#genes">Consultar genes</a></div></nav><main class="wrap method">{body}</main></body></html>',encoding='utf8')
