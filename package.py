from pathlib import Path
import zipfile,html,json
b=Path(__file__).resolve().parent
out=['<!DOCTYPE html><meta charset="utf-8"><title>Jet lab validation</title><style>body{max-width:950px;margin:40px auto;padding:0 20px;color:#17384a;font:16px/1.55 system-ui}h2{color:#007569;margin-top:32px}table{border-collapse:collapse;font-size:14px}th,td{padding:9px;border-bottom:1px solid #ccc}img{width:100%}</style>']
table=False
for line in (b/'Validation.md').read_text(encoding='utf8').splitlines():
    x=html.escape(line)
    if table and not x.startswith('|'):
        out.append('</table>');table=False
    if x.startswith('|'):
        if x.startswith('|---'):continue
        if not table:out.append('<table>')
        tag='td' if table else 'th'
        out.append('<tr>'+''.join(f'<{tag}>{v}</{tag}>' for v in x.split('|')[1:-1])+'</tr>')
        table=True
    elif x.startswith('# '):out.append('<h1>'+x[2:]+'</h1>')
    elif x.startswith('## '):out.append('<h2>'+x[3:]+'</h2>')
    elif x:out.append('<p>'+x.replace('**','')+'</p>')
import base64
for name in ['Force_curves','Pressure_5gpm']:
    out.append('<img alt="'+name+'" src="data:image/png;base64,'+base64.b64encode((b/(name+'.png')).read_bytes()).decode()+'">')
(b/'Validation.html').write_text('\n'.join(out),encoding='utf8')
dest=b.parent/'JetLab_surrogate.zip'
with zipfile.ZipFile(dest,'w',zipfile.ZIP_DEFLATED) as z:
    for p in b.iterdir():
        if p.is_file() and p.name not in ['preview.py','field_inventory.json']:
            z.write(p,p.name)
with zipfile.ZipFile(dest) as z:
    assert z.testzip() is None
    print(z.namelist(),dest.stat().st_size)
