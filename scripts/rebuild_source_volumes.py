"""Rebuild the supplied supporting TeX volumes. This is a typesetting check only."""
from pathlib import Path
import concurrent.futures,csv,hashlib,json,subprocess
ROOT=Path(__file__).resolve().parents[1]
OUT=ROOT/'build/source-volume-logs';OUT.mkdir(parents=True,exist_ok=True)
def build(s):
    tex=ROOT/s['main_tex'];logs=[]
    # A temporary name prevents replacing an existing PDF on failed compilation.
    for _ in range(3):
        maps=''.join('\\pdfmapfile{+'+name+'}' for name in ['lm.map','cm.map','symbols.map','rsfs.map','euler.map','cm-super-ts1.map'] if subprocess.run(['kpsewhich',name],stdout=subprocess.PIPE).stdout.strip())
        # Latin Modern supplies the TS1 glyphs used by M1 on minimal TeX systems.
        # This changes only font selection, not the retained source or mathematics.
        fonts='\\RequirePackage{lmodern}' if s['id']=='M1' else ''
        r=subprocess.run(['pdflatex','-interaction=nonstopmode','-halt-on-error','-jobname=source_volume_build',maps+fonts+'\\input{'+tex.name+'}'],cwd=tex.parent,stdout=subprocess.PIPE,stderr=subprocess.STDOUT,text=True,timeout=180)
        logs.append(r.stdout)
        if r.returncode:break
    (OUT/(s['id']+'.txt')).write_text('\n'.join(logs))
    result={'id':s['id'],'compiled':r.returncode==0,'scope':'typesetting only; statement qualifications unchanged'}
    if r.returncode==0:
        pdf=tex.parent/'source_volume_build.pdf';(ROOT/s['main_pdf']).write_bytes(pdf.read_bytes())
        result['unresolved_reference_warning']='There were undefined references' in logs[-1]
    else:result['last_output']=logs[-1][-1000:]
    print(s['id'], 'compiled' if r.returncode==0 else 'retained supplied PDF',flush=True)
    return result
if __name__=='__main__':
    volumes=json.loads((ROOT/'metadata/source_volumes.json').read_text())
    with concurrent.futures.ThreadPoolExecutor(max_workers=3) as pool:results=list(pool.map(build,volumes))
    manifest=ROOT/'metadata/source_file_manifest.csv'
    with manifest.open(encoding='utf-8',newline='') as f:
        reader=csv.DictReader(f);fields=reader.fieldnames;rows=list(reader)
    rebuilt={s['main_pdf'] for s,r in zip(volumes,results) if r['compiled']}
    for row in rows:
        if row['repository_path'] in rebuilt:
            data=(ROOT/row['repository_path']).read_bytes()
            row['repository_sha256']=hashlib.sha256(data).hexdigest()
            row['repository_bytes']=str(len(data))
            row['treatment']='rebuilt from retained TeX after editorial normalization; mathematical scope unchanged'
    with manifest.open('w',encoding='utf-8',newline='') as f:
        writer=csv.DictWriter(f,fieldnames=fields);writer.writeheader();writer.writerows(rows)
    (ROOT/'reproduction/reports/source_volume_builds.json').write_text(json.dumps(results,indent=2)+'\n')
    print(json.dumps(results,indent=2))
