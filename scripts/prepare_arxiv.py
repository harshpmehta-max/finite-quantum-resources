"""Create one self-contained TeX upload ZIP per paper; no submission is performed."""
from pathlib import Path
import json,re,shutil,zipfile
ROOT=Path(__file__).resolve().parents[1]
def arguments(text, start, count=3):
    result=[];pos=start
    for _ in range(count):
        while text[pos].isspace():pos+=1
        if text[pos]!='{':raise ValueError('Expected braced title argument')
        depth=1;begin=pos+1;pos+=1
        while depth:
            if text[pos]=='{' and text[pos-1]!='\\':depth+=1
            if text[pos]=='}' and text[pos-1]!='\\':depth-=1
            pos+=1
        result.append(text[begin:pos-1])
    return result
names={'overview':'Master_Scientific_Overview','construct':'Paper_I_Construct','verify':'Paper_II_Verify','sustain':'Paper_III_Sustain'}
project=json.loads((ROOT/'metadata/project.json').read_text())
(ROOT/'submissions/arxiv').mkdir(parents=True,exist_ok=True)
(ROOT/'submissions/metadata').mkdir(parents=True,exist_ok=True)
for key,name in names.items():
    out=ROOT/'build/arxiv'/key;out.mkdir(parents=True,exist_ok=True)
    source=(ROOT/'papers/source'/(name+'.tex')).read_text()
    series,title,abstract=arguments(source,source.index('\\papertitle')+len('\\papertitle'))
    metadata={'title':title,'series_label':series,'author':project['author']['name'],
              'orcid':'https://orcid.org/'+project['author']['orcid'],
              'abstract_tex':abstract,'suggested_primary_category':'quant-ph (subject to author choice and moderation)',
              'license':'CC BY 4.0','arxiv_id':project['papers'][key]['arxiv_id'],
              'status':'Prepared local source package; not an arXiv submission',
              'comments':'Includes mathematical appendices; source mathematics and finite verification accompany the research package.'}
    if key=='overview':metadata['comments']='Scientific overview of the programme; companion research papers and source archive supplied separately.'
    (ROOT/'submissions/metadata'/(key+'.json')).write_text(json.dumps(metadata,indent=2,ensure_ascii=False)+'\n')
    (ROOT/'submissions/metadata'/(key+'.txt')).write_text('Title: '+title+'\nAuthor: '+metadata['author']+'\nORCID: '+metadata['orcid']+'\n\nAbstract:\n'+abstract+'\n\nSuggested comments:\n'+metadata['comments']+'\n\nLicense: CC BY 4.0\n',encoding='utf-8')
    figures=re.findall(r'\\includegraphics(?:\[[^]]*\])?\{\.\./figures/([^}]+)\}',source)
    source=source.replace('../figures/','figures/')
    (out/'main.tex').write_text(source)
    common=(ROOT/'papers/source/common.tex').read_text()
    # Standard TeX installations load these maps automatically.
    common=re.sub(r'^\\pdfmapfile\{[^}]+\}\s*\n','',common,flags=re.M)
    (out/'common.tex').write_text(common)
    shutil.copy2(ROOT/'papers/source/release_metadata.tex',out/'release_metadata.tex')
    for f in figures:
        (out/'figures').mkdir(exist_ok=True);shutil.copy2(ROOT/'papers/figures'/f,out/'figures'/f)
    target=ROOT/'submissions/arxiv'/(name+'_arXiv.zip')
    with zipfile.ZipFile(target,'w',zipfile.ZIP_DEFLATED,compresslevel=9) as z:
        for f in [out/'main.tex',out/'common.tex',out/'release_metadata.tex']+[out/'figures'/f for f in figures]:z.write(f,f.relative_to(out))
    print(target.relative_to(ROOT),len(figures),'figures')
