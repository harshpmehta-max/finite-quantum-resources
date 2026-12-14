"""Build the searchable compendium, source-reading maps and printable index.

Registered statements and qualifications are copied from the supplied catalogue.
This is an editorial/indexing build, not automatic proof verification.
"""
from pathlib import Path
from collections import Counter
import csv,html,io,json,re
import fitz
from reportlab.platypus import SimpleDocTemplate,Paragraph,Spacer,PageBreak,Table,TableStyle,KeepTogether
from reportlab.lib.styles import ParagraphStyle
from reportlab.lib import colors
from reportlab.lib.pagesizes import A4
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont

ROOT=Path(__file__).resolve().parents[1];OUT=ROOT/'compendium';OUT.mkdir(exist_ok=True)
def readcsv(name):return list(csv.DictReader((ROOT/'catalogue'/name).open(encoding='utf-8-sig',newline='')))
families=readcsv('families.csv');records=readcsv('results.csv');sources=json.loads((ROOT/'metadata/source_volumes.json').read_text())
project=json.loads((ROOT/'metadata/project.json').read_text());counts=Counter(r['manuscript'] for r in records)
source_by_id={s['id']:s for s in sources}
assert len(records)==457 and len(families)==55
assert len({r['unique_record_id'] for r in records})==456
def safe(s):return html.escape(str(s),quote=True)
def fmt(s):return safe(s).replace('\n','<br/>')
def relsource(p):return '../'+p
def rec_card(r):
    fields=[('Scientific role',r['family_capability']),('Decision informed',r['decision_context']),('Original proof assessment',r['entry_proof_status']),('Standalone assessment',r['standalone_status']),('Certificate assessment',r['certificate_status']),('Conditions to preserve',r['conditions_to_preserve']),('Missing clauses',r['missing_clauses']),('Required action',r['required_action']),('Completion actions',r['completion_action_ids']),('Literature note',r['literature_issue']),('Printed-paper location',r['named_statement_locations'])]
    source=r['source_file'];links=f'<a href="{safe(relsource(source))}">Source TeX</a> · <a href="{safe(relsource(source_by_id[r["manuscript"]]["main_pdf"]))}">Typeset source volume</a>'
    return '<details class="record" data-search="'+safe(' '.join(str(v) for v in r.values()).lower())+'" data-m="'+r['manuscript']+'"><summary><b>'+safe(r['entry_id'])+'</b> · '+safe(r['original_statement'])+'</summary><p class="meta">'+safe(r['manuscript'])+' · '+safe(r['curated_document'])+' · distinct-record key '+safe(r['unique_record_id'])+'</p>'+''.join('<h4>'+title+'</h4><p>'+fmt(value)+'</p>' for title,value in fields if value)+'<p>'+links+' · original line(s) '+safe(r['source_lines'])+' · label(s) '+safe(r['latex_labels'])+'</p></details>'
family_html=[]
for i,f in enumerate(families,1):
    body=''.join('<h4>'+label+'</h4><p>'+fmt(f[key])+'</p>' for key,label in [('intended_users','Intended users'),('decision_informed','Decision informed'),('demonstrated_value','Demonstrated consequence in the register'),('exact_source_statement','Registered mathematical statements'),('source_assumptions','Assumptions'),('sharpness','Sharpness'),('audit_qualification','Inherited qualification'),('development_opportunity','Further work enabled')] if f.get(key))
    mids=[x.strip() for x in f['manuscripts'].split(',')]
    links=' · '.join('<a href="'+relsource(source_by_id[m]['main_pdf'])+'">'+m+' source PDF</a>' for m in mids if m in source_by_id)
    family_html.append('<details class="family" data-m="'+','.join(mids)+'" data-search="'+safe(' '.join(str(v) for v in f.values()).lower())+'"><summary><span class="number">'+str(i).zfill(2)+'</span> '+safe(f['capability'])+'</summary><p class="meta">'+safe(f['family_id'])+' · '+safe(f['manuscripts'])+' · '+safe(f['curated_document'])+'</p>'+body+'<h4>Source IDs</h4><p>'+safe(f['source_ids'])+'</p><p>'+links+'</p></details>')
css='''*{box-sizing:border-box}body{margin:0;background:#f3f6f7;color:#163144;font:16px/1.58 system-ui,Segoe UI,sans-serif}header{background:#142f43;color:white;padding:38px max(24px,calc((100% - 1080px)/2))}header a{color:#b9eeee}main{max-width:1120px;margin:auto;padding:24px}h1{font-size:34px;line-height:1.2;margin:10px 0}h2{font-size:25px;margin-top:32px}h4{margin:17px 0 4px;color:#087a80}p{margin:5px 0 13px}a{color:#007b83}.tag{letter-spacing:.12em;text-transform:uppercase;font-size:13px}.stats{display:flex;gap:16px;flex-wrap:wrap;margin-top:20px}.stats div{padding:12px 18px;border:1px solid #557181;border-radius:6px}.stats strong{font-size:25px;display:block}.notice{background:#e5f2f2;padding:18px;border-left:4px solid #007b83}.controls{position:sticky;top:0;background:#f3f6f7;padding:12px 0;z-index:2;display:flex;gap:10px;flex-wrap:wrap}input,select,button{font:inherit;padding:10px;border:1px solid #aac0ca;border-radius:5px}input{flex:1;min-width:230px}button{background:white;cursor:pointer}details{background:white;border:1px solid #d7e2e5;border-radius:7px;margin:10px 0;padding:14px 18px}summary{cursor:pointer;font-size:18px;font-weight:550}details[open] summary{border-bottom:1px solid #dce6e8;padding-bottom:12px;margin-bottom:14px}.number{color:#007b83;margin-right:9px}.meta{font-size:13px;color:#55707d}table{border-collapse:collapse;width:100%;background:white}th,td{padding:10px 12px;border-bottom:1px solid #d7e2e5;text-align:left;vertical-align:top}footer{padding:30px 0;color:#536e79;font-size:14px}[hidden]{display:none!important}@media print{.controls,button{display:none}body{background:white}header{color:#163144;background:white}details{break-inside:avoid}}'''
script='''const q=document.querySelector('#q'),m=document.querySelector('#m'),view=document.querySelector('#view');function filter(){let shown=0;document.querySelectorAll('.record,.family').forEach(e=>{const matches=e.dataset.search.includes(q.value.toLowerCase())&&(!m.value||(e.dataset.m||'').split(',').includes(m.value));e.hidden=!matches;const active=view.value==='all'||(view.value==='families'&&e.classList.contains('family'))||(view.value==='records'&&e.classList.contains('record'));if(matches&&active)shown++});document.querySelector('#families').hidden=view.value==='records';document.querySelector('#records').hidden=view.value==='families';document.querySelector('#count').textContent=shown+' matching cards';}q.addEventListener('input',filter);m.addEventListener('change',filter);view.addEventListener('change',filter);document.querySelector('#close').onclick=()=>document.querySelectorAll('details').forEach(e=>e.open=false);filter();'''
rows=''.join('<tr><td>'+s['id']+'</td><td><a href="'+relsource(s['main_pdf'])+'">'+safe(s['title'])+'</a></td><td>'+str(counts[s['id']])+'</td><td><a href="'+relsource(s['main_tex'])+'">TeX and native files</a></td></tr>' for s in sources)
doc='<!doctype html><html lang="en"><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><title>Finite Quantum Resources — Mathematical Compendium</title><style>'+css+'</style><header><div class="tag">Mathematical compendium · '+safe(project['version'])+'</div><h1>Finite Quantum Resources</h1><p>Construction, verification and sustained processing</p><p>Harsh Paresh Mehta · <a href="https://orcid.org/0009-0002-6027-9982">ORCID 0009-0002-6027-9982</a></p><div class="stats"><div><strong>13</strong>source volumes</div><div><strong>55</strong>capability families</div><div><strong>457</strong>inventory IDs</div><div><strong>456</strong>distinct-record keys</div></div></header><main><p><a href="../README.md">Repository guide</a> · <a href="Mathematical_Compendium.pdf">Printable compendium</a> · <a href="Complete_Source_Volumes.pdf">Complete typeset source volumes</a> · <a href="../papers/Master_Scientific_Overview.pdf">Scientific overview</a></p><div class="notice">This compendium preserves the supplied programme and its qualifications. The three research papers select connected contributions with integrated proofs. A historical review status, a passing finite check and an unconditional theorem are different kinds of evidence. Registered mathematical wording is retained below; the linked source PDFs contain the typeset derivations. Open and conditional branches remain identified.</div><h2>Source mathematics and native evidence</h2><table><thead><tr><th>Volume</th><th>Subject and source PDF</th><th>IDs</th><th>Editable source</th></tr></thead><tbody>'+rows+'</tbody></table><div class="controls"><input id="q" type="search" placeholder="Search a theorem, capability, source ID or assumption" aria-label="Search compendium"><select id="m" aria-label="Filter source"><option value="">All manuscripts</option>'+''.join('<option>'+s['id']+'</option>' for s in sources)+'</select><select id="view" aria-label="View"><option value="all">Families and records</option><option value="families">55 families</option><option value="records">457 records</option></select><button id="close">Close all</button></div><p id="count" class="meta"></p><section id="families"><h2>Capabilities and mathematical statements</h2>'+''.join(family_html)+'</section><section id="records"><h2>Complete result register</h2>'+''.join(rec_card(r) for r in records)+'</section><footer>CC BY 4.0 for original mathematical text, documentation and data; MIT for original code. The local search runs in your browser without a server or analytics. Source inventory: 12 December 2026. The original record alias T1-E06 / T2-S04 is preserved.</footer></main><script>'+script+'</script></html>'
(OUT/'index.html').write_text(doc)
(OUT/'data.json').write_text(json.dumps({'families':families,'records':records,'source_volumes':sources},ensure_ascii=False,indent=2)+'\n')

fontdir=ROOT/'assets/fonts'
if fontdir.exists():
    for n,f in [('DejaVu','DejaVuSans.ttf'),('DejaVu-Bold','DejaVuSans-Bold.ttf'),('DejaVu-Italic','DejaVuSans-Oblique.ttf')]:pdfmetrics.registerFont(TTFont(n,str(fontdir/f)))
    pdfmetrics.registerFontFamily('DejaVu',normal='DejaVu',bold='DejaVu-Bold',italic='DejaVu-Italic',boldItalic='DejaVu-Bold');font='DejaVu'
else:font='Helvetica'
ink=colors.HexColor('#163144');accent=colors.HexColor('#007b83')
styles={k:ParagraphStyle(k,fontName=font+('-Bold' if k in ['title','h1','h2'] else ''),fontSize=size,leading=lead,textColor=ink,spaceAfter=after,keepWithNext=k in ['h1','h2']) for k,size,lead,after in [('title',27,34,18),('h1',17,23,13),('h2',10,14,5),('body',9,13.5,8),('small',7.7,11,5)]}
story=[]
def P(s,style='body'):return Paragraph(fmt(s),styles[style])
def add(s,style='body'):story.append(P(s,style))
def field(title,value):
    if value:story.extend([P(title,'h2'),P(value)])
def footer(canvas,document):
    w,h=A4;canvas.saveState();canvas.setStrokeColor(colors.HexColor('#c5d4da'));canvas.line(45,40,w-45,40);canvas.setFont(font,7.5);canvas.setFillColor(ink);canvas.drawString(45,27,'Finite Quantum Resources · Mathematical Compendium · ORCID 0009-0002-6027-9982');canvas.drawRightString(w-45,27,str(document.page));canvas.restoreState()
add('Finite Quantum Resources','title');add('Mathematical Compendium','h1');add('Harsh Paresh Mehta\nORCID: https://orcid.org/0009-0002-6027-9982\nResearch package '+project['version']+' · Prepared 12 December 2026')
add('Purpose and reading path','h2');add('This compendium retains the capabilities, registered mathematical statements, assumptions and evidence qualifications across thirteen source manuscripts. Begin with the Scientific Overview for the physical meaning; use Construct, Verify or Sustain for the curated arguments; use this index and the accompanying source volumes to inspect the wider programme.')
add('Coverage','h2');add('55 capability families; 457 source IDs; 456 distinct-record keys. The alias T1-E06 / T2-S04 is retained. Family memberships overlap, so they do not count independent results. Every supplied source file is accounted for in the repository manifest. Conditional statements and missing historical inputs retain their recorded status.')
add('What is contained','h2');add('Part I gives the registered statements family by family. Part II provides the complete result index and its proof/certificate qualifications. Complete_Source_Volumes.pdf contains the thirteen supplied typeset mathematical volumes; research/M1 through research/M13 contain their editable TeX, supporting proofs, native scripts and finite inputs. The source volumes preserve historical claims rather than silently upgrading them to independently reverified theorems.')
add('Reproducibility','h2');add('The selected finite checks have executable specifications and recorded outputs in verification/ and reproduction/. Other historical scripts are retained as research evidence with their original runtime and completeness qualifications. The large native Gram input is losslessly compressed; scripts/restore_payloads.py restores and hash-checks it.')
add('Rights and research assistance','h2');add('Original code: MIT. Papers, documentation and original data: CC BY 4.0. Third-party notices remain applicable. Harsh Paresh Mehta supplied and directed the research programme. ChatGPT assisted with scientific organization, supplied-argument editing, typesetting, code and selected finite verification. This compendium is an indexing and preservation release; it is not an independent reproof of all historical claims.')
story.append(PageBreak());add('Source volumes','h1')
table=[[P('Volume','h2'),P('Subject','h2'),P('Source IDs','h2')]]
for s in sources:table.append([P(s['id']),P(s['title']),P(str(counts[s['id']]))])
t=Table(table,colWidths=[48,380,70],repeatRows=1);t.setStyle(TableStyle([('VALIGN',(0,0),(-1,-1),'TOP'),('LINEBELOW',(0,0),(-1,0),1,accent),('LINEBELOW',(0,1),(-1,-1),.3,colors.HexColor('#d5e0e5')),('BOTTOMPADDING',(0,0),(-1,-1),5)]));story.append(t)
add('All paths in this compendium are relative to the repository root. Source line references identify the retained TeX statements; editorial URL/label normalization preserves line counts. The catalogue CSVs contain the full original fields after that normalization.','small')
for i,f in enumerate(families,1):
    story.append(PageBreak());add(f'{i:02d}  '+f['capability'],'h1');add(f['family_id']+' · '+f['manuscripts']+' · reading home: '+f['curated_document'],'small')
    for k,l in [('intended_users','Intended users'),('decision_informed','Decision informed'),('demonstrated_value','Demonstrated consequence in the supplied register'),('exact_source_statement','Registered mathematical statements'),('source_assumptions','Assumptions'),('sharpness','Sharpness'),('audit_qualification','Inherited proof and evidence qualification'),('development_opportunity','Further developments enabled'),('interpretation_boundary','Interpretation boundary')]:field(l,f[k])
    field('Source IDs',f['source_ids'])
    for mid in [x.strip() for x in f['manuscripts'].split(',')]:
        if mid in source_by_id:add(mid+': '+source_by_id[mid]['main_tex']+'; '+source_by_id[mid]['main_pdf'],'small')
story.append(PageBreak());add('Complete result index','h1');add('All 457 original IDs are retained below. Proof status and required actions are inherited records. A source status of “main” or “reviewed” is not a new guarantee about every historical clause.')
for s in sources:
    story.append(PageBreak());add(s['id']+' — '+s['title'],'h1')
    for r in [x for x in records if x['manuscript']==s['id']]:
        add(r['entry_id']+' · '+r['original_statement'],'h2')
        add('Source: '+r['source_file']+'; lines '+r['source_lines']+'; labels '+r['latex_labels'],'small')
        add('Proof assessment: '+r['entry_proof_status']+'. Standalone assessment: '+r['standalone_status']+'.','small')
        for k,label in [('conditions_to_preserve','Conditions'),('missing_clauses','Missing clauses'),('required_action','Recorded action'),('completion_action_ids','Action IDs')]:
            if r[k]:add(label+': '+r[k],'small')
        if r['unique_record_id']!=r['entry_id']:add('Shared distinct-record key: '+r['unique_record_id'],'small')
        story.append(Spacer(1,5))
pdf=OUT/'Mathematical_Compendium.pdf';SimpleDocTemplate(str(pdf),pagesize=A4,rightMargin=45,leftMargin=45,topMargin=45,bottomMargin=55,title='Finite Quantum Resources — Mathematical Compendium',author='Harsh Paresh Mehta').build(story,onFirstPage=footer,onLaterPages=footer)

# A single source book provides all supplied main-volume proofs, with bookmarks.
front=[P('Finite Quantum Resources','title'),P('Complete Supporting Source Volumes','h1'),
       P('Harsh Paresh Mehta · ORCID 0009-0002-6027-9982'),
       P('Research package '+project['version']+' · Prepared 12 December 2026'),
       P('Thirteen mathematical source manuscripts','h2'),
       P('This book preserves the supplied main mathematical volumes in one bookmarked PDF. The concise Overview, Construct, Verify and Sustain papers provide the reader-facing scientific arguments. The separate Mathematical Compendium indexes the wider programme by capability, source ID, assumptions and evidence status.'),
       P('Using the source mathematics','h2'),
       P('Use the bookmarks to open a volume. Its theorem numbering, mathematical derivations and explicit qualifications are retained. The companion repository provides the editable TeX, supporting PDFs, original native programs, finite inputs and the source-file manifest. Some supporting proofs and computational inputs are separate files in the corresponding research/M1 through research/M13 directory.'),
       P('Evidence and scope','h2'),
       P('The source volumes preserve historical statements, including conditional results and unresolved branches. Their inclusion is not a new independent proof audit. Use the result register and completion-action fields to identify a statement’s recorded status. The selected finite verification suite reports its own narrower execution scope.'),
       P('Edition and rights','h2'),
       P('The volumes were re-typeset from the supplied sources after removing private conversation links and normalizing editorial labels. Source line counts are preserved, and original and repository hashes are separately recorded. Original mathematical text and data are CC BY 4.0; original software is MIT. Third-party notices remain applicable.'),
       PageBreak(),P('Source volume directory','h1'),t]
buffer=io.BytesIO();SimpleDocTemplate(buffer,pagesize=A4,rightMargin=45,leftMargin=45,topMargin=45,bottomMargin=55,title='Complete Supporting Source Volumes',author='Harsh Paresh Mehta').build(front,onFirstPage=footer,onLaterPages=footer)
cover=fitz.open(stream=buffer.getvalue(),filetype='pdf');book=fitz.open();book.insert_pdf(cover);toc=[[1,'Reading guide',1]]
for s in sources:
    vol=fitz.open(ROOT/s['main_pdf']);start=len(book)+1;book.insert_pdf(vol);toc.append([1,s['id']+' — '+s['title'],start])
    for level,title,page in vol.get_toc():
        if level<=2:toc.append([level+1,title,start+page-1])
book.set_toc(toc);book.set_metadata({'title':'Finite Quantum Resources — Complete Supporting Source Volumes','author':'Harsh Paresh Mehta','subject':'13 supplied mathematical source volumes; historical qualifications remain in the compendium'});book.save(OUT/'Complete_Source_Volumes.pdf',garbage=4,deflate=True);book.close()
report={'families':55,'inventory_ids':457,'distinct_records':456,'compendium_pages':len(fitz.open(pdf)),'source_book_pages':len(fitz.open(OUT/'Complete_Source_Volumes.pdf')),'source_volumes':13,'searchable_html':True,'scope':'Index and source preservation; inherited proof qualifications unchanged'}
(ROOT/'reproduction/reports/compendium_build.json').write_text(json.dumps(report,indent=2)+'\n');print(json.dumps(report,indent=2))
