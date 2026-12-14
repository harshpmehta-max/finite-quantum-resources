"""Typeset the repository's first-time upload and submission guide."""
from pathlib import Path
import html,re
from reportlab.platypus import SimpleDocTemplate,Paragraph,Spacer,PageBreak,Preformatted,KeepTogether
from reportlab.lib.styles import ParagraphStyle
from reportlab.lib.pagesizes import A4
from reportlab.lib import colors
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
ROOT=Path(__file__).resolve().parents[1]
for name,file in [('DejaVu','DejaVuSans.ttf'),('DejaVu-Bold','DejaVuSans-Bold.ttf'),('DejaVu-Italic','DejaVuSans-Oblique.ttf'),('DejaVuMono','DejaVuSansMono.ttf')]:
    pdfmetrics.registerFont(TTFont(name,str(ROOT/'assets/fonts'/file)))
pdfmetrics.registerFontFamily('DejaVu',normal='DejaVu',bold='DejaVu-Bold',italic='DejaVu-Italic',boldItalic='DejaVu-Bold')
ink=colors.HexColor('#163144');teal=colors.HexColor('#007b83')
styles={k:ParagraphStyle(k,fontName='DejaVu-Bold' if k in ['title','h1','h2'] else 'DejaVu',fontSize=s,leading=l,spaceAfter=a,textColor=ink,keepWithNext=k in ['h1','h2']) for k,s,l,a in [('title',28,35,18),('h1',18,24,14),('h2',12,17,9),('body',9.5,14.5,9),('small',8,12,7)]}
styles['code']=ParagraphStyle('code',fontName='DejaVuMono',fontSize=7.3,leading=11,backColor=colors.HexColor('#edf3f5'),borderPadding=9,spaceBefore=5,spaceAfter=12)
styles['list']=ParagraphStyle('list',parent=styles['body'],leftIndent=16,firstLineIndent=-11)
def inline(s):
    s=html.escape(s)
    s=re.sub(r'\*\*(.+?)\*\*',r'<b>\1</b>',s)
    s=re.sub(r'`([^`]+)`',r'<font name="DejaVuMono" size="8.3">\1</font>',s)
    s=re.sub(r'\[([^]]+)\]\((https?://[^)]+)\)',r'<link href="\2" color="#007b83">\1</link>',s)
    return s
story=[]
def add(s,style='body'):story.append(Paragraph(inline(s),styles[style]))
add('Your research repository','title');add('GitHub, Zenodo, arXiv and journal submission','h1')
add('Harsh Paresh Mehta\nORCID 0009-0002-6027-9982'.replace('\n',' · '));add('Prepared 12 December 2026 · Research package 1.0.0')
add('The sequence','h2');add('Upload the prepared repository with GitHub Desktop. Reserve a Zenodo DOI in a manual upload draft. Insert the real repository URL and DOI, then freeze and archive the release. Post each research paper separately to arXiv within the applicable rate limits. Submit each paper to its chosen journal using that paper’s own identifiers.')
add('What is already done','h2');add('The package contains the four ORCID-bearing papers and their sources, the searchable and printable mathematical compendium, all thirteen supplied source releases, selected verification code and outputs, license and citation files, and separate arXiv source ZIPs.')
add('What happens in your accounts','h2');add('No account publication has been performed. You will create the GitHub repository and Zenodo draft, confirm the final public record, and complete arXiv and journal submissions. No account credentials belong in the repository.')
add('Reading order','h2');add('Part I is the short first-upload walkthrough. Part II explains the contents, identifiers, licenses, frozen releases, arXiv sequence and journal handoff. Every policy source is listed at the end of its relevant part.')
for part,filename in [('Part I · First upload','START_HERE.md'),('Part II · Detailed process','docs/Publishing_Guide.md')]:
    story.append(PageBreak());add(part,'h1')
    lines=(ROOT/filename).read_text().splitlines();para=[];code=[];incode=False
    def flush():
        if para:add(' '.join(para));para.clear()
    for line in lines:
        if line.startswith('```'):
            flush()
            if incode:
                # Long command lines are wrapped visually without changing the source guide.
                for raw in code:
                    chunks=[raw[i:i+92] for i in range(0,len(raw),92)] or ['']
                    for chunk in chunks:story.append(Preformatted(chunk,styles['code']))
                code=[]
            incode=not incode;continue
        if incode:code.append(line);continue
        if not line.strip():flush();continue
        if line.startswith('#'):
            flush();level=len(line)-len(line.lstrip('#'));add(line.lstrip('#').strip(),'h1' if level<=2 else 'h2');continue
        if re.match(r'^(\d+\.\s|[-*]\s)',line):
            flush();story.append(Paragraph(inline(line),styles['list']));continue
        para.append(line)
    flush()
def footer(c,d):
    w,h=A4;c.saveState();c.setStrokeColor(colors.HexColor('#c4d7df'));c.line(44,40,w-44,40);c.setFont('DejaVu',7.4);c.setFillColor(ink);c.drawString(44,27,'Finite Quantum Resources · First-time publication guide');c.drawRightString(w-44,27,str(d.page));c.restoreState()
target=ROOT/'docs/GitHub_Zenodo_arXiv_Guide.pdf'
SimpleDocTemplate(str(target),pagesize=A4,leftMargin=44,rightMargin=44,topMargin=45,bottomMargin=55,title='Finite Quantum Resources — Repository and Publication Guide',author='Harsh Paresh Mehta').build(story,onFirstPage=footer,onLaterPages=footer)
print(target.relative_to(ROOT))
