"""Set real publication identifiers; regenerate metadata without inventing IDs.

Example: python scripts/configure_release.py --github-url https://github.com/OWNER/finite-quantum-resources
Then: python scripts/configure_release.py --zenodo-doi REAL_RESERVED_DOI
Then rebuild PDFs, compendium and upload packages before freezing the release.
"""
from pathlib import Path
import argparse,json,re
ROOT=Path(__file__).resolve().parents[1]
def generate(project):
    a=project['author'];url=project.get('github_url');doi=project.get('zenodo_version_doi')
    lines=['cff-version: 1.2.0','message: "Please cite the relevant paper for scientific claims and this version of the research package for reused code, data or source material."','type: dataset','title: '+json.dumps(project['title']), 'version: '+json.dumps(project['version']),'authors:', '  - family-names: '+json.dumps(a['family_names']),'    given-names: '+json.dumps(a['given_names']),'    orcid: "https://orcid.org/'+a['orcid']+'"','license:', '  - MIT','  - CC-BY-4.0']
    if url:lines+=['url: '+json.dumps(url),'repository-code: '+json.dumps(url)]
    if doi:lines+=['doi: '+json.dumps(doi)]
    (ROOT/'CITATION.cff').write_text('\n'.join(lines)+'\n')
    description='Research papers, complete supplied mathematical source volumes, a 55-family/457-ID compendium, and finite verification code. Source qualifications and unresolved branches are preserved. Original code is MIT licensed; papers, documentation and original data are CC BY 4.0. Third-party notices remain applicable. No laboratory measurements are claimed.'
    z={'title':project['title'],'upload_type':'dataset','creators':[{'name':a['family_names']+', '+a['given_names'],'orcid':a['orcid']}],'description':description,'version':project['version'],'access_right':'open','license':'cc-by-4.0','notes':'Mixed-license record: original software MIT; original papers, documentation and data CC BY 4.0. See LICENSE and THIRD_PARTY_NOTICES.md.'}
    if url:z['related_identifiers']=[{'identifier':url,'relation':'isSupplementTo','scheme':'url'}]
    (ROOT/'.zenodo.json').write_text(json.dumps(z,indent=2)+'\n')
    manual={'title':project['title'],'resource_type':'Dataset / research compendium','creators':[{'name':a['name'],'orcid':'https://orcid.org/'+a['orcid']}],'version':project['version'],'description':description,'licenses':['MIT (original code)','CC BY 4.0 (papers, documentation and original data)'],'github_url':url,'reserved_or_published_version_doi':doi,'publication_date':'Use the actual publication date in Zenodo, not the package-preparation date.'}
    (ROOT/'metadata/zenodo_upload.json').write_text(json.dumps(manual,indent=2)+'\n')
    bib=['@misc{MehtaFiniteQuantumResources,','  author = {Mehta, Harsh Paresh},','  title = {Finite Quantum Resources: Construction, Verification and Sustained Processing},','  year = {2026},','  note = {Research package, version '+project['version']+'. ORCID: '+a['orcid']+'},']
    if doi:bib+=['  doi = {'+doi+'},']
    if url:bib+=['  url = {'+url+'},']
    bib+=['}'];(ROOT/'metadata/citation.bib').write_text('\n'.join(bib)+'\n')
    msg='The mathematical compendium, source mathematics, verification scripts and finite inputs accompany this research release.'
    if doi:msg+=' The archived research package is available at \\href{https://doi.org/'+doi+'}{doi:'+doi+'}.'
    if url:msg+=' The development repository is \\url{'+url+'}.'
    (ROOT/'papers/source/release_metadata.tex').write_text('% Generated from metadata/project.json.\n\\newcommand{\\ResearchArchiveNotice}{'+msg+'}\n')
    pub=['# Publication identifiers','', 'Author: '+a['name']+' — https://orcid.org/'+a['orcid'], '', '| Object | Identifier/status |','| --- | --- |','| GitHub repository | '+(url or 'Not yet created by the author')+' |','| Zenodo version DOI | '+(doi or 'Not yet reserved or published')+' |','| Zenodo concept DOI | '+(project.get('zenodo_concept_doi') or 'Not yet assigned')+' |']
    for name,v in project['papers'].items():pub+=['| '+name.title()+' | '+(v['arxiv_id'] or 'No arXiv identifier assigned')+' |']
    pub+=['','A reserved DOI becomes a public working citation when its Zenodo record is published. The package DOI identifies the research archive; each paper has its own later arXiv and journal identifiers.']
    (ROOT/'PUBLICATION_STATUS.md').write_text('\n'.join(pub)+'\n')
if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('--github-url');ap.add_argument('--zenodo-doi');ap.add_argument('--concept-doi');ap.add_argument('--paper',choices=['overview','construct','verify','sustain']);ap.add_argument('--arxiv-id');args=ap.parse_args()
    p=ROOT/'metadata/project.json';d=json.loads(p.read_text())
    if args.github_url:
        if not re.fullmatch(r'https://github\.com/[A-Za-z0-9_.-]+/[A-Za-z0-9_.-]+/?',args.github_url):ap.error('Use the real https://github.com/OWNER/REPOSITORY URL.')
        d['github_url']=args.github_url.rstrip('/')
    for arg,key in [(args.zenodo_doi,'zenodo_version_doi'),(args.concept_doi,'zenodo_concept_doi')]:
        if arg:
            value=arg.removeprefix('https://doi.org/')
            if not re.fullmatch(r'10\.\d{4,9}/[-._;()/:A-Za-z0-9]+',value):ap.error('Invalid DOI format.')
            d[key]=value
    if bool(args.paper)!=bool(args.arxiv_id):ap.error('--paper and --arxiv-id must be supplied together.')
    if args.arxiv_id:
        value=args.arxiv_id.removeprefix('arXiv:').removeprefix('https://arxiv.org/abs/')
        if not re.fullmatch(r'\d{4}\.\d{5}(?:v\d+)?',value):ap.error('Use the announced arXiv identifier, not a submission number.')
        d['papers'][args.paper]['arxiv_id']='arXiv:'+value
    p.write_text(json.dumps(d,indent=2)+'\n');generate(d);print('Metadata synchronized. Rebuild PDFs and release archives after identifier changes.')
