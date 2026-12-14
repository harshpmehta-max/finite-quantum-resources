# GitHub, Zenodo, arXiv and journal submission

## A practical guide for this research programme

Prepared for Harsh Paresh Mehta. ORCID: https://orcid.org/0009-0002-6027-9982. Policy sources checked 12 December 2026.

The first deliverable is one organized research repository. It contains the four concise papers and the full supporting mathematics. GitHub gives readers a place to browse and follow updates. Zenodo gives a fixed release a persistent citation. arXiv gives each accepted preprint its own public record. A journal later assesses an individual paper and, if accepted, assigns its own publication record and DOI.

You do not need thirteen journal submissions to preserve thirteen source volumes. The compendium and source archive preserve the wider programme; Construct, Verify and Sustain remain the curated research papers.

## 1. What exactly goes in the repository

The upload-ready folder is `finite-quantum-resources`. Copy its contents into the GitHub repository. Keep the structure intact.

- **README.md** explains the scientific programme and provides the reading path.
- **papers/** contains the four ORCID-bearing PDFs, editable LaTeX, figures and the compilation script.
- **compendium/** contains the searchable offline HTML, printable statement-and-scope compendium, source-volume book and machine-readable compendium data.
- **research/M1 to research/M13/** contains all supplied mathematical source releases, proofs, native code and finite inputs. Source volumes retain their historical qualifications.
- **catalogue/** contains the complete 457-ID register, 55-family map, original completion-action register and selected-claim proof map.
- **verification/** contains the portable selected checks and deterministic figure scripts.
- **reproduction/** identifies recorded outputs, newly executed checks, historical limitations and build reports.
- **scripts/** contains helpers for metadata, integrity, reproduction, payload restoration, compendium generation and source-package preparation.
- **metadata/** contains the ORCID and real publication identifiers, provenance, file manifest and Zenodo upload fields.
- **submissions/** contains separate arXiv source ZIPs, extracted paper metadata and related-work notes.
- **docs/** contains this guide, the official journal-policy guide, scientific revision notes and assistance disclosures.
- **CITATION.cff, LICENSE and LICENSES/** supply machine-readable citation data and the approved reuse terms.
- **.github/** supplies the selected quick-check workflow and an issue form for reporting corrections.

No credentials or account tokens are required to read the repository. No local Python environment or Git history is included. The native Gram data exceeding 50 MB are stored losslessly compressed; the restoration script verifies the original digest.

The repository includes all supplied scientific inputs. This does not mean that an input previously recorded as missing has now been reconstructed, or that every historical native script has been executed again. Those distinctions are preserved in the result register and compendium.

## 2. First-time GitHub setup

The short numbered walkthrough is in START_HERE.md. Use GitHub Desktop for this package. The browser upload form is awkward for a collection of this size; GitHub documents limits of 100 files per web upload and 25 MiB for each web-uploaded file. Regular Git blocks files above 100 MiB. [G2, G3]

The repository name can be **finite-quantum-resources**. A suitable description is:

“Finite quantum resources: construction, verification and sustained processing. Research papers, mathematical compendium, source proofs and reproducible finite checks.”

When GitHub Desktop creates the repository, it creates a local folder containing its own Git metadata. Copy the prepared package contents into that folder; leave the Git metadata alone. The folder should immediately contain README.md, papers, research and the other top-level items listed above. If it instead contains a second folder named finite-quantum-resources, move that second folder's contents up one level before committing.

A **commit** is a saved change in the repository. A **push** uploads your local commits to GitHub. A **tag** names a particular saved version. A **release** is the public download page attached to a version/tag. These are distinct from a journal publication.

After the first publish, inspect the rendered README and open each current paper. Check that the compendium and all thirteen source folders are present. Open the Actions tab to see the quick-check workflow. It checks the specified repository structure and finite examples; it is not an automated judgment that every theorem is correct.

You can browse the mathematical compendium on your own computer by opening compendium/index.html after extracting the repository. GitHub normally displays HTML source rather than running it as a website. A separate public website is optional and is not needed for this release.

## 3. Citation and licensing

The author metadata uses the public ORCID form **https://orcid.org/0009-0002-6027-9982**, rather than the logged-in “my-orcid” account URL. The identifier is included in the four papers, compendium and citation files. Adding it to files does not automatically claim works in your ORCID account; connect your accounts and add the published works when their identifiers exist.

The approved terms are **MIT for original software** and **CC BY 4.0 for original papers, documentation and data**. The scope file explains that these apply by content type. Existing third-party notices remain applicable. A license permits reuse; it does not replace citation of the relevant paper or identify a scientific claim as verified.

GitHub recognizes CITATION.cff and can display “Cite this repository.” The repository citation identifies the research package. Researchers should also cite the particular paper whose result they use. [G4]

The project metadata intentionally leaves the GitHub URL, Zenodo DOI and arXiv identifiers empty until they actually exist. There are no fabricated DOI badges or placeholder arXiv numbers. The provided configuration helper writes real values consistently to the citation, availability and metadata files.

## 4. Recommended Zenodo route: reserve, freeze, publish

For this project, use a **manual Zenodo upload**. Reserving a DOI first lets the papers and archived files contain the final package identifier. Zenodo's GitHub integration is a valid alternative, but it cannot pre-reserve the DOI for a future integrated release. Use one deposit route for this version. [Z1, Z2]

### Create the draft

Sign in to https://zenodo.org/. Link your ORCID in account settings. Create a new upload draft. Use the project title, author/ORCID, description and version from metadata/zenodo_upload.json. Choose the appropriate Dataset/research-compendium resource description for the combined archive. This deposit represents the research package rather than claiming that all files are a single journal article.

In the DOI section, indicate that the upload does not already have a DOI and select **Get a DOI now**. Keep that draft open or saved. The reserved DOI can be inserted into the files before upload; it becomes a working public reference when the record is published. [Z1]

### Insert the real identifiers

The easiest route is to return the exact GitHub URL and reserved DOI to this chat for a rebuilt final snapshot. For a local build, use Python from the repository root:

```bash
python scripts/configure_release.py --github-url https://github.com/YOUR_ACCOUNT/finite-quantum-resources --zenodo-doi YOUR_REAL_RESERVED_DOI
python papers/compile_papers.py
python scripts/update_claim_locations.py
python scripts/build_compendium.py
python scripts/prepare_arxiv.py
python scripts/package_release.py
```

The strings beginning YOUR_ above are instructions to replace those arguments; they are not identifiers to publish. A Python environment and TeX installation are needed for local rebuilding. You do not need those tools merely to upload the already built first repository.

The helper does not invent or reserve a DOI. It records a real identifier supplied by you. It also does not log in or publish anything.

### Freeze the version

Commit the final identifier-bearing files. Use the planned package version **1.0.0** and tag **v1.0.0**. The paper draft number is 1.2; it describes the manuscript revision, while the repository version describes the complete release.

Create the release archive with the packaging helper. It writes the archive and a SHA-256 digest under dist/. That directory is ignored by Git so the repository does not contain recursive copies of itself. The archive contains the sources, data and papers at that saved version.

Upload that exact archive to the reserved Zenodo draft. Review the creator, ORCID, title, version, description, GitHub URL and the two file-scoped licenses. Zenodo supports mixed-license records. Publish when those fields and files are final. [Z3]

Create the matching GitHub Release from the v1.0.0 tag, using the supplied release-note text. Link the Zenodo record and, if useful, attach the exact same archive. A GitHub release page and a Zenodo deposit are two presentations of the same frozen package; they should not quietly contain different mathematics or data.

### Version DOI and concept DOI

A **version DOI** identifies one archived release. Cite it when reproducing a calculation or identifying the exact files used. A **concept DOI**, where supplied by Zenodo, identifies the series of versions. Record both accurately, but use the version DOI in the reproducibility statement for a fixed calculation. A changed research release should receive its next version rather than silently replacing the files relied on by earlier readers. [Z4]

The archive DOI is not the DOI of a later journal article. Do not put the archive DOI in arXiv's journal-DOI field. It belongs in the paper's research-materials citation or availability statement. The journal DOI is added only when a publisher actually assigns it.

## 5. arXiv planning and upload

### Rate and sequence

Your understanding of the monthly limit is correct. The official policy currently allows **two new submissions per calendar month, based on UTC**, and at most **three new active submissions**. [A1]

Use your available quota rather than trying to put three independent papers through one submission. A suitable sequence is Construct and Verify first, then Sustain in the next available calendar month. For an unused December 2026 quota, that means two December submissions and the third no earlier than the January UTC reset, subject to active submissions and any account-specific instructions. At that time Sydney is eleven hours ahead of UTC; the January reset is 11:00 am Sydney time on 1 January 2027.

The overview and compendium can already be publicly accessible in the GitHub/Zenodo archive. A later standalone arXiv overview should be considered as its own scholarly submission, not as a mechanism for including an extra independent paper under another identifier.

### Account and endorsement

Register or sign in using your own arXiv account and connect your ORCID through the account interface. First submission to arXiv or to a new category may require endorsement. If needed, follow the endorsement instructions and approach an eligible researcher who can assess the work. ORCID registration by itself is not arXiv endorsement. [A3]

### Which files to upload

Use exactly one regenerated ZIP from submissions/arxiv/ for the paper you are posting. It contains main.tex, common.tex, release_metadata.tex and only that document's required figures. Bibliography entries are already embedded in the TeX. Do not upload the full repository, compendium source book, build logs or all thirteen source manuscripts as one paper.

The present documents are LaTeX-based, so submit their source package. Review arXiv's compiled preview carefully and compare it with the local PDF. The packages are self-contained but final acceptance of a file format or manuscript remains with arXiv's own processing and moderation. [A4]

Enter the exact title, author name, abstract and comments for that paper. The package supplies these under submissions/metadata/. Choose quant-ph as primary or request the appropriate cross-list when scientifically justified. Quantum later requires that posting/cross-listing. Do not invent an affiliation or reference number to complete an optional field.

Select the license consistent with the approved CC BY 4.0 release. Finish the submission and watch its status. An incomplete upload is not an announced preprint.

### Identifiers and companions

Each announced paper gets an individual public identifier of the form arXiv:YYMM.NNNNN, with versions such as v1. A temporary submission ID is used for the upload process and should not be cited as the public paper. There is no common arXiv “batch ID” for the three-paper programme. [A2]

Once an identifier exists, record it with the configuration helper and update the relevant bibliography/links. The related-work notes under submissions/ explain the different contributions of the three papers. Replace any description of an unpublished companion with its actual public identifier when assigned. Before that, cite the companion by title and its actual archive location, and describe its status accurately.

## 6. Journal submission after the first preprints

Choose one journal for each paper's active review. Different papers can have different venues or schedules. A complete three-paper programme does not need to be submitted as one journal package.

**Quantum** requires the arXiv identifier of the paper being submitted and a quant-ph posting/cross-list. It does not require a cover letter; the paper should communicate its own result and scope. Include related-work information in the allowed submission fields and manuscript as appropriate. The paper cannot simultaneously be under consideration at another journal. [Q1]

Other candidate journals have their own manuscript-upload routes; consult the included policy guide when choosing the venue. An arXiv delay does not itself imply that every other journal submission route is unavailable. Do not assume that Quantum's identifier-based process applies to CMP, IEEE TIT or PRX Quantum.

For each submission, use the final PDF, source files requested by the portal, accurate author/ORCID information, the real archive DOI, the paper's own arXiv identifier if available, and the selected journal's declarations. Include the already prepared substantive AI-use description, then add an accurate account of human verification and any relevant earlier assistance. Complete funding and competing interests from actual facts.

The supplied companion-note templates describe the scientific division: Construct concerns finite designs, Verify concerns evidence and comparison classes, and Sustain concerns repeated and constrained operation. They do not claim that all three papers have been accepted or that a third arXiv identifier exists.

## 7. Later corrections and releases

For a scientific correction, record the affected theorem/source ID, the change and its implication. Update the appropriate paper, catalogue and reproduction outputs. Commit the change. If the archived files change, publish the next research-package version and cite the corresponding DOI. Update an arXiv paper through its replacement process rather than creating a duplicate paper. After journal publication, add the actual journal citation/DOI to arXiv and update the repository's paper table.

The source-volume archive should remain traceable. Avoid replacing a historical claim silently with a stronger statement. A result can move from conditional to established only when its missing argument is supplied and assessed; repository organization alone does not make that change.

## Official sources

[G1] GitHub Desktop, first repository: https://docs.github.com/en/desktop/overview/creating-your-first-repository-using-github-desktop

[G2] GitHub, adding files: https://docs.github.com/en/repositories/working-with-files/managing-files/adding-a-file-to-a-repository

[G3] GitHub, file-size limits: https://docs.github.com/en/repositories/working-with-files/managing-large-files/about-large-files-on-github

[G4] GitHub, citation files: https://docs.github.com/en/repositories/managing-your-repositorys-settings-and-features/customizing-your-repository/about-citation-files

[G5] GitHub, releases: https://docs.github.com/en/repositories/releasing-projects-on-github/managing-releases-in-a-repository

[Z1] Zenodo, reserve a DOI: https://help.zenodo.org/docs/deposit/describe-records/reserve-doi/

[Z2] Zenodo, GitHub DOI pre-reservation: https://support.zenodo.org/help/en-gb/24-github-integration/73-can-i-pre-reserved-a-doi-before-a-github-release

[Z3] Zenodo, mixed licenses: https://help.zenodo.org/docs/deposit/describe-records/licenses/

[Z4] Zenodo, versions: https://help.zenodo.org/docs/deposit/manage-versions/

[A1] arXiv, submission-rate policy: https://info.arxiv.org/help/moderation/index.html#submission-rate

[A2] arXiv, identifier format: https://info.arxiv.org/help/arxiv_identifier.html

[A3] arXiv, endorsement: https://info.arxiv.org/help/endorsement.html

[A4] arXiv, TeX submissions: https://info.arxiv.org/help/submit_tex.html

[Q1] Quantum, author instructions: https://quantum-journal.org/instructions/authors/
