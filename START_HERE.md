# Start here: publish the research repository

The complete repository is prepared locally. The account actions below are performed by you. No GitHub repository, Zenodo DOI, arXiv submission or journal submission has been created by this package.

## 1. Create the GitHub repository with GitHub Desktop

1. Install GitHub Desktop from https://desktop.github.com/ and sign in to your GitHub account.
2. Select **File > New repository**. Name it **finite-quantum-resources**. Suggested description: “Finite quantum resources: research papers, mathematical compendium, source proofs and verification code.”
3. Choose a local parent folder such as **Documents/GitHub**. Leave the generated README, Git ignore and license options empty: this package already supplies those files. Create the repository.
4. Extract the supplied GitHub-ready ZIP somewhere else. Open its **finite-quantum-resources** folder. Copy **everything inside that folder** into the repository folder created by GitHub Desktop. Include the files beginning with a dot, such as `.github`, `.gitignore`, `.gitattributes` and `.zenodo.json`. Do not copy the outer folder as an extra nested directory.
5. In GitHub Desktop, review Changes. Use the summary **Initial research package: papers, compendium and verification**. Click **Commit to main**.
6. Click **Publish repository**. Use the same name. For the intended public research release, clear **Keep this code private** when you are ready for the contents to be public, then publish.
7. Select **Repository > View on GitHub**. Check the README, four papers, compendium, source folders and “Cite this repository” link. The included workflow will run the selected quick checks; its result appears in Actions.

You upload the **contents of the prepared folder**, not only the ZIP or the PDFs. GitHub Desktop is the recommended route because the repository has more than 100 files and includes substantial scientific inputs. The website upload form is limited to 100 files per upload and 25 MiB per file. [G1, G2]

## 2. Obtain the archive DOI

Use the **manual Zenodo deposit** route described in `docs/Publishing_Guide.md`. It allows you to reserve a DOI before freezing the files.

1. Sign in to Zenodo, link your ORCID and create a new upload draft.
2. In the DOI field choose that you do not already have a DOI, then **Get a DOI now**.
3. Keep the draft. Send the **reserved DOI and exact GitHub repository URL** back to this chat, or use `scripts/configure_release.py` to insert them yourself.
4. Rebuild the papers, compendium and release package with those real identifiers, commit the final changes and create the versioned snapshot.
5. Upload that exact snapshot to the Zenodo draft and publish it. Use the approved MIT/CC BY 4.0 file-specific license terms.
6. Create the matching GitHub release/tag **v1.0.0** and link the published archive DOI.

Do not enable automatic Zenodo release archiving for the same release while following this manual route; that would create a second deposit path. DOI reservation is supported for manual uploads, not for an upcoming GitHub-integration release. [Z1, Z2]

## 3. Prepare arXiv next

The repository includes one source ZIP for each document under `submissions/arxiv/`. These will be regenerated after the DOI is inserted. Upload one paper's source ZIP to one arXiv submission, not the full repository or source-volume book.

The official rate is two new submissions per calendar month in UTC, with at most three new submissions active at once. A reasonable sequence is **Construct and Verify in your first available month**, then **Sustain in the next**. The overview is already available through the research archive; its separate preprint submission can be considered on its own merits. [A1]

Each announced paper receives its own arXiv identifier. There is no batch identifier for the programme. A temporary submission number is not the paper's public identifier. [A2]

## 4. Journal submission follows per paper

Quantum requires the relevant paper's arXiv identifier; the manuscript must be posted or cross-listed in quant-ph. Use the identifier for the exact paper being submitted. The other papers can be disclosed as related work using their actual titles and available links. One paper's identifier does not stand in for an unposted companion. [Q1]

The detailed guide includes repository contents, DOI/version distinctions, an arXiv upload checklist and related-work wording. Author-specific affiliation, email, funding, competing interests and actual human verification remain yours to complete.

## Sources checked 12 December 2026

[G1] https://docs.github.com/en/desktop/overview/creating-your-first-repository-using-github-desktop

[G2] https://docs.github.com/en/repositories/working-with-files/managing-files/adding-a-file-to-a-repository

[Z1] https://help.zenodo.org/docs/deposit/describe-records/reserve-doi/

[Z2] https://support.zenodo.org/help/en-gb/24-github-integration/73-can-i-pre-reserved-a-doi-before-a-github-release

[A1] https://info.arxiv.org/help/moderation/index.html#submission-rate

[A2] https://info.arxiv.org/help/arxiv_identifier.html

[Q1] https://quantum-journal.org/instructions/authors/
