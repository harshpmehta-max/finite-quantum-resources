# Submission preparation materials

## Status

These are editable author-preparation materials, not sent submissions or signed declarations. The scientific statements refer to the four research drafts dated 12 December 2026. The policy guide identifies the official sources for venue-specific requirements.

## Popular Summary — Master Scientific Overview

Quantum devices operate with a finite supply of auxiliary memory, control and energy. Yet the size of that supply can be hidden when an operation is described only by its output probabilities. This overview explains how to bring those resources into the design problem. It connects constructions for small quantum processes, tests of their resource requirements, and the costs of keeping them operating. The examples show that identical classical observations can conceal very different implementations. They also show how to build finite circuits, choose informative measurements and predict when a thermal environment must grow. Three companion papers provide the mathematical arguments and reproducible checks. The results give researchers concrete starting points for synthesis software, verification protocols and experiments. They describe theoretical capabilities under specified assumptions, rather than measured improvements on existing hardware. The broader aim is to make finite resources explicit enough that quantum architectures can be compared, designed and tested on the same terms.

## Popular Summary — Construct

How much auxiliary space does a quantum process need? The answer depends on what the process must preserve. Matching classical routing probabilities, preserving quantum coherence, maintaining a stationary distribution and handling loss are different design requirements. This paper turns those choices into explicit constructions and resource comparisons. It shows how global structure can reduce an implementation even when simple pairwise statistics remain unchanged. It also gives a controlled approximation that reaches an absolute dimension floor, extends stationary analysis to arbitrary positive input distributions, and separates three ways of implementing loss. The supporting proofs identify when each construction is optimal. These results provide useful targets for channel synthesis and routing software: a proposed design can be compared with a known attainable cost and a matching obstruction. They also help researchers state their intended task precisely. A saving established for one specification can then be used confidently within that specification, with the required coherence, accuracy and loss behaviour made explicit.

## Popular Summary — Verify

A quantum experiment can establish only what its measurements distinguish from a specified alternative. This paper connects finite auxiliary resources with concrete tests of that distinction. Exact calibration curves relate source size and preparation to achievable channel accuracy. Correlation results identify measurement layouts that can separate classical phase mixtures from more general models. An explicit six-coordinate example gives a closed-form distance benchmark. Two statistical tests show how strongly the observation budget depends on the target: one uses hundreds of independent calls, while another needs hundreds of thousands. The analysis states the preparation, readout and stationarity assumptions behind those guarantees. It also tracks the effect of discarded observations and explains how incomplete numerical summaries can miss physical information. These results give experimentalists test specifications and give software developers exact examples for evaluating verification routines. Their practical value lies in making the resource claim, the competing explanations and the required evidence part of one reproducible calculation.

## Popular Summary — Sustain

A device that works once may need additional resources to keep working. Its auxiliary system can accumulate information, require access through local gates, or fail to return to the state needed for the next operation. This paper studies those costs for finite quantum resources. It combines memory and accuracy laws with an explicit circuit that performs two adaptive calls on a four-qubit line. It also identifies when digital control can be reused exactly and distinguishes low entropy gain from a returned auxiliary system. Under energy conservation, the full pattern of coherence transfers becomes essential: matching populations alone can leave a target physically unattainable. Small thermal examples provide exact calibration curves, while repeated-use constructions quantify larger memory requirements. The results support architecture calculations that count initialization, retained memory and replacement supply together. They provide finite constructions and experiment specifications under stated models, rather than claims of laboratory performance or unlimited reuse of a two-call circuit.

## Short abstract for a possible npj Perspective adaptation

Finite quantum resources change what can be constructed, verified and reused. This perspective connects explicit channel designs, observation-based resource tests and the costs of repeated or thermal operation. Examples show how identical classical data conceal different requirements and how finite constructions make those distinctions testable. We outline implications for synthesis software, experiment design and architecture comparisons, while identifying the physical assumptions behind each capability and the further work it enables.

The abstract is at most 70 words. A submission would still need an appropriately condensed and externally contextualized main text.

## Author contribution and AI-use record

Harsh Paresh Mehta supplied the research corpus, determined the scientific questions and directed the scope and revision of the manuscripts. ChatGPT, using the model identified in this session as OpenAI GPT-6 Astra Pro, assisted with scientific organization and explanations, revision of supplied mathematical arguments, source and policy checking, LaTeX preparation, and generation and execution of verification and plotting code in December 2026. Gemini feedback supplied by the author informed the revision; its model version was not supplied. This is substantive assistance, including mathematical and computational work, not only grammar correction.

The affected material includes the explanatory main texts and abstracts, selected rewritten proof appendices, captions, deterministic figure scripts, verification scripts and accompanying preparation documents. The release records distinguish exact rational or interval acceptance checks from floating-point examples. They do not certify that every historical theorem has been independently re-proved.

Before submission, the author should add an accurate account of the human verification actually completed and any earlier AI assistance relevant to the underlying research. No claim that such review has already been completed is inserted here.

**Placement:** combine contributions and AI use for Quantum; put substantive disclosure below Conflicts of Interest for APS and explain research uses with methods; use Acknowledgments with the affected sections for IEEE; use a suitable Methods or disclosure section for Springer Nature, following the selected journal's current guidance. The exact policies and links are in the separate guide.

## Data and code availability — accurate current draft wording

The editable manuscript sources, deterministic figure code, finite inputs and verification outputs accompany this research draft. No experimental hardware data are reported. The package identifies the calculations executed and their scopes. Original code is licensed under MIT; original papers, documentation and data are licensed under CC BY 4.0. The actual public repository URL and archived release DOI will be inserted once assigned.

For a final submission, replace the last sentence with the real release location, version and license or another accurate availability statement accepted by the chosen journal. Do not describe the full historical corpus as independently revalidated merely because the selected checks pass.

## Author information sheet

- Publication name: the draft currently uses Harsh Paresh Mehta; confirm the preferred form.
- Affiliation and city/country: to be supplied by the author.
- ORCID: https://orcid.org/0009-0002-6027-9982. Corresponding email remains to be supplied by the author.
- Funding: insert the actual funding statement; no default declaration is assumed.
- Competing interests: insert the actual financial and non-financial disclosure.
- Related versions: identify any real preprint or earlier submission relevant to the selected paper.
- Public code/data release: record the actual URL, version, license and DOI if one exists.
- IEEE TIT arXiv question: answer from actual submission status.
- IEEE TIT reviewer-AI question: record the author's chosen answer.

## Contribution distinction for a cover explanation

Construct studies how the required task changes constructive source costs. Verify translates specified resource models into operational distance and observation requirements. Sustain studies retained resources across calls and under additional locality, digital-control, return and conservation constraints. Shared definitions or target examples serve these distinct questions; the overview supplies a programme-level explanation rather than an additional claim of novelty for each repeated result.

The unrestricted closed repeated-use baseline in Sustain is attributed to Seth Douglas, *Bath dimension and initial entropy for closed repeated use of a quantum channel*, arXiv:2609.18267v1. Its official record was checked. The paper states its selected fixed-error and constrained-model consequences separately; a full priority analysis remains an author responsibility.
