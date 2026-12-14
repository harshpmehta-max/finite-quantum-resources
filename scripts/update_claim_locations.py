from pathlib import Path
import csv,re
ROOT=Path(__file__).resolve().parents[1]
OUT=ROOT/'papers'
claims={
'Paper_I_Construct':[
('Universal channel-entropy saving','Size compatible channels before committing to a classical implementation','app:entropy','Bistochastic tables; Choi entropy; unrestricted and unital realizations'),
('Exact worst-case rank','Distinguish entropy savings from environment dimension','app:rank','Pure-environment Kraus rank; low-dimensional unital clauses retain their dimension range'),
('Collective table versus full-channel processing','Choose the preserved information in a multi-use specification','app:collective','Table histories and full coherent channel simulation are separate tasks'),
('Identical pairwise support data, different exact ranks','Retain higher incidence structure in design tools','app:geometry','Exact flat incidence tables over the stated finite fields'),
('A noisy construction at the absolute dimension floor','Convert an allowed table tolerance into a certified size reduction','app:noise','Maximum-column total variation; not an arbitrary fixed-channel diamond guarantee'),
('Arbitrary stationary priors and simultaneous orthogonalization','Extend the stationary model beyond one-spike examples with explicit marginal repair','new12:sec:finite-simplex','Full-support finite priors; comparison with a finite transport profile; sharp order of the remainder'),
('Stationary traffic and the tent law','Include the input prior in source budgeting','app:stationary','Weighted Choi entropy and preserved stationary state; no thermal-operation assumption'),
('Three loss architectures and the rank cliff','Specify loss on coherent inputs as well as on basis states','app:loss','Coherent completion, measured flag and independent erasure have different feasible sets'),
('Routing-temperature transition','Quantify the source cost of softening forbidden transitions','app:temperature','Transport regularization parameter; projective-plane binary cost')],
'Paper_II_Verify':[
('Exact flat-bath and spectrum calibration','Test source-size and source-state accuracy against known optima','app:flat','Normalized flat matrix bath or specified spectrum; full-channel half diamond norm'),
('A common exact finite implementation near depolarization','Provide a guaranteed feasible neighborhood for synthesis','app:ball','Unital trace-preserving Hermiticity-preserving affine space'),
('Four-coordinate representation and eight-overlap threshold','Choose informative correlation measurements','app:correlations','Scalar phases versus tracial unitary correlations; edges are measured overlaps, not shots'),
('Exact visibility boundary and finite-size cost','Distinguish weighted classical realizability from normalized finite hardware','app:boundary','Specified four-coordinate visibility ray; logarithmic exponent is not a constant-factor estimate'),
('Operational minimax and retention rules','Translate a witness into a channel-error or loss-aware certificate','app:retention','Comparison set, edge retention and accepted score model are fixed'),
('Exact equatorial visibility and operational distance','Use an attained endpoint and an exact channel-distance floor','new6:m6:F10','Specified complex six-port ray; tracial comparison; 31-row interval certificates'),
('A 396-call five-port test','Exclude a flat bath of dimension at most two with basis observations','new2:thm:396-shots','Stationary independent calls; normalized trace bath; ideal preparation/readout; sufficient budget'),
('Exact 364448-use cap-13 test','Use a fully specified finite resource decision procedure','app:shots','One fixed freshly implemented alternative channel; ideal preparation and measurement; two five-percent risks'),
('36-level irrational-Weyl approximation cost','Benchmark approximation algorithms beyond Kraus rank','app:weylverify','Normalized finite matrix baths; explicit target'),
('Global projection and purity tests','Check physical structure beyond feasible numerical moments','app:mub','Complete Weyl mutually unbiased bases; odd-prime classification'),
('Physical finite-moment twins','Identify information absent from any fixed number of those summaries','app:twins','Global power sums and rowwise traces; tuple tail area, not a comparison of support optima')],
'Paper_III_Sustain':[
('Sharp fixed-error repeated-use threshold','Budget memory for an entire sequence at fixed accuracy','app:memory','Unrestricted closed physical baths; Douglas baseline; universal tolerance below one half'),
('Matched local Weyl depth-memory law','Trade local interaction depth against retained-memory excess','app:locality','Two-dimensional continuous nearest-neighbor gates; counted resources; depth fixed before horizon'),
('Two adaptive Pauli calls in six layers','Compile an explicit four-qubit finite circuit benchmark','app:pauli','Two calls; three bath qubits; continuous elementary two-qubit gates; initialized mixed state'),
('Reusable digital eigenprogram classification','Determine which phase controls permit a finite exact program','app:arithmetic','Clifford+T; arbitrarily initialized counted eigenprogram; preparation not supplied for free'),
('Return boundaries and faithful stationarity','Separate low entropy gain from true reuse','app:return','Universal exact return and faithful same-gate stationary clauses have their own hypotheses'),
('Fresh supply and reset accounting','Account for exported information and replacement registers','app:reset','Retired registers and joint reset charge are counted'),
('Full shell compatibility and matched one-use thermal cost','Check coherence and spectrum requirements under energy conservation','app:thermal','Finite Gibbs bath; conserving unitary; specified balanced exchange family'),
('A thermal error floor and a physical same-population comparator','Measure coherence transfers that restricted observations miss','app:ls','Finite Gibbs baths; degenerate-system 1/1764 lower bound; explicit temperature-dependent extension'),
('Exact qubit beta-swap profile','Calibrate finite thermal dimension against an attained error curve','app:betaswap','Fixed positive gap and inverse temperature; strict energy conservation; dimension counted'),
('A common-shell test for multi-round records','Exclude records passing separate scalar forward/reverse checks','app:commonshell','Conditional sector experiment; CHSH=3 belongs to a nonphysical comparison table'),
('Shrinking-intensity thermal memory','Budget rare-event repeated thermal processing','app:shrinking','Horizon-first triangular limit; matched order, not a universal exact coefficient')]
}
rows=[]
for file,items in claims.items():
    aux=(OUT/(file+'.aux')).read_text()
    for title,impact,label,scope in items:
        m=re.search(r'\\newlabel\{'+re.escape(label)+r'\}\{\{([^}]+)\}\{([^}]+)\}',aux)
        assert m,(file,label)
        rows.append(dict(paper=file+'.pdf',scientific_claim=title,impact=impact,
                         local_proof_appendix=m[1],appendix_start_page=m[2],
                         tex_label=label,scope=scope))
with (ROOT/'catalogue/selected_claims.csv').open('w',newline='',encoding='utf-8-sig') as out:
    w=csv.DictWriter(out,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
print('Mapped',len(rows),'scientific claim groups to local appendices.')
