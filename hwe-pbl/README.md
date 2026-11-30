# BIG-GAME AP Biology Unit 7 PBL: Natural Selection
Cross-curricular: AP Bio Topic 7 + AP Statistics Chi-Square Goodness of Fit
Portfolio Demo for PBL Science Teacher Application
Driving Phenomenon: Hurricane-driven trait shifts in *Anolis* lizard populations
Driving Question: How can we use population genetics and statistical inference to disentangle natural selection, genetic drift and gene flow?

> BIG-GAME framing: Mission UNAAF EVO‑01: Population Genomics Field Investigation

## Live Demo Links
- Student-facing browser lab (static HTML): [PASTE YOUR GITHUB PAGES URL]
- Jupyter simulation notebook (computational deep dive): run locally / Binder

## Repository Structure
hwe-pbl/
├── README.md
├── teacher_guide/
├── student_materials/
├── simulation_notebooks/
├── rubric/
└── assets/


## Core PBL Design
- Mission game loop: Gate 1 → Gate 2 → Gate 3 → Final CER portfolio
- Fading cognitive scaffolding (S0–S4)
- Formative gate checks + summative BIG-GAME 4-dimension rubric
- Misconception-targeted checkpoints (teleology, HWE null misinterpretation, drift/selection confusion, cladogram polarity)

## Tech Notes
- `evo01_popgen_simulation.ipynb`: population genetic simulation (HWE, selection, drift, migration, chi-square GOF)
- `config_popgen.yaml`: student-editable parameter file, NO CODE EDITING REQUIRED
- `helper_popgen.py`: backend calculation functions
- All simulation outputs export CSV + plots for student portfolio evidence

## Student Data & Privacy
This computational workflow runs locally (Jupyter / Binder). No central server collects student work. Students export plots, CSV and notebook snapshots into their squad portfolio.

## Alignment
AP Bio CED: 7.2,7.3,7.4,7.5,7.6,7.7,7.9
AP Stats CED: Chi-square GOF, null hypothesis, p-value, replication, sampling variability

## How to cite this demo
This is an original PBL instructional prototype inspired by BIG-GAME(Tramonti et al., 2024) serious game framework and OpenSciEd storyline principles.

## References
[1] Tramonti, M.; Dochshanov, A. M.; Callaghan, P. Game on for Climate Action: Big Game Delivers Engaging STEM Learning. *Education Sciences* 2024, 14, 893. https://doi.org/10.3390/educsci14080893

