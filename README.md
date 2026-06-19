# Discrete_Turing

Angela Monti Institute for Applied Mathematics (IAC), CNR, Bari, Italy. Mail: angela.monti@cnr.it

Discrete Turing is a Matlab routine (version R2024b) that reproduces the figures of

A. Monti, F. Diele, C. Marangi, Matrix-oriented splitting methods for discrete Turing instability in the Gierer–Meinhardt model (preprint, 2026).

The repository contains:
- gm_ic.mat data file for the initial conditions used for the spatial patterns of **Figure 1**
- The scripts starting with `script_` that are used to reproduce **Figure 1** and to compare computational cost
- make_gierer_motivating_figures.m **Fig. 2 & 3**
- gm_IE_S_figures_45.m	**Fig. 4 & 5**	IE–S	Parameter-plane region maps (mesh-independent algebraic test, Eq. 7.1). Fig. 4 = Example 1, Fig. 5 = Example 2.
- gm_EX_S_Fi_figures_67.m **Fig. 6 & 7**	EX–S	Modal F₁/F₂ diagnostic margins vs ht (Eqs. 7.6–7.7). Fig. 6 = Example 1, Fig. 7 = Example 2.
- gm_EXS_figures_89.m **Fig. 8 & 9**	EX–S	Fixed-mesh region maps (mode-by-mode Jury test, Eq. 7.5). Fig. 8 = Example 1, Fig. 9 = Example 2.
- gm_IES_green_coverage_fig10.m **Fig. 10**	IE–S	Green-coverage curves Gˢ(ht) (Eq. 7.8).
- gm_EXS_green_coverage_fig11.m **Fig. 11**	EX–S	Green-coverage curves Gˢ(ht) (Eq. 7.8).

Colour convention (Table 8, used by the region-map scripts)
green = correct detection; orange = spurious discrete instability (J₂); blue = suppressed continuous instability; gray = correct non-Turing agreement; white = homogeneous-mode inadmissible (excluded from the comparison). Black curve = continuous Turing boundary; red curve = discrete Turing boundary; crosses = continuous Turing region; yellow dot = (a1,b1) or (a2,b2).

Benchmark parameters (Eqs. 4.12–4.13)
Example 1 (Turing-stable, IMEX spurious pattern): Du=1, Dv=12, gamma=10, c=0.4, (a1,b1)=(2, 0.15)
Example 2 (genuine continuous Turing): Du=1, Dv=160, gamma=5, c=1.0, (a2,b2)=(0.6933, 2)

The routine has been implemented and developed by Angela Monti and Fasma Diele. It can be used under the conditions of CC-BY-NC 2.0.

When utilizing this codebase, please cite the following publication

A. Monti, F. Diele, C. Marangi, Matrix-oriented splitting methods for discrete Turing instability in the Gierer–Meinhardt model (preprint, 2026).

The complete description of the model and numerical methods is available in the cited publication.
