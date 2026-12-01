# SPE-1 Code Package: A Stress-Dependent Multirate Transfer Operator for Black-Oil Simulation of Naturally Fractured Reservoirs

This package reproduces every number and every figure of the article
"A stress-dependent multirate transfer operator for black-oil simulation of
naturally fractured reservoirs" (SPE Journal, manuscript SJ-0726-0152, second
revision). Every reported quantity is computed by a run of the scripts below;
nothing is hardcoded. The stored files in results/ are those of the article.

## Author

Dulian Zeqiraj
Department of Energy Resources, Faculty of Geology and Mining,
Polytechnic University of Tirana, Albania
Email: dulian.zeqiraj@fgjm.edu.al

## Requirements

- MATLAB R2026b (the version the results were produced with).
- Statistics and Machine Learning Toolbox, for quantile and corr in
  run_uq_analysis.
- MRST 2026a (MATLAB Reservoir Simulation Toolbox), free from
  https://www.sintef.no/projectweb/mrst/ (see Setup). Modules used: ad-core,
  ad-props, ad-blackoil, incomp, dual-porosity, vemmech, ad-mechanics.

## Setup

Make MRST reachable in ONE of two ways:

1. Place the MRST-2026a folder (the one that contains startup.m) inside
   this package, next to setup.m; or
2. Set the environment variable MRST_ROOT to your MRST path, e.g. in
   MATLAB: setenv('MRST_ROOT','C:\path\to\MRST-2026a').

## Reproducing the article

From MATLAB, with this package root as the current directory:

    run_all

This runs the pipeline in dependency order and writes results (.mat) to
results/ and figures (.png, 600 dpi) to figures/. It takes several hours.
The random samples are seeded, so the reported numbers are reproduced
exactly. Individual stages can be rerun on their own in the order run_all
prints.

## What the package contains

| Folder | Content |
|---|---|
| src/operator | calibration of the kernel (run_imb_truth, fit_operators, fit_minc_shells), the kernel under its two forcings (kernelResponse, kernelSupply), the Kazemi step response (kazemiResponse), the recovery distributions (run_uq_analysis), the workflow figure |
| src/resolved | resolved one- and two-dimensional block models (imbBlock1D, imbBlock2D), the resolved fracture band (dfmBand), the validation suite and its scoring (run_validation_suite, score_forcing, score_kazemi) |
| src/mrst | the sequential slab solver (mincFieldEval), the fully implicit transfer class and model (MultirateMemoryTransferFunction, TwoPhaseOilWaterModelDPMemory), the sector driver with geomechanics (sectorFI), and the drivers of every sector study |
| src/figures | the figure scripts |
| src/superseded | scripts of the earlier versions of the article that the second revision no longer uses, kept so that statements about those versions can be checked |
| results | stored results of the second revision |
| results_r1 | stored results of the first revision that the comparison of compare_tt_interp_r1 reads |
| docs | stored audit of the transfer update of the first revision |

## Output-to-article mapping

| Script | Article result |
|---|---|
| figureWorkflow | Fig. 1 |
| run_imb_truth, fit_operators, fit_minc_shells, score_kazemi, figuresCalibration | Section 2.2, Table 1, Fig. 2 |
| run_validation_suite, score_forcing, score_kazemi, figuresValidation | Sections 3 and 4.1, Table 2, Fig. 3 |
| run_mass_balance, run_fi_slab('balance') | Section 5.1 |
| run_seq_convergence, run_fi_slab('dt', 'grid', 'comp', 'sigmap'), figuresVerification | Sections 5.2 and 5.3, Fig. 4 |
| run_slab_cases('timing') | Section 5.4 |
| run_slab_cases('deploy', 'stress'), run_supply_cases('slab', 'fislab', 'stress'), run_fi_slab('closures'), figuresSlab | Section 6.1, Fig. 5 |
| run_sector3d, run_supply_cases('sector'), figuresSector3D | Sections 6.2 and 6.3, Fig. 6 |
| run_sector_coupled, figuresCoupled | Sections 4.2 and 6.4, Fig. 7 |
| run_uq_surface, run_uq_analysis, figuresUQ | Section 7, Fig. 8 |
| compare_tt_interp_r1 | Supplementary Material, Table S-9 |

## The two solvers

mincFieldEval.m is a sequential solver for the slab sector: incompressible
fracture flow with implicit pressure and explicit upwind saturation, and the
transfer applied in closed form within each transport sub-step, so that the
water leaving the fracture equals the water entering the matrix to round-off.
The explicit update of the first revision is kept as scheme = 'explicit' so
that the two can be compared (run_mass_balance).

MultirateMemoryTransferFunction.m and TwoPhaseOilWaterModelDPMemory.m put the
same operator into the fully implicit dual-porosity model of MRST. The memory
states are eliminated from the nonlinear system through their closed-form
implicit update, so the transfer is implicit in the fracture saturation and
adds no unknown. The model class also carries the coupling of the pore volumes
to geomechanics, by a fixed-stress split or monolithically (sectorFI).

Both take the kernel in either of its two forcings: 'target', the convolution
of a segregated fracture, and 'supply', for a dispersed fracture flow.

## License

MIT License, Copyright (c) 2026 Dulian Zeqiraj. See LICENSE.
