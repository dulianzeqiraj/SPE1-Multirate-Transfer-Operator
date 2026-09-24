# SPE-1 Code Package: A Stress-Dependent Learned Multirate Transfer Operator for Field-Scale Black-Oil Simulation of Naturally Fractured Reservoirs

This package reproduces every number and every figure of the article
"A stress-dependent learned multirate transfer operator for field-scale
black-oil simulation of naturally fractured reservoirs" (SPE Journal,
manuscript SJ-0726-0152, revised version). Every reported quantity is
computed by an actual run of the scripts below; nothing is hardcoded.

## Author

Dulian Zeqiraj
Department of Energy Resources, Faculty of Geology and Mining,
Polytechnic University of Tirana, Albania
Email: dulian.zeqiraj@fgjm.edu.al
Phone: +355 69 27 72 268

## Requirements

- MATLAB R2026a (the version the results were produced with).
- Statistics and Machine Learning Toolbox, for quantile and corr in
  run_field_uq3 and run_uq_priors3.
- Parallel Computing Toolbox is optional: run_field_uq3 uses parfor, which
  runs serially without it.
- MRST 2026a (MATLAB Reservoir Simulation Toolbox), free from
  https://www.sintef.no/projectweb/mrst/ (see Setup).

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
results/ and figures (.png, 600 dpi) to figures/. The 315-run field campaign
of run_field_uq3 takes about 1.8 hours on four parallel workers; the other
stages are shorter. The Monte Carlo sample and the bootstraps are seeded, so
the reported numbers are reproduced exactly. Individual stages can be rerun on
their own in the order run_all prints.

## Output-to-article mapping

| Script | Article result |
|---|---|
| run_imb_truth, fit_operators | Resolved imbibition and the fitted multirate spectrum (Section 2.1) |
| figureWorkflow | Fig. 1 |
| run_stress_transfer, run_stress_axes, figuresStress | Fig. 2, Table 2, Section 3.3 (stress and memory axes, compaction modulus interval) |
| run_fixedstress_poro(1), run_fixedstress_poro(30), figuresFS | Fig. 3, Section 3.4 (convergence study at 1 MPa, consolidation at 30 MPa) |
| run_fixedstress | Appendix B (lumped depletion model) |
| check_product_reduction | Section 4.1 (the response depends on Kni and b0 only through their product) |
| run_field_uq3, ttsvd_nd, ttEval, run_uq_priors3, figuresUQ3 | Fig. 4, Tables 3 to 5, Section 4 |
| run_field3d, figuresField3D | Fig. 5, Table 6, Section 5.1 |
| run_minc_field, run_minc_fine, mincFieldEval, figuresMINC | Fig. 6, Table 7, Section 5.2 |
| run_ad_memory_validation, run_ad_gap | Table 8, Section 5.3 |
| run_dfm_reference, run_dfm_oos, figuresDFM | Fig. 7, Section 5.4 (in-sample fits, frozen spectrum, rolling-origin test) |
| run_dp_baseline | Section 5.5 |
| fit_minc_shells, run_minc_baselines | Table 1, Section 5.6 (nested-shell baseline, cost) |

The scripts under src/superseded reproduce the tensor-train construction of the
submitted version, which the revision replaces; they are kept so that the
statement in the response to the reviewers about that construction can be
checked.

## The fully implicit transfer class

MultirateMemoryTransferFunction.m and TwoPhaseOilWaterModelDPMemory.m
(src/mrst) integrate the learned multirate operator into MRST's fully
implicit automatic-differentiation dual-porosity framework: J memory
states per cell are eliminated from the nonlinear system through the
closed-form implicit update m_k = (m_k0 + dt*alpha_k*Sw)/(1 + dt*alpha_k),
so the transfer is implicit in the fracture saturation with no additional
unknowns. run_ad_memory_validation.m compares the class with the
sequential MINC solver on an identical field, and run_ad_gap.m decomposes
the difference between the two into time discretization, compressibility
and well model.

## License

MIT License, Copyright (c) 2026 Dulian Zeqiraj. See LICENSE.
