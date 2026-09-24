function run_all()
% Author: Dulian Zeqiraj, Department of Energy Resources, Faculty of
% Geology and Mining, Polytechnic University of Tirana.
% Contact: dulian.zeqiraj@fgjm.edu.al
%
%RUN_ALL  Reproduce every result and figure of the SPE-1 article, revised version.
%
%   Runs the pipeline in dependency order and writes .mat results to results/
%   and 600 dpi figures to figures/, relative to the package root. MRST is
%   required for the src/mrst stages (see mrst_root.m). The 315-run field
%   campaign of run_field_uq3 takes about 1.8 hours on four parallel workers;
%   the other stages are shorter.

setup;
t0 = tic;
stage = @(k, name) fprintf('\n===== %2d/19  %s =====\n', k, name);
stage(1,  'Resolved single-block imbibition');                 run_imb_truth;
stage(2,  'Multirate spectrum by nonnegative least squares');  fit_operators;
stage(3,  'Nested-shell MINC calibrated on the same curve');   fit_minc_shells;
stage(4,  'Kazemi dual-porosity baseline');                    run_dp_baseline;
stage(5,  '3D black-oil forecast spread');                     run_field3d;
stage(6,  'MINC field deployment, 60 output steps');           run_minc_field;
stage(7,  'MINC field deployment, 600 output steps');          run_minc_fine;
stage(8,  'Nested shells at field scale, and the cost');       run_minc_baselines;
stage(9,  'Stress-dependent operator');                        run_stress_transfer;
stage(10, 'Stress and memory axes, compaction modulus');       run_stress_axes;
stage(11, 'Lumped depletion model of Appendix B');             run_fixedstress;
stage(12, 'Fixed-stress split: convergence study');            run_fixedstress_poro(1);
stage(13, 'Fixed-stress split: consolidation at 30 MPa');      run_fixedstress_poro(30);
stage(14, 'Dependence on Kni*b0 only');                        check_product_reduction;
stage(15, 'Field campaign: 315 grid runs, 250 Monte Carlo');   run_field_uq3('all');
stage(16, 'Six spacing priors through the surrogate');         run_uq_priors3;
stage(17, 'Resolved discrete-fracture reference');             run_dfm_reference; run_dfm_oos;
stage(18, 'Fully implicit AD deployment and its gap');         run_ad_memory_validation; run_ad_gap;
stage(19, 'Figures 1 to 7 (600 dpi)');
figureWorkflow; figuresStress; figuresFS; figuresUQ3; figuresField3D; figuresMINC; figuresDFM;
fprintf('\nAll results and figures reproduced in %.1f minutes.\n', toc(t0)/60);
end
