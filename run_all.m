function run_all()
% Author: Dulian Zeqiraj, Department of Energy Resources, Faculty of
% Geology and Mining, Polytechnic University of Tirana.
% Contact: dulian.zeqiraj@fgjm.edu.al
%
%RUN_ALL  Reproduce every result and figure of the article, second revision.
%
%   Runs the pipeline in dependency order and writes .mat results to results/
%   and 600 dpi figures to figures/, relative to the package root. MRST is
%   needed for most stages (see mrst_root.m). The whole pipeline takes several
%   hours; the stages can be run on their own in the order
%   below, and the stored results in results/ are those of the article.

setup;
t0 = tic;
stage = @(k, name) fprintf('\n===== %2d/17  %s =====\n', k, name);
stage(1,  'Resolved imbibition of one block, to equilibrium');   run_imb_truth;
stage(2,  'Multirate spectrum and single rate');                 fit_operators;
stage(3,  'Nested shells calibrated on the same curve');         fit_minc_shells;
stage(4,  'Validation: resolved cases outside the calibration'); run_validation_suite('all');
stage(5,  'The two forcings against the resolved cases');        score_forcing('all');
stage(6,  'Kazemi closure and nested shells on the same cases'); score_kazemi;
stage(7,  'Water balance of the sequential transfer step');      run_mass_balance;
stage(8,  'Sequential solver: grid and time step');              run_seq_convergence(84);
stage(9,  'Slab sector: closures, prescribed stress, cost');     run_slab_cases('all');
stage(10, 'Fully implicit model on the slab');                   run_fi_slab('all');
stage(11, 'Three-dimensional sector, target form and Kazemi');   run_sector3d('all');
stage(12, 'Sectors with the kernel in the supply form');         run_supply_cases('all');
stage(13, 'Coupled depletion');                                  run_sector_coupled('all'); run_sector_coupled('supply');
stage(14, 'Response surfaces in two groups');                    run_uq_surface('all'); run_uq_surface('supply');
stage(15, 'Recovery distributions');                             run_uq_analysis;
stage(16, 'Tensor train against grid interpolation (stored campaign of the first revision)'); compare_tt_interp_r1;
stage(17, 'Figures 1 to 8 (600 dpi)');
figureWorkflow; figuresCalibration; figuresValidation; figuresVerification;
figuresSlab; figuresSector3D; figuresCoupled; figuresUQ;
fprintf('\nAll results and figures reproduced in %.1f minutes.\n', toc(t0)/60);
end
