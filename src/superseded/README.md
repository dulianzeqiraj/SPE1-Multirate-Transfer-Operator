# Superseded scripts

These scripts belong to the earlier versions of the article and are not called
by run_all. They are kept so that statements about those versions, in the
article and in the responses to the reviewers, can be checked.

- ttsvd_nd.m, ttEval.m: the tensor-train decomposition and its evaluation.
  compare_tt_interp_r1.m (src/operator) still uses them, on the stored
  campaign of the first revision in results_r1/.
- run_field_uq3.m, run_uq_priors3.m, figuresUQ3.m, check_product_reduction.m,
  run_tensortrain_uq.m, figuresTT.m: the uncertainty analysis of the earlier
  versions.
- run_minc_field.m, run_minc_fine.m, run_minc_baselines.m, run_field3d.m,
  run_dp_baseline.m, figuresMINC.m, figuresField3D.m: the sector runs of the
  first revision, made with the calibration that the second revision replaces.
- run_dfm_reference.m, run_dfm_oos.m, figuresDFM.m: the resolved fracture
  reference of the first revision.
- run_ad_memory_validation.m, run_ad_gap.m: the comparison of the two solvers
  in the first revision.
- run_stress_transfer.m, run_stress_axes.m, figuresStress.m, run_fixedstress.m,
  run_fixedstress_poro.m, figuresFS.m: the stress dependence at a prescribed
  stress and the separate poroelastic problem of the first revision, replaced
  by the coupled sector case (run_sector_coupled.m).

Several of them call functions as they were in the first revision and will not
run against the present src/mrst and src/operator without those versions, which
are in the history of the repository.
