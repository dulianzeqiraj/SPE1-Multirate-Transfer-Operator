# Superseded scripts

These two scripts reproduce the tensor-train section of the submitted version of the
article: run_tensortrain_uq.m builds the response tensor from a closed-form expression
over a memory time scale, a saturation and a stress, and figuresTT.m draws the figure
the submitted version carried. The revised article replaces that construction with
the field-scale campaign of src/mrst/run_field_uq3.m and src/operator/run_uq_priors3.m.
They are kept only so that the statement in the response to the reviewers about the
submitted construction can be checked; run_all does not call them.
