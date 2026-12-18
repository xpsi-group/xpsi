# Fast example: run outputs

The MultiNest runs in this folder are used by the Post-processing and
Importance sampling tutorials and by `xpsi/tests/test_postprocessing.py`. 
If the runs are redone, update those as well.

## Nested sampling runs

`ST_live_1000_eff_0.3_seed0*` and `ST_live_1000_eff_0.3_seed42*` were made in
December 2026 with `Modules/main.py` with these
changes to the sampler settings in `runtime_params`:

- `n_live_points = 1000`
- `n_iter_before_update = 100`
- `max_iter = -1` (no limit)
- `seed` and `LHS_seed`: 0 or 42, as in the file name

All other settings are as in `main.py` (`sampling_efficiency=0.3`,
`evidence_tolerance=0.1`, `multimodal=False`,
`importance_nested_sampling=False`, `const_efficiency_mode=False`).


## Importance-sampled run

`ST_live_1000_eff_0.3_seed42_importance_sampled_likelihood_change.txt` is the
seed42 run importance-sampled to the likelihood of
`Modules/main_IS_likelihood.py` (spin frequency 310 Hz instead of 314 Hz), with
the commented-out `importance(...)` call (`likelihood_change=True`) in the
Importance sampling tutorial. It is kept here because that step takes a while.
