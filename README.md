# Karst structural recovery | synthetic benchmarks v1.1.0

Guanping An, Jinna Chen, Tingqiao Yang and Tao Huang  
School of Environmental Science and Engineering, Southwest Jiaotong University

This repository evaluates the recovery of prescribed three-dimensional karst networks. At a fixed number of attempts per group, it compares a single fitted geological model with a set of conditional realizations. Coverage depends on how much volume is prioritized for inspection. A separate crossing score and a spatially located graph score test recovery of specific features.

- [Software licence](LICENSE) · [Data licence](DATA-LICENSE.md) · [Citation metadata](CITATION.cff)
- Supported by the National Natural Science Foundation of China, grant 42277043.
- The archive uses synthetic records only. It is self-contained and makes no network calls during analysis.
- `expected/tables` contains 21 reference tables, including five per-network score files. Computed outputs go to separate directories. Paths and identifiers are relative to the root of this release.
- Use `python scripts/check_release.py` to check input hashes. After analysis, `python scripts/check_release.py --results` compares all 21 result tables against the supplied reference values.

## Recompute the synthetic results

```sh
conda env create -f environment.yml
conda activate karst-recovery
python reproduce_all.py --synthetic --jobs 4
```

Use a normal Python session with assertions enabled. The environment files record versions used in this study. The primary run used Windows x64. Routes, graph tie breaking, floating-point sums and percentiles can be sensitive to implementation versions. This release was tested with an existing matching scoring environment. Building the two environments from a new installation is a separate check.

The default command regenerates twelve path controls, checks all 4,608 archived initial paths, field digests, assignments and screening decisions against the supplied simulation, scores every batch and recomputes group contrasts, bootstrap limits, sign flips, omissions, component exchanges and nested allocation estimates. It rebuilds the synthetic figures (1–6, 9, S1–S3 and S5–S7) and Tables 1–4 and S1–S6, S8 and S9. Table 2 is a supplied definition sheet. No TeX installation is needed to compute scores and draw the figures. Generated tables are editable TeX. Analytical results are in results/tables and figure PDFs are in source/figures.

## Rebuild paths or refit the synthetic surfaces

```sh
python reproduce_all.py --synthetic --reroute --jobs 4
conda env create -f environment-gempy.yml
python reproduce_all.py --synthetic --refit /full/path/to/karst-fit/python --jobs 4
```

Run the second Python command from karst-recovery and replace the interpreter path with the absolute executable in karst-fit. On Windows use python.exe. The refit option implies rerouting. These options overwrite the extracted working copy's caches. Keep the original archive. Reduce jobs on a machine with little memory. Check SHA256SUMS before changing inputs. Timing is hardware dependent. The spanning tree requires more memory per concurrent process. This is a matched search-count experiment, with no claim of equal elapsed time.

## Inputs and audit trail

- experiments/model.json fixes observation, geology and field seeds, errors, priors and routing cost. experiments/metrics.json preserves the initial scoring configuration. experiments/design.json records the extension and precision targets. The original bootstrap stream starts at 20261213. Additional contrasts and nested draws use 20261214 and 20261215.
- data/geology holds model inputs and the fitted arrays. The solver reads only measured points, axes and settings. data/truth holds labelled reference polylines and events for evaluation. The exact-geology arm may use the prescribed geological surfaces. No path search uses the reference polylines.
- data/paths/primary.jsonl.gz retains only the 4,608 G1 and G2 records used to check the original paths. Batch files store one network per line, with two paths, member, field, seed and screening flags. The initial, fresh, tree, allocation and exchange batches have 4,608, 1,920, 1,536, 7,680 and 2,304 generated networks respectively. The 384 G1 rows repeated in allocation_networks.csv are shared controls. The five batches contain 18,048 network-generation attempts after accounting for schedule reuse. Some paths may coincide. The fresh batch contains V2 groups 13–30 and V4 groups 1–12.
- evidence carries frozen results, design assignments and maps. The scoring script verifies the original paired groups, archived contrasts and allocation schedules before reporting results. Geology panels and Table S9 use supplied geological summaries. The historical fine-grid check, step checks and prior variants are archived sensitivities. They are not new simulations in this workflow.
- The core modules implement measurement and simulation in inputs.py, geology.py, implicit.py and indicator.py, generation in route.py, metrics in geometry.py, topology.py and evaluate.py, and group inference in analysis.py. scripts/charts.py and scripts/tables.py produce the displays. Tables S2–S4 and S8 retain unrounded input values in their corresponding CSVs up to the recorded precision.

## Reading the results

In contrasts.csv filter study = V2O2_combined and scope = all. The G2 minus G1 effects are about +0.4461 percentage points for coverage_20 and −9.7917 for hit60_pct. The fresh sample is V2O2_fresh. Its coverage change is about +0.1393. Keep the initial and fresh blocks separate when assessing replication. The combined block reuses both. Joint rows use the common passing fields. Own rows use each arm's survivors in paired nonempty groups. A failed screen is never silently converted into a zero-valued outcome.

Coverage suffixes 10, 20, 50 and 100 mean volume limits of 0.10%, 0.20%, 0.50% and 1.00%. The normalized integral uses linear interpolation between those limits. Distances are metres. A missing crossing is an infinite distance. The graph check preserves terminal labels, parallel edges and cycles. V4 has no nonterminal branch. Interpret only its unlocated graph result. All reported intervals are marginal paired percentile intervals. A group is the sampling unit. Fields, allocation offsets and bootstrap draws do not add groups.

Check paired.csv for each group, leave_one_out.csv for deletions, screening.csv for populations, generator_interaction.csv for paired differences of construction effects, nested.csv for two-stage allocation resampling and factorial.csv for the four component combinations. Display numbers may differ slightly from differences between rounded column means.

## Optional timing check

The files in expected/profiling are one-machine measurements for V2 O2, group 1. Use separate processes for `python scripts/profile_cost.py a1`, `python scripts/profile_cost.py tree` and, in the GemPy environment, `python scripts/profile_cost.py fit`. The timed regions exclude the first warm-up call. Routing uses 32 matched G1 fields with precomputed costs and noise. Fitting includes temporary local file I/O for the fitted surface and eight perturbed fits. These timings do not estimate end-to-end experiment time.
