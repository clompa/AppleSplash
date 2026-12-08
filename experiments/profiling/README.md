# Profiling workload

`/home/clompa/spaces/AppleSplash/AppleSplash_openmp/experiments/profiling/06_dam_break_circle_3s.json`
copies `/home/clompa/spaces/AppleSplash/AppleSplash_main/experiments/29nov_milestone/06_dam_break_circle.json`.
Only `time.duration` changes, from 6 to 3 simulated seconds. Frame output, adaptive
timestep policy, fluid resolution, boundary sampling, and numerical settings are
preserved. This is a dynamic-circle dam break with sequential two-way coupling.

Temporary profiling tools and instrumented source copies live in
`/home/clompa/spaces/AppleSplash/AppleSplash_openmp/artifacts/profiling/`.
Run directories live under `/home/clompa/spaces/AppleSplash/AppleSplash_openmp/outputs/`.
The temporary tools are ignored by Git; the workload is intended to be tracked.
The ordinary experiment launcher accepts this input with `--config`; its named
configuration discovery does not currently search the profiling directory.

Keep workload parameters fixed when comparing implementations. Check numerical
completion and iteration counts alongside speed. Successful solver completion
does not establish fluid–object containment or physical calibration.
