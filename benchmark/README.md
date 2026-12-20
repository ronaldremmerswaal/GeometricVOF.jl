# Benchmarks

Run the reproducible 2D VOF suite from the repository root:

```sh
julia --project=benchmark -e 'using Pkg; Pkg.instantiate()'
julia --project=benchmark benchmark/benchmarks.jl
```

It measures allocating and workspace-based planar/parabolic polygon clipping,
polygon–polygon clipping, half-space, level-set, and parabolic area evaluation,
parabolic moments, planar moments and second moments, volume-to-plane-shift
inversion, and LVIRA, MOF, PMOF, and
PLVIRA reconstruction, including an LVIRA sweep over all partial cells of a
64×64 grid. Benchmark setup is outside the timed region; compare the minimum
time and allocation estimate on the same machine and Julia version.
