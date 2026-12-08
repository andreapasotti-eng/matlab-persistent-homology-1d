# 1D Persistent Homology in Pure MATLAB / GNU Octave

Pure-MATLAB/Octave implementation of 1D Topological Data Analysis (superlevel-set Persistent Homology on Gaussian Kernel Density Estimates with Elder-Rule component tracking) to quantify mode births, deaths, persistence values, and bimodality without arbitrary histogram thresholds.

## Features

- **Zero external toolbox requirements** — automatically uses `ksdensity`/`bwconncomp` when available or falls back to built-in pure Gaussian KDE + 1D connected-components
- Callable function `result = persistent_homology_1d(data, 'Name', Value, ...)` in `src/`
- Scale-invariant Elder-Rule connected-component tracking across KDE superlevel sets
- Outputs mode locations, birth/death density levels, persistence ratio, and optional diagnostic 2x2 plot (`Persistence Diagram`, `Barcode`, `KDE`, `Component Evolution`)

## Requirements

- MATLAB core or GNU Octave (zero extra toolboxes/packages required)

## Quick Start

```matlab
addpath('src', 'examples');
run('examples/demo_persistent_homology.m');
```

## License

MIT License — see [LICENSE](LICENSE).
