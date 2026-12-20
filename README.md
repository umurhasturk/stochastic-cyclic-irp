# stochastic-cyclic-irp

C++20 implementation for:

> **Stochastic cyclic inventory routing with supply uncertainty: A case in green-hydrogen logistics**  
> Umur Hasturk, Albert H. Schrotenboer, Evrim Ursavas, Kees Jan Roodbergen  
> *Transportation Science*, Vol. 58, No. 2, pp. 315–339, 2024  
> DOI: [10.1287/trsc.2022.0435](https://doi.org/10.1287/trsc.2022.0435)

## Overview

This repository implements the stochastic cyclic inventory routing problem with uncertain customer demand and green-hydrogen production.

Included components:
- **Column generation (`scirp_core`)**: deterministic instance generator, cyclic replenishment schedule enumeration, base-stock precomputation, exact DP TSP routing, and chance-constrained subset/column pool construction.
- **Set-partitioning MIP (`scirp_gurobi`)**:
  - **Exact (`exact`)**: minimizes customer-side routing, emergency, and holding costs.
  - **Regularized grid search (`grid`)**: balances daily expected outflow and variance via penalty weights `(η₁, η₂)` before solving the producer MDP.
- **Producer-inventory MDP (`producer_mdp`)**: average-cost cyclic value iteration with a relative span stopping criterion, followed by long-run Monte Carlo policy simulation.

## Project Structure

```text
stochastic-cyclic-irp/
├── include/scirp/
│   ├── core/       # normal_math, ModelParams, Instance, ScheduleCatalog, column_generator, io_utils
│   └── solvers/    # producer_mdp, set_partitioning (Gurobi)
├── src/
│   ├── core/
│   ├── solvers/
│   └── main.cpp    # CLI entry point
├── tests/
│   └── smoke_tests.cpp
├── CMakeLists.txt
├── CMakePresets.json
├── CITATION.cff
└── LICENSE
```

## Requirements

- CMake ≥ 3.20
- C++20 compiler (Clang, GCC, or MSVC)
- [Gurobi Optimizer](https://www.gurobi.com/) with an active license (`GUROBI_HOME` set)

## Build & Run

```bash
export GUROBI_HOME=/path/to/gurobi
cmake --preset release
cmake --build --preset release -j
ctest --preset release --output-on-failure
```

Example CLI runs:

```bash
# Regularized set-partitioning grid search + producer MDP evaluation (default method)
./build/release/scirp --method grid --customers 10 --week-days 10 --increment 14 --seed 1 --save-outputs

# Exact customer-side set-partitioning baseline
./build/release/scirp --method exact --customers 10 --week-days 10 --increment 14 --seed 1 --save-outputs
```

Supported `--method` values: `grid`, `exact`. Run `./build/release/scirp --help` for all options.

## Citation

If you use this code, please cite the accompanying paper (see also [CITATION.cff](CITATION.cff)):

```bibtex
@article{hasturk2024stochastic,
  title   = {Stochastic cyclic inventory routing with supply uncertainty: A case in green-hydrogen logistics},
  author  = {Hasturk, Umur and Schrotenboer, Albert H. and Ursavas, Evrim and Roodbergen, Kees Jan},
  journal = {Transportation Science},
  volume  = {58},
  number  = {2},
  pages   = {315--339},
  year    = {2024},
  doi     = {10.1287/trsc.2022.0435}
}
```

## Acknowledgements

This research was supported by the Fuel Cells and Hydrogen 2 Joint Undertaking (now Clean Hydrogen Partnership) under the European Union's Horizon 2020 research and innovation programme, **HEAVENN** project (Grant Agreement No. 875090). Computational experiments were performed on the **Peregrine** HPC cluster at the University of Groningen.

## License

Released under the [MIT License](LICENSE).
