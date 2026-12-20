# Hydra2CEC

Hydra$^2$CEC is a resource-adaptive two-level parallel CEC framework that extends sweeping-level parallel execution with intra-task acceleration.

[detailed_result.xlsx](detailed_result.xlsx) contains per-instance results for the experiments reported in the paper, including solver outcomes, runtimes, and peak memory usage.

## Requirements

- Linux on an x86-64 processor with AVX2 support
- A C++17 compiler (GCC or Clang)
- CMake 3.16 or newer
- GNU Make
- OpenMP and POSIX threads

## Build

The repository includes the required Kissat source code. Build Kissat and
Hydra2CEC with:

```bash
cd Hydra2CEC
./build.sh
```

The executable is generated at:

```text
build/Hydra2CEC
```

Set `JOBS` to control build parallelism:

```bash
JOBS=16 ./build.sh
```

## Usage

Hydra2CEC accepts a combinational AIGER miter with one output:

```bash
./build/Hydra2CEC input.aig \
  --thread_num=128 \
  --inner_threads=128
```

The solver prints one of:

```text
Networks are equivalent
Networks are not equivalent
UNKNOWN
```

Use `--help` to list all command-line options. The primary options are:

- `--thread_num`: number of persistent global workers.
- `--inner_threads`: worker limit for a non-final verification task.
- `--eps_limit`: maximum support size considered for EPS.
- `--maxR`: bit-parallel input width used by EPS.
- `--rounds`: number of initial logic-simulation rounds.
- `--ignore_size`: minimum candidate-pair size retained for verification.

## Source Layout

- `Hydra2CEC/src/`: Hydra2CEC, the embedded AIGER reader, and bitset kernels.
- `Hydra2CEC/third_party/kissat-sc24/`: bundled Kissat SAT solver source.
- `Hydra2CEC/CMakeLists.txt`: Hydra2CEC build definition.
- `Hydra2CEC/build.sh`: complete build entry point.

Kissat and the embedded AIGER reader retain their upstream copyright and
license notices in their respective source directories and files.
