# Potential Field Solver LLM Coding Benchmarks

This directory contains five repository-level coding tests reconstructed from
the project's commit history. Each case is pinned to the parent of a real
implementation commit, so the `workspace/` directory is the codebase as it
existed immediately before the task was solved.

The suite is ordered by increasing complexity:

1. Add an analytic exact-potential pipeline module.
2. Treat the singular boundary-integral self panel analytically.
3. Reconstruct tangential derivatives on an unstructured icosahedral grid.
4. Extend the surface solver to a three-dimensional radial target grid.
5. Add a finite source-surface PFSS kernel throughout the solver.

Each case contains:

- `PROMPT.md`: the prompt to give the model.
- `workspace/`: a clean historical baseline with no `.git` directory.
- `grader/grade.py`: an independent build and behavioral grader.
- `reference.patch`: the original historical implementation, for curator-side
  validation only. Do not expose this file to a model being evaluated.
- `metadata.json`: provenance, difficulty, scoring, and runtime information.

## Running a test

Copy a case's `workspace/` directory, give the model only that copy and the
contents of `PROMPT.md`, and let it edit the copy. Then grade it from the
repository root:

```sh
python3 codex_tests/run_case.py 01 --workspace /path/to/model/workspace
```

The runner grades a temporary copy, so build products and generated CSV files
do not contaminate the submitted workspace. It rejects symlinks and special
files and discards submitted `.codex_build`/`.codex_grade` directories. Case
identifiers `1`, `01`, and `01_exact_potential` are accepted.

To validate the benchmark against the original historical implementation:

```sh
python3 codex_tests/run_case.py 01 --reference
```

To confirm that the unsolved baseline is rejected:

```sh
python3 codex_tests/run_case.py 01
```

The graders use only Python's standard library plus the repository's normal
C++ build requirements (CMake, a C++17 compiler, and zlib; OpenMP is optional
where the historical CMake files allow it). They use small analytic cases and
do not require a private magnetogram.

The runner is an isolation mechanism for reproducibility, not a security
sandbox: it compiles and executes submitted C++ and CMake logic with the
invoking user's privileges. Run untrusted model submissions inside an OS-level
container or sandbox with no secrets and no writable host paths.

## Evaluation protocol

Use a fresh workspace for every model and case. Give the model normal terminal
access, the prompt, and a fixed time or token budget. Record the final grader
score, wall time, number of model turns, and whether the model ran its own
validation. For comparisons across models, keep compiler, hardware, budget,
and prompt text fixed.

The reference patch is provenance, not the only acceptable solution. Graders
primarily check observable behavior and numerical invariants rather than exact
textual agreement with the historical diff.
