# openCARP references for TTP_slowNa

`generate_opencarp_ttp_slow_na.py` runs the openCARP single-cell driver
`bench` with the openCARP model `tenTusscherPanfilov_slow_Na` (EPI cell type)
and writes the references for `test_ionic_ttp_slow_na_opencarp.cpp`. The test
checks that `TTP_slowNa` reproduces openCARP on a single-cell S1–S2 pacing
protocol, including whether the second stimulus captures.

openCARP is not needed to run the test, only to regenerate the references.

## Protocol

All runs use `dt = 0.05 ms`, 1 ms stimuli, and write every update
(`--dt-out = dt`, `--validate`).

| Run | Beats | BCL [ms] | First stimulus [ms] | Stimulus [pA/pF] | Duration [ms] | Initial state |
|---|---|---|---|---|---|---|
| `prepace` | 10 | 1000 | 0 | 60 | 10900 | model initial values |
| `bcl_<N>`, N = 1000, 650, 600, …, 350 | 2 | N | 100 | 37.5 | 2N + 800 | `prepace` state at 10900 ms (`.sv`) |

Parameter cases (`--imp-par`):

| Case | openCARP parameters |
|---|---|
| `default` | none |
| `usi_param_1e5` | `usi_param=100000` |

With `usi_param_1e5`, the second stimulus captures for BCL ≥ 550 ms and fails
for BCL ≤ 500 ms. With the default parameters it captures at every BCL.

## Output

For each case, in `tests/unitTests/reference_data/`:

- `opencarp_ttp_slow_na_<case>_trace.csv`: all 20 states and I_Na every
  10 ms (every 200 updates), plus the last update. States are in
  svMultiPhysics order and units (Cai in mM). `step` is the number of
  completed updates.
- `opencarp_ttp_slow_na_<case>_metrics.csv`: per-beat metrics computed from
  every update: V before the stimulus, V_max, dV/dt_max and its time, APD90,
  I_Na minimum, Cai maximum, k before the stimulus, and capture
  (V_max > 0 mV). The C++ test computes the same metrics with the same
  definitions.

The header comments record the bench git hash and the SHA-256 of the model
`.so` and `.model` files.

## bench conventions

These were established by experiment with bench `be277cba` and are relied on
by the generator and the test:

- Output row *n* is the state after *n* updates; row 0 is the initial state.
  The `D` gate starts at `D_inf(V_init)`, not 0.
- The update from *t_n* uses the stimulus if *t_n* ∈ [*t_stim*, *t_stim* + 1 ms),
  so a 1 ms stimulus lasts exactly 20 updates. A positive `--stim-curr`
  depolarizes.
- bench adds `dt·I_stim` to V **before** it evaluates the ionic model, so the
  currents and gates of that update see the stimulated V. The stimulus does
  not enter dK_i/dt (`--stim-assign` is off). The test reproduces this by
  incrementing V and calling `IonicModel::integ` with zero stimulus.
- `Trace_0.dat` row *i* holds currents computed from state row *i* + 1. The
  generator shifts I_Na by one row to align it with the states.
- The state dump and the `.sv` file store `Cai` in µM; the other
  concentrations are in mM.
- Gates are stored in single precision.

## Known differences from TTP_slowNa

- openCARP's m-gate time constant has an extra factor,
  `tau_M = aa_M * bb_M * (1 - 0.6 / (1 + exp(-(V - 20) / 8)))`. TTP_slowNa
  uses `aa_M * bb_M`, as in the CellML TP06 model. This is the main source of
  the remaining differences: V_max is 0.1–0.3 mV lower and peak I_Na about
  0.1–0.3 % weaker in svMultiPhysics.
- openCARP evaluates V- and Ca_ss-dependent rates from lookup tables
  (0.05 mV and 1e-5 mM steps) and stores gates in single precision.
- In a tissue simulation, svMultiPhysics passes the stimulus to
  `IonicModel::integ`, which differs from bench in two ways: the stimulus is
  in the ionic model's right-hand side, which shifts the upstroke by one time
  step, and it also enters dK_i/dt, which lowers K_i by about 0.007 mM per
  60 pA/pF, 1 ms stimulus. The test removes these by applying the stimulus
  the way bench does.

## Regenerate

```bash
python3 generate_opencarp_ttp_slow_na.py \
    --bench /usr/local/lib/opencarp/bin/bench \
    --model-so path/to/tenTusscherPanfilov_slow_Na.so \
    --model-source path/to/tenTusscherPanfilov_slow_Na.model \
    --output-dir ../../../reference_data
```

`--full-output-dir DIR` also writes every update of every run, for plotting.
Running the test with `SVMP_OPENCARP_TRACE_DIR=DIR` writes the matching
svMultiPhysics traces (V, Cai, k, I_Na), and `SVMP_OPENCARP_VERBOSE=1` prints
the metrics of both codes.

The output is deterministic for a given bench build and model `.so`. A
different bench build or model compilation may change the references in the
last digits.
