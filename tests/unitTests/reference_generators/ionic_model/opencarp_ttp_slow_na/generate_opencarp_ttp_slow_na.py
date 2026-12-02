#!/usr/bin/env python3
# SPDX-FileCopyrightText: Copyright (c) Stanford University, The Regents of the
# University of California, and others. SPDX-License-Identifier: BSD-3-Clause

"""Generate openCARP single-cell references for the TTP_slowNa ionic model.

Runs the openCARP `bench` single-cell driver with the openCARP model
`tenTusscherPanfilov_slow_Na` on the AVCC T0 protocol:

  1. prepace: 10 beats at BCL 1000 ms from the model's initial state, saving
     the single-cell state (.sv) at 10900 ms;
  2. S1-S2 runs: for each BCL, 2 beats from the saved state (first stimulus
     at 100 ms), lasting 2*BCL + 800 ms.

Every run is executed at dt = 0.05 ms with every update written
(`--dt-out` = dt, `--validate`), and two CSVs are written per case:

  opencarp_ttp_slow_na_<case>_trace.csv
      States (svMultiPhysics order and units) and I_Na at checkpoint rows.
  opencarp_ttp_slow_na_<case>_metrics.csv
      Per-beat metrics (APD90, V_max, dV/dt_max, ...) computed from every
      update with the same definitions as the C++ test.

Conventions of bench, established by experiment and relied on here:
  * output row n is the state after n updates (row 0 is the initial state);
  * the update starting at t_n uses the stimulus if t_n is in
    [t_stim, t_stim + duration), and a positive --stim-curr depolarizes;
  * Trace_0.dat row i holds currents computed from state row i + 1;
  * the Cai state is stored in uM; it is converted to mM here.

The protocol constants below must match test_ionic_ttp_slow_na_opencarp.cpp.
"""

from __future__ import annotations

import argparse
import hashlib
import math
import re
import shutil
import subprocess
import sys
import tempfile
from dataclasses import dataclass
from pathlib import Path

import numpy as np

IMP = "tenTusscherPanfilov_slow_Na"

DT = 0.05  # ms
STIM_DURATION = 1.0  # ms

PREPACE_BCL = 1000.0
PREPACE_BEATS = 10
PREPACE_START = 0.0
PREPACE_DURATION = 10900.0
PREPACE_STIM = 60.0  # bench default; the T0 script does not set it

ERP_BCLS = (1000, 650, 600, 550, 500, 450, 400, 350)
ERP_BEATS = 2
ERP_START = 100.0
ERP_STIM = 37.5

# Checkpoint spacing of the trace CSV, in updates (10 ms).
CHECKPOINT_STRIDE = 200

# Threshold on the beat's maximum potential that counts as capture [mV].
CAPTURE_THRESHOLD = 0.0

# openCARP parameter sets (--imp-par). Keys are openCARP names.
CASES = {
    "default": {},
    "usi_param_1e5": {"usi_param": 100000.0},
}

# openCARP state name -> (svMultiPhysics CSV column, scale to svMP units).
# Order: svMultiPhysics X (V, Ki, Nai, Cai, Ca_ss, Ca_sr, R_bar), then Xg.
STATE_MAP = (
    ("Vm", "V_mV", 1.0),
    ("Ki", "Ki", 1.0),
    ("Nai", "Nai", 1.0),
    ("Cai", "Cai", 1.0e-3),  # uM -> mM
    ("CaSS", "Ca_ss", 1.0),
    ("CaSR", "Ca_SR", 1.0),
    ("R_", "R_prime", 1.0),
    ("Xr1", "Xr1", 1.0),
    ("Xr2", "Xr2", 1.0),
    ("Xs", "Xs", 1.0),
    ("M", "m", 1.0),
    ("H", "h", 1.0),
    ("J", "j", 1.0),
    ("D", "d", 1.0),
    ("F", "f", 1.0),
    ("F2", "f2", 1.0),
    ("FCaSS", "fCass", 1.0),
    ("S", "s", 1.0),
    ("R", "r", 1.0),
    ("k", "k", 1.0),
)

METRIC_COLUMNS = (
    "run",
    "beat",
    "stim_step",
    "captured",
    "V_rest_mV",
    "V_max_mV",
    "dVdt_max",
    "t_act_ms",
    "APD90_ms",
    "INa_min",
    "Cai_max",
    "k_at_stim",
)


@dataclass(frozen=True)
class Run:
    name: str
    bcl: float
    beats: int
    start: float
    duration: float
    stim: float

    @property
    def updates(self) -> int:
        return round(self.duration / DT)

    def stim_steps(self) -> list[int]:
        return [round((self.start + i * self.bcl) / DT) for i in range(self.beats)]


PREPACE = Run("prepace", PREPACE_BCL, PREPACE_BEATS, PREPACE_START,
              PREPACE_DURATION, PREPACE_STIM)
ERP_RUNS = tuple(
    Run(f"bcl_{bcl}", float(bcl), ERP_BEATS, ERP_START, 2.0 * bcl + 800.0, ERP_STIM)
    for bcl in ERP_BCLS
)


def sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def format_value(value: float) -> str:
    return "nan" if math.isnan(value) else f"{value:.12g}"


# -----------------------------------------------------------------------------
# bench
# -----------------------------------------------------------------------------


def run_bench(bench: Path, model_so: Path, run: Run, imp_par: dict[str, float],
              work: Path, read_sv: Path | None = None,
              save_sv: Path | None = None) -> tuple[dict[str, np.ndarray], str]:
    """Run bench in its own directory and return (states, bench git hash)."""
    work.mkdir(parents=True)
    command = [
        str(bench),
        f"--load-module={model_so}",
        f"--imp={IMP}",
        f"--dt={DT}",
        f"--dt-out={DT}",
        f"--duration={run.duration:g}",
        f"--bcl={run.bcl:g}",
        f"--numstim={run.beats}",
        f"--stim-start={run.start:g}",
        f"--stim-dur={STIM_DURATION:g}",
        f"--stim-curr={run.stim:g}",
        "--validate",
        "--fout=run",
    ]
    if imp_par:
        command.append("--imp-par=" + ",".join(f"{k}={v:g}" for k, v in imp_par.items()))
    if read_sv is not None:
        command.append(f"--read-ini-file={read_sv}")
    if save_sv is not None:
        command += [f"--save-ini-time={run.duration:g}", f"--save-ini-file={save_sv}"]

    result = subprocess.run(command, cwd=work, text=True, capture_output=True)
    if result.returncode != 0:
        raise RuntimeError(f"bench failed ({result.returncode}):\n{result.stdout}\n{result.stderr}")
    match = re.search(r"GIT hash:\s*(\S+)", result.stdout + result.stderr)
    git_hash = match.group(1) if match else "unknown"

    states = read_validate_output(work)
    states["INa"] = read_trace_ina(work, len(states["Vm"]))
    return states, git_hash


def read_validate_output(work: Path) -> dict[str, np.ndarray]:
    """Read the binary --validate output listed in run_header.txt."""
    lines = (work / "run_header.txt").read_text().splitlines()
    if not lines[0].lstrip().startswith("0"):
        raise RuntimeError("big-endian bench output is not supported")
    arrays = {}
    for line in lines[1:]:
        fields = line.split()
        if len(fields) != 4:
            continue
        filename, _, nbytes, count = fields
        dtype = {"4": "<f4", "8": "<f8"}[nbytes]
        data = np.fromfile(work / filename, dtype=dtype).astype(np.float64)
        if data.size != int(count):
            raise RuntimeError(f"{filename}: expected {count} values, read {data.size}")
        name = filename[len("run"):-len(".bin")]
        name = name.removeprefix(f"_{IMP}.").removeprefix(".")
        arrays[name] = data
    return arrays


def read_trace_ina(work: Path, rows: int) -> np.ndarray:
    """I_Na at every state row; row n uses Trace_0.dat row n - 1."""
    header = (work / f"{IMP}_trace_header.txt").read_text().split()
    column = 1 + header.index("INa")  # column 0 of Trace_0.dat is time
    trace = np.loadtxt(work / "Trace_0.dat", usecols=column)
    ina = np.full(rows, np.nan)
    ina[1:] = trace[: rows - 1]
    return ina


# -----------------------------------------------------------------------------
# Metrics (keep identical to the C++ test)
# -----------------------------------------------------------------------------


def beat_metrics(run: Run, V: np.ndarray, Cai: np.ndarray, k: np.ndarray,
                 INa: np.ndarray) -> list[list[float]]:
    stims = run.stim_steps()
    rows = []
    for beat, first in enumerate(stims):
        end = stims[beat + 1] if beat + 1 < len(stims) else len(V)
        window = slice(first, end)

        V_rest = V[first]
        peak = first + int(np.argmax(V[window]))
        V_max = V[peak]
        slopes = np.diff(V[first:end]) / DT
        act = first + int(np.argmax(slopes))
        dVdt_max = slopes[act - first]
        captured = V_max > CAPTURE_THRESHOLD

        apd90 = math.nan
        if captured:
            V_base = min(V_rest, float(np.min(V[peak:end])))
            threshold = V_base + 0.1 * (V_max - V_base)
            for n in range(peak, end - 1):
                if V[n] >= threshold > V[n + 1]:
                    frac = (threshold - V[n]) / (V[n + 1] - V[n])
                    apd90 = (n + frac) * DT - act * DT
                    break

        ina = INa[window]
        rows.append([
            run.name, beat, first, int(captured), V_rest, V_max, dVdt_max,
            act * DT, apd90, float(np.nanmin(ina)), float(np.max(Cai[window])),
            k[first],
        ])
    return rows


# -----------------------------------------------------------------------------
# Output
# -----------------------------------------------------------------------------


def to_svmp(states: dict[str, np.ndarray]) -> dict[str, np.ndarray]:
    return {column: states[name] * scale for name, column, scale in STATE_MAP}


def checkpoint_rows(run: Run) -> list[int]:
    rows = list(range(0, run.updates + 1, CHECKPOINT_STRIDE))
    if rows[-1] != run.updates:
        rows.append(run.updates)
    return rows


def generate_case(case: str, bench: Path, model_so: Path, model_source: Path | None,
                  output_dir: Path, full_output_dir: Path | None) -> None:
    imp_par = CASES[case]
    trace_lines = []
    metric_lines = []

    with tempfile.TemporaryDirectory(prefix="opencarp-ttp-slow-na-") as temporary:
        tmp = Path(temporary)
        sv = tmp / "steady_state.sv"

        runs = [(PREPACE, None, sv)] + [(run, sv, None) for run in ERP_RUNS]
        git_hash = None
        for run, read_sv, save_sv in runs:
            states, git_hash = run_bench(bench, model_so, run, imp_par,
                                         tmp / run.name, read_sv, save_sv)
            if len(states["Vm"]) != run.updates + 1:
                raise RuntimeError(f"{run.name}: expected {run.updates + 1} rows")
            svmp = to_svmp(states)
            svmp["INa"] = states["INa"]

            for n in checkpoint_rows(run):
                values = [format_value(svmp[c][n]) for c in (*svmp_columns(), "INa")]
                trace_lines.append(",".join([run.name, str(n), *values]))

            for row in beat_metrics(run, svmp["V_mV"], svmp["Cai"], svmp["k"], svmp["INa"]):
                metric_lines.append(",".join(
                    v if isinstance(v, str) else (str(v) if isinstance(v, int) else format_value(v))
                    for v in row))

            if full_output_dir is not None:
                full_output_dir.mkdir(parents=True, exist_ok=True)
                columns = (*svmp_columns(), "INa")
                data = np.column_stack([np.arange(run.updates + 1) * DT] +
                                       [svmp[c] for c in columns])
                np.savetxt(full_output_dir / f"opencarp_{case}_{run.name}.csv", data,
                           delimiter=",", header="time_ms," + ",".join(columns),
                           comments="", fmt="%.10g")

    provenance = [
        f"# openCARP bench reference for TTP_slowNa, case '{case}'",
        f"# generated by generate_opencarp_ttp_slow_na.py",
        f"# bench git hash: {git_hash}",
        f"# model: {IMP} (EPI), {model_so.name} sha256 {sha256(model_so)}",
    ]
    if model_source is not None:
        provenance.append(f"# model source: {model_source.name} sha256 {sha256(model_source)}")
    provenance += [
        "# imp-par: " + (",".join(f"{k}={v:g}" for k, v in imp_par.items()) or "(none)"),
        f"# dt {DT:g} ms, stimulus duration {STIM_DURATION:g} ms",
        f"# prepace: {PREPACE_BEATS} beats, BCL {PREPACE_BCL:g}, start {PREPACE_START:g}, "
        f"stim {PREPACE_STIM:g}, duration {PREPACE_DURATION:g}",
        f"# bcl_<N>: {ERP_BEATS} beats, start {ERP_START:g}, stim {ERP_STIM:g}, "
        f"duration 2*BCL+800, from the prepace state",
        "# step = number of completed updates; Cai in mM; INa in pA/pF",
    ]

    output_dir.mkdir(parents=True, exist_ok=True)
    trace_path = output_dir / f"opencarp_ttp_slow_na_{case}_trace.csv"
    with trace_path.open("w", encoding="utf-8", newline="\n") as stream:
        stream.write("\n".join(provenance) + "\n")
        stream.write(",".join(["run", "step", *svmp_columns(), "INa"]) + "\n")
        stream.write("\n".join(trace_lines) + "\n")

    metrics_path = output_dir / f"opencarp_ttp_slow_na_{case}_metrics.csv"
    with metrics_path.open("w", encoding="utf-8", newline="\n") as stream:
        stream.write("\n".join(provenance) + "\n")
        stream.write(f"# captured: V_max > {CAPTURE_THRESHOLD:g} mV\n")
        stream.write(",".join(METRIC_COLUMNS) + "\n")
        stream.write("\n".join(metric_lines) + "\n")

    print(f"wrote {trace_path}\nwrote {metrics_path}")


def svmp_columns() -> tuple[str, ...]:
    return tuple(column for _, column, _ in STATE_MAP)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("--bench", type=Path,
                        default=Path(shutil.which("bench") or "/usr/local/lib/opencarp/bin/bench"))
    parser.add_argument("--model-so", type=Path, required=True,
                        help=f"compiled openCARP model {IMP}.so")
    parser.add_argument("--model-source", type=Path,
                        help=f"{IMP}.model, recorded by hash in the CSV header")
    parser.add_argument("--case", choices=(*CASES, "all"), default="all")
    parser.add_argument("--output-dir", type=Path, required=True)
    parser.add_argument("--full-output-dir", type=Path,
                        help="also write every update of every run (for plotting)")
    args = parser.parse_args()

    cases = CASES if args.case == "all" else (args.case,)
    for case in cases:
        generate_case(case, args.bench.resolve(), args.model_so.resolve(),
                      args.model_source.resolve() if args.model_source else None,
                      args.output_dir, args.full_output_dir)


if __name__ == "__main__":
    sys.exit(main())
