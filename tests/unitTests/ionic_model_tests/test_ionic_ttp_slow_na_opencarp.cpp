// SPDX-FileCopyrightText: Copyright (c) Stanford University, The Regents of the
// University of California, and others. SPDX-License-Identifier: BSD-3-Clause

/// @file
/// Cross-code verification of TTP_slowNa against the openCARP single-cell
/// driver `bench` running the model `tenTusscherPanfilov_slow_Na`.
///
/// The references are produced by
/// reference_generators/ionic_model/opencarp_ttp_slow_na/generate_opencarp_ttp_slow_na.py,
/// which documents the protocol and the bench conventions used here. The
/// protocol constants and the metric definitions in this file must match that
/// generator.
///
/// The stimulus is applied as bench applies it: V is incremented by the
/// stimulus before the ionic model is evaluated, and the stimulus does not
/// enter dK_i/dt. The model is then advanced with IonicModel::integ (FE for
/// the states, Rush-Larsen for the gates), so the comparison isolates the
/// ionic models.
///
/// Exact agreement is not expected. openCARP evaluates voltage- and
/// Ca_ss-dependent rates from lookup tables, stores gates in single precision,
/// and its m-gate time constant has an extra factor
/// (1 - 0.6 / (1 + exp(-(V - 20) / 8))) that TTP_slowNa does not have. The
/// test therefore checks per-beat metrics and states at checkpoints with
/// tolerances sized for those differences.
///
/// Set SVMP_OPENCARP_TRACE_DIR to write every update of every run to CSV, and
/// SVMP_OPENCARP_VERBOSE to print the metrics of both codes.

#include "IonicModelTTPSlowNa.h"
#include "gtest/gtest.h"

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <map>
#include <memory>
#include <sstream>
#include <string>
#include <vector>

namespace {

constexpr double nan = std::numeric_limits<double>::quiet_NaN();

// -----------------------------------------------------------------------------
// Protocol (keep in sync with generate_opencarp_ttp_slow_na.py)
// -----------------------------------------------------------------------------

constexpr double dt = 0.05;            // [ms]
constexpr int stimulus_steps = 20;     // 1 ms
constexpr double capture_threshold = 0.0;  // [mV]
constexpr int epicardium = 1;

struct RunProtocol {
  std::string name;
  double bcl;
  int beats;
  double start;
  double duration;
  /// bench --stim-curr; positive depolarizes, so svMultiPhysics uses -stim.
  double stim;

  int updates() const { return static_cast<int>(std::lround(duration / dt)); }

  std::vector<int> stimulus_starts() const {
    std::vector<int> steps;
    for (int i = 0; i < beats; ++i)
      steps.push_back(static_cast<int>(std::lround((start + i * bcl) / dt)));
    return steps;
  }
};

std::vector<RunProtocol> protocols() {
  std::vector<RunProtocol> runs = {{"prepace", 1000.0, 10, 0.0, 10900.0, 60.0}};
  for (int bcl : {1000, 650, 600, 550, 500, 450, 400, 350})
    runs.push_back({"bcl_" + std::to_string(bcl), double(bcl), 2, 100.0,
                    2.0 * bcl + 800.0, 37.5});
  return runs;
}

RunProtocol protocol(const std::string &name) {
  for (const auto &run : protocols())
    if (run.name == name) return run;
  throw std::runtime_error("unknown run " + name);
}

/// openCARP parameter sets, as svMultiPhysics parameter names and values.
const std::map<std::string, std::map<std::string, double>> &cases() {
  static const std::map<std::string, std::map<std::string, double>> sets = {
      {"default", {}},
      {"usi_param_1e5", {{"usi_param", 1.0e5}}},
  };
  return sets;
}

/// Reference columns for X(0..6) followed by Xg(0..12).
const std::vector<std::string> state_columns = {
    "V_mV", "Ki",  "Nai", "Cai", "Ca_ss", "Ca_SR", "R_prime",
    "Xr1",  "Xr2", "Xs",  "m",   "h",     "j",     "d",
    "f",    "f2",  "fCass", "s", "r",     "k"};

// -----------------------------------------------------------------------------
// Tolerances
// -----------------------------------------------------------------------------

// The tolerances are about 2-5 times the largest difference observed over all
// runs (bench be277cba, dt = 0.05 ms). For comparison, including the stimulus
// in dK_i/dt, as IonicModel::integ does, changes K_i by 0.07 mM over the
// prepacing.

/// Tolerance of a state at the checkpoints: |a - e| <= abs + rel |e|.
struct Tolerance {
  double abs;
  double rel = 0.0;
};

const std::map<std::string, Tolerance> state_tolerance = {
    {"V_mV", {1.0}},       {"Ki", {1.0e-3}},   {"Nai", {1.0e-3}},
    {"Cai", {5.0e-6}},     {"Ca_SR", {5.0e-3}}, {"R_prime", {5.0e-3}},
    // Ca_ss rises to ~0.7 mM within a few ms during ICaL-driven upstrokes.
    {"Ca_ss", {1.0e-3, 0.05}},
    {"Xr1", {0.01}},       {"Xr2", {0.01}},    {"Xs", {0.01}},
    {"m", {0.01}},         {"h", {0.01}},      {"j", {0.01}},
    {"d", {0.02}},         {"f", {0.01}},      {"f2", {0.01}},
    {"fCass", {0.01}},     {"s", {0.02}},      {"r", {0.01}},
    {"k", {2.0e-3}},       {"INa", {0.02}}};

struct MetricTolerance {
  double V_rest = 0.01;           // [mV]
  double V_max = 1.0;             // [mV]
  double dVdt_max = 0.01;         // relative
  double t_act = 1.01 * dt;       // [ms], one time step
  double APD90 = 0.5;             // [ms]
  double INa_min = 0.01;          // relative
  double Cai_max = 0.005;         // relative
  double k_at_stim = 5.0e-4;      // absolute
};

// -----------------------------------------------------------------------------
// Reference data
// -----------------------------------------------------------------------------

struct Table {
  std::vector<std::string> columns;
  std::vector<std::vector<std::string>> rows;

  int column(const std::string &name) const {
    const auto it = std::find(columns.begin(), columns.end(), name);
    if (it == columns.end()) throw std::runtime_error("missing column " + name);
    return static_cast<int>(it - columns.begin());
  }
};

std::vector<std::string> split(const std::string &line) {
  std::vector<std::string> fields;
  std::stringstream stream(line);
  std::string field;
  while (std::getline(stream, field, ',')) fields.push_back(field);
  return fields;
}

const Table &read_table(const std::string &filename) {
  static std::map<std::string, Table> cache;
  const auto found = cache.find(filename);
  if (found != cache.end()) return found->second;

  const std::string path = std::string(UNIT_TEST_DATA_DIR) + "/" + filename;
  std::ifstream file(path);
  if (!file) throw std::runtime_error("cannot open " + path);

  Table table;
  std::string line;
  while (std::getline(file, line)) {
    if (line.empty() || line[0] == '#') continue;
    if (table.columns.empty())
      table.columns = split(line);
    else
      table.rows.push_back(split(line));
  }
  return cache.emplace(filename, std::move(table)).first->second;
}

double to_double(const std::string &field) {
  return field == "nan" ? nan : std::stod(field);
}

/// Reference states at the checkpoints of one run, keyed by step.
std::map<int, std::map<std::string, double>>
reference_trace(const std::string &case_name, const std::string &run) {
  const Table &table =
      read_table("opencarp_ttp_slow_na_" + case_name + "_trace.csv");
  const int run_column = table.column("run");
  const int step_column = table.column("step");

  std::map<int, std::map<std::string, double>> trace;
  for (const auto &row : table.rows) {
    if (row[run_column] != run) continue;
    auto &values = trace[std::stoi(row[step_column])];
    for (std::size_t c = 0; c < table.columns.size(); ++c)
      if (int(c) != run_column && int(c) != step_column)
        values[table.columns[c]] = to_double(row[c]);
  }
  return trace;
}

struct BeatMetrics {
  int stim_step = 0;
  bool captured = false;
  double V_rest = nan, V_max = nan, dVdt_max = nan, t_act = nan, APD90 = nan,
         INa_min = nan, Cai_max = nan, k_at_stim = nan;
};

std::vector<BeatMetrics> reference_metrics(const std::string &case_name,
                                           const std::string &run) {
  const Table &table =
      read_table("opencarp_ttp_slow_na_" + case_name + "_metrics.csv");
  std::vector<BeatMetrics> beats;
  for (const auto &row : table.rows) {
    if (row[table.column("run")] != run) continue;
    const auto get = [&](const char *name) {
      return to_double(row[table.column(name)]);
    };
    BeatMetrics beat;
    beat.stim_step = std::stoi(row[table.column("stim_step")]);
    beat.captured = row[table.column("captured")] == "1";
    beat.V_rest = get("V_rest_mV");
    beat.V_max = get("V_max_mV");
    beat.dVdt_max = get("dVdt_max");
    beat.t_act = get("t_act_ms");
    beat.APD90 = get("APD90_ms");
    beat.INa_min = get("INa_min");
    beat.Cai_max = get("Cai_max");
    beat.k_at_stim = get("k_at_stim");
    beats.push_back(beat);
  }
  return beats;
}

// -----------------------------------------------------------------------------
// Simulation and metrics
// -----------------------------------------------------------------------------

struct Trajectory {
  std::vector<double> V, Cai, k, INa;
  std::map<int, std::vector<double>> checkpoints;  // step -> X then Xg
};

Trajectory simulate(const TTPSlowNa::Parameters &parameters,
                    const RunProtocol &run,
                    const std::map<std::string, double> &initial,
                    const std::vector<int> &checkpoint_steps) {
  TTPSlowNa model;
  model.read_parameters(parameters);

  Vector<double> X(model.nX()), Xg(model.nG());
  model.init(X, Xg);
  for (int i = 0; i < X.size(); ++i) X(i) = initial.at(state_columns[i]);
  for (int i = 0; i < Xg.size(); ++i)
    Xg(i) = initial.at(state_columns[X.size() + i]);

  odeType solver;
  solver.tIntType = TimeIntegrationType::FE;

  const double G_Na = parameters.get_scalar("G_Na");
  const double RT = parameters.get_scalar("Rc") * parameters.get_scalar("Tc") /
                    parameters.get_scalar("Fc");
  const double Na_o = parameters.get_scalar("Na_o");
  const auto sodium_current = [&]() {
    const double E_Na = RT * std::log(Na_o / X(2));
    return G_Na * std::pow(Xg(3), 3.0) * Xg(4) * Xg(5) *
           std::pow(Xg(TTPSlowNa::k_index), 3.0) * (X(0) - E_Na);
  };

  // Stimulus in the svMultiPhysics sign convention (negative depolarizes).
  const std::vector<int> stimuli = run.stimulus_starts();
  const auto stimulus = [&](int step) {
    for (int first : stimuli)
      if (step >= first && step < first + stimulus_steps) return -run.stim;
    return 0.0;
  };

  Trajectory trajectory;
  const int updates = run.updates();
  for (auto *series : {&trajectory.V, &trajectory.Cai, &trajectory.k,
                       &trajectory.INa})
    series->reserve(updates + 1);

  auto checkpoint = checkpoint_steps.begin();
  for (int step = 0;; ++step) {
    trajectory.V.push_back(X(0));
    trajectory.Cai.push_back(X(3));
    trajectory.k.push_back(Xg(TTPSlowNa::k_index));
    trajectory.INa.push_back(sodium_current());
    if (checkpoint != checkpoint_steps.end() && *checkpoint == step) {
      std::vector<double> state;
      for (int i = 0; i < X.size(); ++i) state.push_back(X(i));
      for (int i = 0; i < Xg.size(); ++i) state.push_back(Xg(i));
      trajectory.checkpoints[step] = state;
      ++checkpoint;
    }
    if (step == updates) break;
    // bench applies the stimulus to V before it evaluates the ionic model, and
    // the stimulus does not enter dK_i/dt. Reproduce that here so that the
    // comparison is between the ionic models only.
    X(0) -= dt * stimulus(step);
    model.integ(solver, epicardium, step * dt, dt, 0.0, 0.0, X, Xg);
  }
  return trajectory;
}

/// Per-beat metrics; identical to beat_metrics() in the generator.
std::vector<BeatMetrics> beat_metrics(const RunProtocol &run,
                                      const Trajectory &trajectory) {
  const auto &V = trajectory.V;
  const int rows = static_cast<int>(V.size());
  const std::vector<int> stimuli = run.stimulus_starts();

  std::vector<BeatMetrics> beats;
  for (std::size_t beat = 0; beat < stimuli.size(); ++beat) {
    const int first = stimuli[beat];
    const int end = beat + 1 < stimuli.size() ? stimuli[beat + 1] : rows;

    BeatMetrics m;
    m.stim_step = first;
    m.V_rest = V[first];
    const int peak = int(std::max_element(V.begin() + first, V.begin() + end) -
                         V.begin());
    m.V_max = V[peak];

    int act = first;
    double best = -std::numeric_limits<double>::infinity();
    for (int n = first; n < end - 1; ++n) {
      const double slope = (V[n + 1] - V[n]) / dt;
      if (slope > best) {
        best = slope;
        act = n;
      }
    }
    m.dVdt_max = best;
    m.t_act = act * dt;
    m.captured = m.V_max > capture_threshold;

    if (m.captured) {
      const double V_base =
          std::min(m.V_rest, *std::min_element(V.begin() + peak, V.begin() + end));
      const double threshold = V_base + 0.1 * (m.V_max - V_base);
      for (int n = peak; n < end - 1; ++n) {
        if (V[n] >= threshold && threshold > V[n + 1]) {
          const double fraction = (threshold - V[n]) / (V[n + 1] - V[n]);
          m.APD90 = (n + fraction) * dt - act * dt;
          break;
        }
      }
    }

    m.INa_min = *std::min_element(trajectory.INa.begin() + first,
                                  trajectory.INa.begin() + end);
    m.Cai_max = *std::max_element(trajectory.Cai.begin() + first,
                                  trajectory.Cai.begin() + end);
    m.k_at_stim = trajectory.k[first];
    beats.push_back(m);
  }
  return beats;
}

void write_trajectory(const std::string &directory, const std::string &name,
                      const Trajectory &trajectory) {
  std::ofstream file(directory + "/svmp_" + name + ".csv");
  file << "time_ms,V_mV,Cai,k,INa\n" << std::setprecision(10);
  for (std::size_t n = 0; n < trajectory.V.size(); ++n)
    file << n * dt << ',' << trajectory.V[n] << ',' << trajectory.Cai[n] << ','
         << trajectory.k[n] << ',' << trajectory.INa[n] << '\n';
}

// -----------------------------------------------------------------------------
// Test
// -----------------------------------------------------------------------------

struct OpenCarpRun {
  std::string case_name;
  std::string run;
};

class TTPSlowNaOpenCarp : public ::testing::TestWithParam<OpenCarpRun> {};

TEST_P(TTPSlowNaOpenCarp, MatchesBench) {
  const auto &[case_name, run_name] = GetParam();
  const RunProtocol run = protocol(run_name);

  TTPSlowNa::Parameters parameters;
  for (const auto &[name, value] : cases().at(case_name))
    parameters.set_scalar(name, value);

  const auto reference = reference_trace(case_name, run_name);
  ASSERT_FALSE(reference.empty()) << "no reference rows for " << run_name;
  ASSERT_EQ(reference.begin()->first, 0);
  ASSERT_EQ(reference.rbegin()->first, run.updates());

  std::vector<int> steps;
  for (const auto &entry : reference) steps.push_back(entry.first);

  // Start from the state bench started from (row 0 of the reference).
  const Trajectory trajectory =
      simulate(parameters, run, reference.at(0), steps);

  if (const char *directory = std::getenv("SVMP_OPENCARP_TRACE_DIR"))
    write_trajectory(directory, case_name + "_" + run_name, trajectory);

  // States at the checkpoints.
  std::map<std::string, double> max_error;
  for (const auto &[step, expected] : reference) {
    const auto &actual = trajectory.checkpoints.at(step);
    for (std::size_t i = 0; i < state_columns.size(); ++i) {
      const std::string &name = state_columns[i];
      const double error = std::abs(actual[i] - expected.at(name));
      const Tolerance &tolerance = state_tolerance.at(name);
      max_error[name] = std::max(max_error[name], error);
      EXPECT_LE(error, tolerance.abs + tolerance.rel * std::abs(expected.at(name)))
          << name << " at step " << step << " (t = " << step * dt
          << " ms): svMultiPhysics " << actual[i] << ", openCARP "
          << expected.at(name);
    }
    if (!std::isnan(expected.at("INa"))) {
      const double error = std::abs(trajectory.INa[step] - expected.at("INa"));
      max_error["INa"] = std::max(max_error["INa"], error);
      EXPECT_LE(error, state_tolerance.at("INa").abs)
          << "INa at step " << step << ": svMultiPhysics "
          << trajectory.INa[step] << ", openCARP " << expected.at("INa");
    }
  }

  // Per-beat metrics.
  const auto expected_beats = reference_metrics(case_name, run_name);
  const auto actual_beats = beat_metrics(run, trajectory);
  ASSERT_EQ(actual_beats.size(), expected_beats.size());

  const MetricTolerance tol;
  const auto relative = [](double a, double b) {
    return std::abs(a - b) / std::max(std::abs(b), 1e-30);
  };

  const bool verbose = std::getenv("SVMP_OPENCARP_VERBOSE") != nullptr;
  if (verbose) {
    std::cout << "[" << case_name << "/" << run_name << "] max checkpoint error:";
    for (const auto &[name, error] : max_error)
      std::cout << " " << name << "=" << std::setprecision(3) << error;
    std::cout << "\n";
  }

  for (std::size_t b = 0; b < expected_beats.size(); ++b) {
    const BeatMetrics &e = expected_beats[b];
    const BeatMetrics &a = actual_beats[b];
    SCOPED_TRACE("beat " + std::to_string(b));

    if (verbose) {
      std::cout << std::setprecision(6) << "  beat " << b << ": captured "
                << a.captured << "/" << e.captured << "  V_rest " << a.V_rest
                << "/" << e.V_rest << "  V_max " << a.V_max << "/" << e.V_max
                << "  dVdt " << a.dVdt_max << "/" << e.dVdt_max << "  t_act "
                << a.t_act << "/" << e.t_act << "  APD90 " << a.APD90 << "/"
                << e.APD90 << "  INa_min " << a.INa_min << "/" << e.INa_min
                << "  Cai_max " << a.Cai_max << "/" << e.Cai_max << "  k "
                << a.k_at_stim << "/" << e.k_at_stim << "\n";
    }

    EXPECT_EQ(a.captured, e.captured);
    EXPECT_NEAR(a.V_rest, e.V_rest, tol.V_rest);
    EXPECT_NEAR(a.V_max, e.V_max, tol.V_max);
    EXPECT_LE(relative(a.dVdt_max, e.dVdt_max), tol.dVdt_max)
        << "dV/dt_max: " << a.dVdt_max << " vs " << e.dVdt_max;
    EXPECT_NEAR(a.t_act, e.t_act, tol.t_act);
    EXPECT_LE(relative(a.INa_min, e.INa_min), tol.INa_min)
        << "INa_min: " << a.INa_min << " vs " << e.INa_min;
    EXPECT_LE(relative(a.Cai_max, e.Cai_max), tol.Cai_max)
        << "Cai_max: " << a.Cai_max << " vs " << e.Cai_max;
    EXPECT_NEAR(a.k_at_stim, e.k_at_stim, tol.k_at_stim);
    if (e.captured && a.captured) {
      EXPECT_NEAR(a.APD90, e.APD90, tol.APD90);
    }
  }
}

std::vector<OpenCarpRun> all_runs() {
  std::vector<OpenCarpRun> runs;
  for (const auto &[case_name, _] : cases())
    for (const auto &run : protocols()) runs.push_back({case_name, run.name});
  return runs;
}

INSTANTIATE_TEST_SUITE_P(
    IonicModelTrajectory, TTPSlowNaOpenCarp, ::testing::ValuesIn(all_runs()),
    [](const ::testing::TestParamInfo<OpenCarpRun> &info) {
      return info.param.case_name + "_" + info.param.run;
    });

} // namespace
