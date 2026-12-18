// SPDX-License-Identifier: BSD-3-Clause
//
// LocalGraphIsta -- thin C++ facade over the local-graph incremental timing
// engine (LocalSta + PtGraph) extracted from the lrf module.
//
// The ISTA exposes two API surfaces and deliberately owns NEITHER scheduling
// NOR traversal order:
//   * compute -- build a per-instance local timing graph and propagate
//                delay / arrival / required through it; what-if cell swap.
//   * write   -- commit a local result back onto the global sta::Graph.
// Deciding which instances to visit, in what order, with what parallelism,
// and when to commit is the optimizer's job. Build your optimizer on top.
//
// Lifecycle: construct with a fully-initialized sta::dbSta (design + liberty
// loaded), call prepare() once, then analyzeInstance()/commitToGlobal().
// Returned PtGraphs are owned by the underlying LocalSta.

#pragma once

#include <cstddef>
#include <memory>
#include <string>
#include <unordered_map>

namespace sta {
class dbSta;
class Instance;
class ArcDelayCalc;
class Parasitics;
class Pin;
class LibertyCell;
class LibertyPort;
}  // namespace sta

namespace lgista {

class LocalSta;
class PtGraph;

class LocalGraphIsta {
 public:
  explicit LocalGraphIsta(sta::dbSta* sta);
  ~LocalGraphIsta();

  LocalGraphIsta(const LocalGraphIsta&) = delete;
  LocalGraphIsta& operator=(const LocalGraphIsta&) = delete;

  // Bring the global timing graph up to date (arrivals + requireds). Safe to
  // call multiple times; cheap when nothing changed.
  void prepare();

  // Allocate private state against an already updated STA graph. Unlike
  // prepare()/analyzeOnly(), this performs no timing propagation or tag work.
  void initializeReadOnly();

  // Compute: build the local timing graph around one instance and propagate
  // delay / arrival / required through it. Returns the local graph (owned by
  // the engine) or nullptr if the instance has no usable driver. When
  // print_report is true a per-vertex timing dump is written to stdout.
  PtGraph* analyzeInstance(sta::Instance* inst, bool print_report = true);

  // Convenience: look the instance up by full hierarchical name first.
  PtGraph* analyzeInstance(const std::string& inst_name,
                           bool print_report = true);

  // Write API: commit a local graph's slew + arrival/required back onto the
  // global sta::Graph. Call after analyzeInstance() (or your own compute) when
  // you want the local result reflected globally. WHEN and in WHAT ORDER to
  // commit across instances is the optimizer's decision, not the ISTA's.
  void commitToGlobal(PtGraph* pt_graph);

  // Compute min and max delays, arrivals and requireds in the default
  // scene. Write back the cell and affected loads, including both slews. Does
  // NOT call prepare() (no full-graph updateTiming) — the caller is
  // responsible for the global graph being up to date.  Returns false if
  // the instance has no usable driver.
  bool analyzeAndCommit(sta::Instance* inst, int depth = 1);

  // Compute-only twin of analyzeAndCommit: build a local PtGraph around the
  // instance and propagate delay / arrival / required through it, but DO NOT
  // commit the result back onto the global sta::Graph. Returns an owned
  // PtGraph (the caller holds it); read local arrivals via
  // PtGraph::ptVertex(sta::Vertex*) + PtVertex::paths(). Each call returns an
  // INDEPENDENT graph, so candidates can be evaluated against a frozen global
  // baseline (and, in a later phase, in parallel). Like analyzeAndCommit it
  // does NOT call prepare() — the caller owns keeping the global graph up to
  // date. Returns nullptr if the instance has no usable driver.
  std::unique_ptr<PtGraph> analyzeOnly(sta::Instance* inst, int depth = 1);

  // Read-only mapped-cell trial in the default scene, both min/max APs.
  // Rebuilds internal combinational arcs and uses mapped target input caps.
  // The explicit pin map must cover every signal port, including same-master
  // identity trials. Throws on unsupported models, conditions, or tag topology.
  // No global timing writeback or database edits. Candidate RC must already be
  // in this engine's localParasiticsContainer().
  std::unique_ptr<PtGraph> analyzeTrial(
      sta::Instance* inst, int depth, sta::LibertyCell* target,
      const std::unordered_map<const sta::Pin*, sta::LibertyPort*>& overrides);

  // Granular wall-clock sub-step timings optionally filled by analyzeOnly
  // (set the out-pointer; only populated when non-null). All times in ms.
  struct AnalyzeTimings {
    double make_ptgraph_ms = 0;
    double recompute_para_ms = 0;
    double delays_ms = 0;
    double arrivals_ms = 0;
    double requireds_ms = 0;
  };
  // Arrivals computes both delay/arrival points but leaves requireds at
  // their baseline values. Only use it for read-only delay-based costs.
  enum class Analysis { MinMax, Arrivals, MaxOnly };
  std::unique_ptr<PtGraph> analyzeOnly(sta::Instance* inst, int depth,
                                       AnalyzeTimings* out_tm,
                                       Analysis analysis = Analysis::MinMax);

  // DEMO/convenience only: iterate every leaf instance and analyze it. This
  // imposes an iteration order, which is normally the optimizer's job -- use
  // it for smoke tests, not as the production traversal. Returns the number
  // of instances for which a local graph was built.
  size_t analyzeAll(bool print_report = false);

  LocalSta* localSta() { return local_sta_; }

  // Per-engine parasitics container (a LocalParasitics, exposed as the base
  // sta::Parasitics). A trial parasitic network built into this container is
  // preferred over the global scene by findLocalParasiticNetwork, enabling
  // per-thread candidate parasitics with no global writes. Null until the
  // engine is initialized (call analyzeOnly/analyzeAndCommit once first).
  sta::Parasitics* localParasiticsContainer();

 private:
  sta::dbSta* sta_ = nullptr;
  LocalSta* local_sta_ = nullptr;
  sta::ArcDelayCalc* arc_delay_calc_ = nullptr;
  bool prepared_ = false;

  // Lightweight init that creates LocalSta + ArcDelayCalc WITHOUT calling
  // updateTiming(true).  The global graph must already be built/levelized.
  void ensureInit();
  void propagate(PtGraph* graph, Analysis analysis, AnalyzeTimings* tm);
};

}  // namespace lgista
