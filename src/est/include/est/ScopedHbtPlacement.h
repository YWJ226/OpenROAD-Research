// SPDX-License-Identifier: BSD-3-Clause

#pragma once

#include <cstddef>

#include "est/HbtPlacement.h"

namespace odb {
class dbTechLayer;
}
namespace sta {
class Net;
class Pin;
class SpefWriter;
}

namespace est {

class EstimateParasitics;

// Use one fixed bond per mapped two-tier net during placement RC estimation.
// The caller owns the map for the entire scope. Existing STA annotations
// remain available to report_checks until the next estimate, as usual.
class ScopedHbtPlacement
{
 public:
  ScopedHbtPlacement(EstimateParasitics* estimator,
                     const HbtPlacementMap& assignments);
  ~ScopedHbtPlacement();
  ScopedHbtPlacement(const ScopedHbtPlacement&) = delete;
  ScopedHbtPlacement& operator=(const ScopedHbtPlacement&) = delete;
  std::size_t estimateCount() const { return estimate_count_; }

 private:
  friend class EstimateParasitics;
  bool estimate(const sta::Pin* driver,
                const sta::Net* net,
                sta::SpefWriter* spef);

  EstimateParasitics* estimator_;
  const HbtPlacementMap& assignments_;
  odb::dbTechLayer* bond_layer_;
  std::size_t estimate_count_ = 0;
};

}  // namespace est
