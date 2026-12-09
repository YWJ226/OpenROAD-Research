// SPDX-License-Identifier: BSD-3-Clause
#include "est/HbtPlacement.h"

#include <exception>
#include <limits>

#include "hbta/HBInfoAssignment.h"
#include "odb/db.h"
#include "utl/Logger.h"

namespace est {

HbtPlacementMap readHbtPlacement(const std::string& hbinfo,
                                 const std::string& mapidx,
                                 odb::dbBlock* block,
                                 utl::Logger* logger)
{
  if (block == nullptr) {
    logger->error(utl::EST, 470, "Load a design before reading HBT assignments.");
  }

  hbta::HBInfoAssignment assignment;
  try {
    assignment = hbta::parsePlacementHBInfo(hbinfo, mapidx);
  } catch (const std::exception& error) {
    logger->error(utl::EST,
                  471,
                  "Cannot read HBT assignments from {}: {}",
                  hbinfo,
                  error.what());
  }

  const odb::Rect die = block->getDieArea();
  const bool has_die = die.xMin() < die.xMax() && die.yMin() < die.yMax();
  HbtPlacementMap sites;
  sites.reserve(assignment.nets.size());
  std::string first_missing;
  for (const auto& net : assignment.nets) {
    if (net.name.find('\0') != std::string::npos) {
      logger->error(
          utl::EST, 472, "HBInfo contains a net name with a null character.");
    }
    const auto& grid = assignment.grids[net.grid_index];
    if (grid.x < std::numeric_limits<int>::min()
        || grid.x > std::numeric_limits<int>::max()
        || grid.y < std::numeric_limits<int>::min()
        || grid.y > std::numeric_limits<int>::max()) {
      logger->error(utl::EST,
                    473,
                    "HBT location ({}, {}) for {} exceeds the OpenDB DBU range.",
                    grid.x,
                    grid.y,
                    net.name);
    }
    const odb::Point site(static_cast<int>(grid.x), static_cast<int>(grid.y));
    if (has_die && !die.intersects(site)) {
      logger->error(utl::EST,
                    474,
                    "HBT location ({}, {}) DBU for {} lies outside the die.",
                    grid.x,
                    grid.y,
                    net.name);
    }
    if (block->findNet(net.name.c_str())) {
      sites.emplace(net.name, site);
    } else if (first_missing.empty()) {
      first_missing = net.name;
    }
  }

  if (sites.empty()) {
    logger->error(utl::EST,
                  475,
                  "None of the {} HBT net names from {} match this design "
                  "(first missing: {}).",
                  assignment.nets.size(),
                  hbinfo,
                  first_missing);
  }
  if (!first_missing.empty()) {
    logger->warn(utl::EST,
                 476,
                 "Skipped {} HBT net names absent from this design (first missing: {}).",
                 assignment.nets.size() - sites.size(),
                 first_missing);
  }
  return sites;
}

}  // namespace est
