// SPDX-License-Identifier: BSD-3-Clause
#pragma once

#include <string>
#include <unordered_map>

#include "odb/geom.h"

namespace odb {
class dbBlock;
}
namespace utl {
class Logger;
}

namespace est {

using HbtPlacementMap = std::unordered_map<std::string, odb::Point>;

// Keys are flat dbNet names. Points are assigned HBT sites in block DBU.
HbtPlacementMap readHbtPlacement(const std::string& hbinfo,
                                 const std::string& mapidx,
                                 odb::dbBlock* block,
                                 utl::Logger* logger);

}  // namespace est
