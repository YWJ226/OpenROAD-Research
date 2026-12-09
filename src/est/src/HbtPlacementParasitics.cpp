// SPDX-License-Identifier: BSD-3-Clause

#include "est/ScopedHbtPlacement.h"

#include <algorithm>
#include <array>
#include <cctype>
#include <cmath>
#include <map>
#include <optional>
#include <string>
#include <vector>

#include "est/EstimateParasitics.h"
#include "sta/ArcDelayCalc.hh"

namespace est {
namespace {

// Electrical model used by TaiWei TDP's cross-tier connection.
constexpr double kBondResistance = 6.3;        // ohms
constexpr double kBondEndCapacitance = 3e-16;  // farads on each die
constexpr double kContactResistance = 1.0e-3;  // ohms between coincident nodes
enum Tier
{
  bottom,
  upper
};

std::optional<Tier> namedTier(std::string name)
{
  std::transform(name.begin(), name.end(), name.begin(), [](unsigned char c) {
    return std::tolower(c);
  });
  if (name.find("upper") != std::string::npos) {
    return upper;
  }
  if (name.find("bottom") != std::string::npos) {
    return bottom;
  }
  return std::nullopt;
}

// Match the TDP importer (Architecture3D::layerOfMaster / layerOfBTerm).
Tier pinTier(odb::dbITerm* pin)
{
  auto* master = pin->getInst()->getMaster();
  if (auto tier = namedTier(master->getName())) {
    return *tier;
  }
  return namedTier(master->getLib()->getName()).value_or(bottom);
}

Tier pinTier(odb::dbBTerm* port, odb::dbTechLayer* bond_layer)
{
  int highest = -1;
  for (auto* bpin : port->getBPins()) {
    for (auto* box : bpin->getBoxes()) {
      auto* layer = box->getTechLayer();
      if (layer && layer->getType() == odb::dbTechLayerType::ROUTING) {
        highest = std::max(highest, layer->getNumber());
      }
    }
  }
  return bond_layer && highest >= 0 && highest < bond_layer->getNumber()
             ? bottom
             : upper;
}

template <typename Visitor>
void visitTierPins(odb::dbNet* net, odb::dbTechLayer* bond_layer, Visitor visit)
{
  for (auto* iterm : net->getITerms()) {
    visit(iterm, pinTier(iterm));
  }
  for (auto* port : net->getBTerms()) {
    visit(port, pinTier(port, bond_layer));
  }
}

struct Terminal
{
  std::vector<const sta::Pin*> pins;
  int node = 0;
};

struct TierTree
{
  std::map<odb::Point, Terminal> terminals;
  std::vector<stt::Branch> branches;
  odb::Point driver;

  void build(odb::dbNet* net,
             const odb::Point& bond,
             stt::SteinerTreeBuilder* builder)
  {
    terminals.try_emplace(bond);
    if (terminals.size() == 1) {
      // The pins on this die and the bond all occupy the same position.
      branches.push_back({bond.x(), bond.y(), 0});
    } else {
      std::vector<int> x, y;
      int root = 0;
      for (const auto& [pt, terminal] : terminals) {
        if (pt == driver) {
          root = x.size();
        }
        x.push_back(pt.x());
        y.push_back(pt.y());
      }
      branches = builder->makeSteinerTree(net, x, y, root).branch;
    }
    // FLUTE may reorder its terminals. The first degree branches are pins.
    for (size_t i = 0; i < terminals.size(); ++i) {
      const auto& pin = branches.at(i);
      terminals.at({pin.x, pin.y}).node = i;
    }
  }
};

double wireResistanceScale(odb::dbNet* net)
{
  if (auto* ndr = net->getNonDefaultRule()) {
    std::vector<odb::dbTechLayerRule*> rules;
    ndr->getLayerRules(rules);
    if (!rules.empty() && rules.front()->getWidth() > 0) {
      return static_cast<double>(rules.front()->getLayer()->getWidth())
             / rules.front()->getWidth();
    }
  }
  return 1.0;
}

}  // namespace

ScopedHbtPlacement::ScopedHbtPlacement(EstimateParasitics* estimator,
                                       const HbtPlacementMap& assignments)
    : estimator_(estimator), assignments_(assignments), bond_layer_(nullptr)
{
  if (estimator_->hasHbtPlacement()) {
    estimator_->logger_->error(
        utl::EST, 480, "A fixed HBT placement is already active.");
  }
  estimator_->initBlock();
  auto* block = estimator_->getBlock();
  bond_layer_ = block->getTech()->findLayer("hb_layer");
  for (auto* scene : estimator_->sta_->scenes()) {
    if (static_cast<size_t>(scene->index()) >= estimator_->wire_signal_cap_.size()
        || !(estimator_->wireSignalCapacitance(scene) > 0.0)) {
      estimator_->logger_->error(utl::EST,
                                 479,
                                 "Set signal wire RC for scene {} before "
                                 "estimating fixed HBT placement parasitics.",
                                 scene->name());
    }
    estimator_->sta_->ensureClkNetwork(scene->mode());
  }
  size_t crossings = 0;
  for (const auto& [name, location] : assignments_) {
    auto* net = block->findNet(name.c_str());
    if (!net || net->isSpecial() || net->getSigType().isSupply()) {
      continue;
    }
    auto* sta_net = estimator_->db_network_->dbToSta(net);
    if (estimator_->isPadNet(sta_net)) {
      continue;
    }
    const auto* drivers = estimator_->network_->drivers(sta_net);
    if (!drivers || drivers->empty()) {
      continue;
    }
    bool timed = false;
    for (auto* scene : estimator_->sta_->scenes()) {
      timed |= !estimator_->sta_->isIdealClock(*drivers->begin(), scene->mode());
    }
    std::array<bool, 2> has_tier{};
    visitTierPins(
        net, bond_layer_, [&](auto*, Tier tier) { has_tier[tier] = true; });
    crossings += timed && has_tier[bottom] && has_tier[upper];
  }
  if (!crossings) {
    estimator_->logger_->error(
        utl::EST,
        481,
        "No mapped net has a timed driver and terminals on both tiers.");
  }
  estimator_->logger_->info(utl::EST,
                            477,
                            "Fixed HBT placement: {} mapped nets, {} timed "
                            "crossings, bond R={} ohm, C={} F per end.",
                            assignments_.size(),
                            crossings,
                            kBondResistance,
                            kBondEndCapacitance);
  estimator_->hbt_placement_ = this;
}

ScopedHbtPlacement::~ScopedHbtPlacement()
{
  estimator_->hbt_placement_ = nullptr;
}

bool ScopedHbtPlacement::estimate(const sta::Pin* driver,
                                  const sta::Net* net,
                                  sta::SpefWriter* spef)
{
  auto* db_network = estimator_->db_network_;
  auto* db_net = db_network->staToDb(net);
  const auto assignment = assignments_.find(db_net->getConstName());
  if (assignment == assignments_.end()) {
    return false;
  }
  const auto& bond = assignment->second;
  std::array<TierTree, 2> trees;
  for (auto& tree : trees) {
    tree.driver = bond;
  }
  bool placed = true;
  visitTierPins(db_net, bond_layer_, [&](auto* db_pin, Tier tier) {
    const sta::Pin* pin = db_network->dbToSta(db_pin);
    auto& tree = trees[tier];
    const auto location = db_network->location(pin);
    tree.terminals[location].pins.push_back(pin);
    placed &= db_network->isPlaced(pin);
    if (pin == driver) {
      tree.driver = location;
    }
  });
  // Resizing can disconnect a tier after the assignments are loaded.
  if (!placed || trees[bottom].terminals.empty()
      || trees[upper].terminals.empty()) {
    return false;
  }
  std::vector<sta::Scene*> scenes;
  for (auto* scene : estimator_->sta_->scenes()) {
    if (!estimator_->sta_->isIdealClock(driver, scene->mode())) {
      scenes.push_back(scene);
    }
  }
  if (scenes.empty()) {
    return true;
  }
  for (auto& tree : trees) {
    tree.build(db_net, bond, estimator_->stt_builder_);
  }
  const bool is_clk = estimator_->global_router_->isNonLeafClock(db_net);
  const double r_scale = wireResistanceScale(db_net);
  for (auto* scene : scenes) {
    auto* parasitics = scene->parasitics(sta::MinMax::max());
    auto* graph = parasitics->makeParasiticNetwork(net, false);
    const double rh = is_clk ? estimator_->wireClkHResistance(scene)
                             : estimator_->wireSignalHResistance(scene);
    const double rv = is_clk ? estimator_->wireClkVResistance(scene)
                             : estimator_->wireSignalVResistance(scene);
    const double ch = is_clk ? estimator_->wireClkHCapacitance(scene)
                             : estimator_->wireSignalHCapacitance(scene);
    const double cv = is_clk ? estimator_->wireClkVCapacitance(scene)
                             : estimator_->wireSignalVCapacitance(scene);
    std::array<sta::ParasiticNode*, 2> endpoints;
    int base = 0;
    size_t resistor = 1;
    for (Tier tier : {bottom, upper}) {
      const auto& tree = trees[tier];
      std::vector<sta::ParasiticNode*> nodes;
      for (size_t i = 0; i < tree.branches.size(); ++i) {
        nodes.push_back(parasitics->ensureParasiticNode(
            graph, net, base++, estimator_->network_));
      }
      for (size_t i = 0; i < tree.branches.size(); ++i) {
        const auto& a = tree.branches[i];
        if (static_cast<size_t>(a.n) == i) {
          continue;  // FLUTE's root points back to itself.
        }
        const auto& b = tree.branches[a.n];
        const double dx = estimator_->dbuToMeters(std::abs(a.x - b.x));
        const double dy = estimator_->dbuToMeters(std::abs(a.y - b.y));
        const double capacitance = dx * ch + dy * cv;
        const double resistance = dx != 0.0 || dy != 0.0
                                      ? r_scale * (dx * rh + dy * rv)
                                      : kContactResistance;
        parasitics->incrCap(nodes[i], capacitance / 2.0);
        parasitics->makeResistor(
            graph, resistor++, resistance, nodes[i], nodes[a.n]);
        parasitics->incrCap(nodes[a.n], capacitance / 2.0);
      }
      for (const auto& [position, terminal] : tree.terminals) {
        for (const auto* pin : terminal.pins) {
          auto* pin_node = parasitics->ensureParasiticNode(
              graph, pin, estimator_->network_);
          parasitics->makeResistor(graph,
                                   resistor++,
                                   kContactResistance,
                                   pin_node,
                                   nodes[terminal.node]);
        }
      }
      endpoints[tier] = nodes[tree.terminals.at(bond).node];
    }
    parasitics->incrCap(endpoints[bottom], kBondEndCapacitance);
    parasitics->makeResistor(
        graph, resistor++, kBondResistance, endpoints[bottom], endpoints[upper]);
    parasitics->incrCap(endpoints[upper], kBondEndCapacitance);
    if (spef) {
      spef->writeNet(scene, net, graph, parasitics);
    }
    estimator_->arc_delay_calc_->reduceParasitic(
        graph, net, scene, sta::MinMaxAll::all());
    parasitics->deleteParasiticNetwork(net);
  }
  ++estimate_count_;
  debugPrint(estimator_->logger_,
             utl::EST,
             "hbt",
             1,
             "Estimated {} through fixed HBT ({}, {}) DBU.",
             db_net->getName(),
             bond.x(),
             bond.y());
  return true;
}

}  // namespace est
