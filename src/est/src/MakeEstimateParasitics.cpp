// SPDX-License-Identifier: BSD-3-Clause
// Copyright (c) 2019-2025, The OpenROAD Authors

#include "est/MakeEstimateParasitics.h"

#include <exception>
#include <memory>
#include <utility>

#include "SteinerRenderer.h"
#include "est/EstimateParasitics.h"
#include "est/HbtPlacement.h"
#include "est/ScopedHbtPlacement.h"
#include "gui/gui.h"
#include "odb/db.h"
#include "ord/OpenRoad.hh"
#include "tcl.h"
#include "utl/decode.h"

extern "C" {
extern int Est_Init(Tcl_Interp* interp);
}

namespace est {
extern const char* est_tcl_inits[];

// Keep the assignment alive across GPL's initial, Nesterov and resizer calls.
// Returning a Tcl error from the nested command also releases the assignment.
static int withHbtPlacement(ClientData,
                            Tcl_Interp* interp,
                            int objc,
                            Tcl_Obj* const objv[])
{
  if (objc != 4) {
    Tcl_WrongNumArgs(interp, 1, objv, "hbinfo mapidx command");
    return TCL_ERROR;
  }
  try {
    auto* openroad = ord::OpenRoad::openRoad();
    auto* chip = openroad->getDb()->getChip();
    const auto assignments = readHbtPlacement(Tcl_GetString(objv[1]),
                                              Tcl_GetString(objv[2]),
                                              chip ? chip->getBlock() : nullptr,
                                              openroad->getLogger());
    ScopedHbtPlacement scope(openroad->getEstimateParasitics(), assignments);
    const int result = Tcl_EvalObjEx(interp, objv[3], TCL_EVAL_DIRECT);
    if (result == TCL_OK && scope.estimateCount() == 0) {
      openroad->getLogger()->warn(
          utl::EST,
          482,
          "No placed cross-tier net received HBT parasitics during this command.");
    }
    return result;
  } catch (const std::exception& error) {
    Tcl_SetObjResult(interp, Tcl_NewStringObj(error.what(), -1));
    return TCL_ERROR;
  }
}

void initGui(est::EstimateParasitics* estimate_parasitics)
{
  if (gui::Gui::enabled()) {
    auto steiner_renderer = std::make_unique<SteinerRenderer>();
    estimate_parasitics->initSteinerRenderer(std::move(steiner_renderer));
  }
}

void initTcl(Tcl_Interp* tcl_interp)
{
  // Define swig TCL commands.
  Est_Init(tcl_interp);
  Tcl_CreateObjCommand(tcl_interp,
                       "est::with_hbt_placement",
                       withHbtPlacement,
                       nullptr,
                       nullptr);
  // Eval encoded sta TCL sources.
  utl::evalTclInit(tcl_interp, est::est_tcl_inits);
}

}  // namespace est
