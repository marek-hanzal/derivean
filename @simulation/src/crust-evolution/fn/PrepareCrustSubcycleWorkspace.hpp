#pragma once

#include "crust-evolution/schema/CrustSubcycleWorkspace.hpp"

#include <cstddef>

namespace derivean::simulation::crustEvolution {

inline void prepareCrustSubcycleWorkspace(CrustSubcycleWorkspace& workspace, std::size_t cellCount) {
    workspace.basaltDeltaKilograms.assign(cellCount, 0.0);
    workspace.continentalDeltaKilograms.assign(cellCount, 0.0);
    workspace.sedimentDeltaKilograms.assign(cellCount, 0.0);
    workspace.ageMassDeltaKilogramsSeconds.assign(cellCount, 0.0);
    workspace.plateThermalAgeAreaDeltaSquareMetersSeconds.assign(cellCount, 0.0);
    workspace.plateThermalAreaDeltaSquareMeters.assign(cellCount, 0.0);
    workspace.arcAddedKilograms.assign(cellCount, 0.0);
    workspace.orogenicContinentalDeltaKilograms.assign(cellCount, 0.0);
    workspace.crustEnthalpyDeltaJoules.assign(cellCount, 0.0);
    workspace.basaltRadiogenicDeltaKilograms.assign(cellCount, 0.0);
    workspace.continentalRadiogenicDeltaKilograms.assign(cellCount, 0.0);
    workspace.sedimentRadiogenicDeltaKilograms.assign(cellCount, 0.0);
    workspace.upperMantleMassDeltaKilograms.assign(cellCount, 0.0);
    workspace.upperMantleEnthalpyDeltaJoules.assign(cellCount, 0.0);
    workspace.upperMantleRadiogenicDeltaKilograms.assign(cellCount, 0.0);
    workspace.slabCoolingDeltaJoules.assign(cellCount, 0.0);
    // Per-cell specific properties and budgets are overwritten unconditionally on every cell each subcycle.
    workspace.remainingErosionBudgetKilograms.resize(cellCount);
    workspace.upperSpecificEnthalpy.resize(cellCount);
    workspace.upperSpecificRadiogenic.resize(cellCount);
    workspace.crustSpecificEnthalpy.resize(cellCount);
    workspace.basaltSpecificRadiogenic.resize(cellCount);
    workspace.continentalSpecificRadiogenic.resize(cellCount);
    workspace.sedimentSpecificRadiogenic.resize(cellCount);
    workspace.remainingUpperRadiogenicBudgetKilograms.resize(cellCount);
}

} // namespace derivean::simulation::crustEvolution
