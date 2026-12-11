#pragma once

#include "crust-evolution/schema/CrustStepRateAccumulators.hpp"
#include "crust-evolution/schema/CrustSubcycleWorkspace.hpp"
#include "crust-evolution/schema/CrustThermalExchangeBuffers.hpp"
#include "crust-evolution/schema/CrustTransportDeltas.hpp"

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

[[nodiscard]] inline CrustThermalExchangeBuffers makeCrustThermalExchangeBuffers(CrustSubcycleWorkspace& workspace,
                                                                                 bool enabled) noexcept {
    return CrustThermalExchangeBuffers{
        .enabled = enabled,
        .upperSpecificEnthalpy = workspace.upperSpecificEnthalpy,
        .upperSpecificRadiogenic = workspace.upperSpecificRadiogenic,
        .crustSpecificEnthalpy = workspace.crustSpecificEnthalpy,
        .basaltSpecificRadiogenic = workspace.basaltSpecificRadiogenic,
        .continentalSpecificRadiogenic = workspace.continentalSpecificRadiogenic,
        .sedimentSpecificRadiogenic = workspace.sedimentSpecificRadiogenic,
        .remainingUpperRadiogenicBudgetKilograms = workspace.remainingUpperRadiogenicBudgetKilograms,
        .crustEnthalpyDeltaJoules = workspace.crustEnthalpyDeltaJoules,
        .basaltRadiogenicDeltaKilograms = workspace.basaltRadiogenicDeltaKilograms,
        .continentalRadiogenicDeltaKilograms = workspace.continentalRadiogenicDeltaKilograms,
        .sedimentRadiogenicDeltaKilograms = workspace.sedimentRadiogenicDeltaKilograms,
        .upperMantleMassDeltaKilograms = workspace.upperMantleMassDeltaKilograms,
        .upperMantleEnthalpyDeltaJoules = workspace.upperMantleEnthalpyDeltaJoules,
        .upperMantleRadiogenicDeltaKilograms = workspace.upperMantleRadiogenicDeltaKilograms,
        .slabCoolingDeltaJoules = workspace.slabCoolingDeltaJoules,
    };
}

[[nodiscard]] inline CrustTransportDeltas makeCrustTransportDeltas(CrustSubcycleWorkspace& workspace) noexcept {
    return CrustTransportDeltas{
        workspace.basaltDeltaKilograms,
        workspace.continentalDeltaKilograms,
        workspace.sedimentDeltaKilograms,
        workspace.ageMassDeltaKilogramsSeconds,
        workspace.plateThermalAgeAreaDeltaSquareMetersSeconds,
        workspace.plateThermalAreaDeltaSquareMeters,
        workspace.arcAddedKilograms,
        workspace.orogenicContinentalDeltaKilograms,
        workspace.crustEnthalpyDeltaJoules,
        workspace.basaltRadiogenicDeltaKilograms,
        workspace.continentalRadiogenicDeltaKilograms,
        workspace.sedimentRadiogenicDeltaKilograms,
        workspace.upperMantleMassDeltaKilograms,
        workspace.upperMantleEnthalpyDeltaJoules,
        workspace.upperMantleRadiogenicDeltaKilograms,
        workspace.upperSpecificEnthalpy,
        workspace.upperSpecificRadiogenic,
        workspace.remainingUpperRadiogenicBudgetKilograms,
        workspace.slabCoolingDeltaJoules,
    };
}

[[nodiscard]] inline CrustStepRateAccumulators prepareCrustStepRateAccumulators(CrustSubcycleWorkspace& workspace,
                                                                                std::size_t cellCount,
                                                                                std::size_t edgeCount) {
    workspace.stepHotspotAddedKilograms.assign(cellCount, 0.0);
    workspace.stepArcAddedKilograms.assign(cellCount, 0.0);
    workspace.stepOrogenicContinentalDeltaKilograms.assign(cellCount, 0.0);
    workspace.stepSlabCoolingJoules.assign(cellCount, 0.0);
    workspace.stepEdgeSubductedBasaltKilograms.assign(edgeCount, 0.0);
    workspace.stepEdgeArcFelsicKilograms.assign(edgeCount, 0.0);
    workspace.stepEdgeFluxSubductingSide.assign(edgeCount, 0);
    workspace.stepEdgeFluxPolarityMixed.assign(edgeCount, 0U);
    return CrustStepRateAccumulators{
        workspace.stepHotspotAddedKilograms,
        workspace.stepArcAddedKilograms,
        workspace.stepOrogenicContinentalDeltaKilograms,
        workspace.stepSlabCoolingJoules,
        workspace.stepEdgeSubductedBasaltKilograms,
        workspace.stepEdgeArcFelsicKilograms,
        workspace.stepEdgeFluxSubductingSide,
        workspace.stepEdgeFluxPolarityMixed,
    };
}

} // namespace derivean::simulation::crustEvolution
