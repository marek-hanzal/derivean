#pragma once

#include "crust-evolution/constant/CrustEvolutionConstants.hpp"
#include "crust-evolution/fn/EvaluateCrustBuoyancyAndMelting.hpp"
#include "crust-evolution/fn/RecordSubductionThermalExchange.hpp"
#include "crust-evolution/schema/CrustPlanetState.hpp"
#include "crust-evolution/schema/CrustStepRateAccumulators.hpp"
#include "crust-evolution/schema/CrustSubcycleRates.hpp"
#include "crust-evolution/schema/CrustSubcycleWorkspace.hpp"
#include "crust-evolution/schema/CrustThermalExchangeBuffers.hpp"
#include "sphere/schema/VoronoiSphereGrid.hpp"

#include <algorithm>
#include <cstddef>
#include <cstdint>

namespace derivean::simulation::crustEvolution {

inline void applySubductionEdgeExchange(const sphere::VoronoiSphereGrid& grid, const CrustPlanetState& crustState,
                                        std::size_t edgeIndex, std::int8_t sideSign, std::uint32_t subductingCell,
                                        std::uint32_t overridingCell, double subductAreaSquareMeters,
                                        double& availableMantleMassKilograms, CrustSubcycleWorkspace& workspace,
                                        CrustThermalExchangeBuffers& thermalBuffers, CrustSubcycleRates& subcycleRates,
                                        CrustStepRateAccumulators& stepAccumulators) noexcept {
    if (subductAreaSquareMeters <= 0.0) {
        return;
    }
    const auto& subductingCellState = crustState.cells[subductingCell];
    const auto& overridingCellState = crustState.cells[overridingCell];
    const double basaltMass = subductingCellState.oceanicBasaltMassPerSquareMeter * subductAreaSquareMeters;
    const double continentalMass = subductingCellState.continentalFelsicMassPerSquareMeter * subductAreaSquareMeters;
    const double sedimentMass = subductingCellState.sedimentMassPerSquareMeter * subductAreaSquareMeters;
    const double totalSubductedMass = basaltMass + continentalMass + sedimentMass;

    workspace.basaltDeltaKilograms[subductingCell] -= basaltMass;
    workspace.continentalDeltaKilograms[subductingCell] -= continentalMass;
    workspace.orogenicContinentalDeltaKilograms[subductingCell] -= continentalMass;
    workspace.sedimentDeltaKilograms[subductingCell] -= sedimentMass;
    workspace.ageMassDeltaKilogramsSeconds[subductingCell] -=
        totalSubductedMass * subductingCellState.lithosphereAgeSeconds;
    workspace.plateThermalAgeAreaDeltaSquareMetersSeconds[subductingCell] -=
        subductingCellState.plateThermalAgeSeconds * subductAreaSquareMeters;
    workspace.plateThermalAreaDeltaSquareMeters[subductingCell] -= subductAreaSquareMeters;

    workspace.continentalDeltaKilograms[overridingCell] += continentalMass;
    workspace.orogenicContinentalDeltaKilograms[overridingCell] += continentalMass;
    workspace.ageMassDeltaKilogramsSeconds[overridingCell] +=
        continentalMass * subductingCellState.lithosphereAgeSeconds;

    const double arcFelsicMass = subductionArcFelsicConversionFraction * basaltMass;
    workspace.continentalDeltaKilograms[overridingCell] += arcFelsicMass;
    workspace.arcAddedKilograms[overridingCell] += arcFelsicMass;
    subcycleRates.basaltToMantleRecycledDeltaKilograms += basaltMass;
    subcycleRates.mantleToContinentalDeltaKilograms += arcFelsicMass;
    availableMantleMassKilograms += basaltMass - arcFelsicMass;

    const double accretedSediment = subductionSedimentAccretionFraction * sedimentMass;
    const double recycledSediment = sedimentMass - accretedSediment;
    workspace.sedimentDeltaKilograms[overridingCell] += accretedSediment;
    workspace.ageMassDeltaKilogramsSeconds[overridingCell] +=
        accretedSediment * subductingCellState.lithosphereAgeSeconds;
    subcycleRates.sedimentToMantleRecycledDeltaKilograms += recycledSediment;
    availableMantleMassKilograms += recycledSediment;

    double erodedContinentalMass = 0.0;
    const double overridingContinentalThickness = computeContinentalThicknessMeters(overridingCellState);
    if (overridingContinentalThickness > 0.0 && workspace.remainingErosionBudgetKilograms[overridingCell] > 0.0) {
        const double overridingArea = grid.cellAreasSquareMeters[overridingCell];
        const double requestedFraction =
            subductionTectonicErosionCoefficient *
            std::min(overridingContinentalThickness / continentalReferenceThicknessMeters, 2.0) *
            (subductAreaSquareMeters / overridingArea);
        const double requestedErosion =
            overridingCellState.continentalFelsicMassPerSquareMeter * overridingArea * requestedFraction;
        erodedContinentalMass =
            std::min(workspace.remainingErosionBudgetKilograms[overridingCell], std::max(0.0, requestedErosion));
        workspace.remainingErosionBudgetKilograms[overridingCell] -= erodedContinentalMass;
        workspace.continentalDeltaKilograms[overridingCell] -= erodedContinentalMass;
        workspace.ageMassDeltaKilogramsSeconds[overridingCell] -=
            erodedContinentalMass * overridingCellState.lithosphereAgeSeconds;
        subcycleRates.continentalToMantleRecycledDeltaKilograms += erodedContinentalMass;
        availableMantleMassKilograms += erodedContinentalMass;
    }

    recordSubductionThermalAndRadiogenicExchange(subductingCell, overridingCell, basaltMass, continentalMass,
                                                 accretedSediment, recycledSediment, arcFelsicMass,
                                                 erodedContinentalMass, thermalBuffers);

    stepAccumulators.edgeSubductedBasaltKilograms[edgeIndex] += basaltMass;
    stepAccumulators.edgeArcFelsicKilograms[edgeIndex] += arcFelsicMass;
    if (stepAccumulators.edgeFluxPolarityMixed[edgeIndex] == 0U) {
        if (stepAccumulators.edgeFluxSubductingSide[edgeIndex] == 0) {
            stepAccumulators.edgeFluxSubductingSide[edgeIndex] = sideSign;
        } else if (stepAccumulators.edgeFluxSubductingSide[edgeIndex] != sideSign) {
            stepAccumulators.edgeFluxSubductingSide[edgeIndex] = 0;
            stepAccumulators.edgeFluxPolarityMixed[edgeIndex] = 1U;
        }
    }
}

} // namespace derivean::simulation::crustEvolution
