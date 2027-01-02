#pragma once

#include "planet-columns/fn/ColumnEnthalpy.hpp"
#include "planet-columns/fn/CrustalLithologyTransferHelpers.hpp"
#include "planet-columns/fn/SyncBiogenicCarbonateSubpartition.hpp"
#include "planet-columns/schema/PlanetColumns.hpp"

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <span>

namespace derivean::simulation::columnAeolian::detail {

inline void finalizeAeolianMutatedBlockScalars(planetColumns::PlanetColumns& columns,
                                               std::span<const std::uint32_t> tileColumnIndices,
                                               std::uint64_t mutatedMask, std::span<const double> blockDeltaSoil,
                                               std::span<const double> blockPreviousCarbonate,
                                               std::span<const double> blockErodedRockDepth) noexcept {
    for (std::size_t offset = 0U; offset < tileColumnIndices.size(); ++offset) {
        if ((mutatedMask & (1ULL << offset)) == 0ULL) {
            continue;
        }
        const std::size_t cellIndex = tileColumnIndices[offset];
        if (blockDeltaSoil[offset] != 0.0 && cellIndex < columns.soilRegolithMassKilograms.size()) {
            const double maximumSoil =
                std::max(0.0, (columns.basaltMassKilograms[cellIndex] + columns.felsicMassKilograms[cellIndex]) -
                                  (columns.coarseSiliciclasticMassKilograms[cellIndex] +
                                   columns.fineSiliciclasticMassKilograms[cellIndex]));
            columns.soilRegolithMassKilograms[cellIndex] =
                std::clamp(columns.soilRegolithMassKilograms[cellIndex] + blockDeltaSoil[offset], 0.0, maximumSoil);
        }
        planetColumns::scaleBiogenicCarbonateProportionally(columns, cellIndex, blockPreviousCarbonate[offset]);
        planetColumns::erodeColumnVolcanicEdifices(columns, cellIndex, blockErodedRockDepth[offset]);

        const double updatedCrustMass = columns.basaltMassKilograms[cellIndex] +
                                        columns.felsicMassKilograms[cellIndex] +
                                        columns.surfaceIronMassKilograms[cellIndex];
        if (updatedCrustMass > 0.0) {
            const double felsicFraction =
                std::clamp(columns.felsicMassKilograms[cellIndex] / updatedCrustMass, 0.0, 1.0);
            const double ironFraction =
                std::clamp(columns.surfaceIronMassKilograms[cellIndex] / updatedCrustMass, 0.0, 1.0);
            const auto phase = planetColumns::computeCrustPhaseProperties(felsicFraction, ironFraction);
            const auto thermalState = planetColumns::invertCrustSpecificEnthalpyWithProperties(
                columns.crustInternalEnergyJoules[cellIndex] / updatedCrustMass, phase);
            columns.crustTemperatureKelvin[cellIndex] = thermalState.temperatureKelvin;
            columns.surfaceLiquidFraction[cellIndex] = thermalState.liquidFraction;
        }
    }
}

} // namespace derivean::simulation::columnAeolian::detail
