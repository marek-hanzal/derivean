#pragma once

#include "crust-evolution/schema/CrustThermalExchangeBuffers.hpp"

#include <algorithm>
#include <cstdint>
#include <span>

namespace derivean::simulation::crustEvolution {

// Extract igneous melt mass from upper mantle into one target crustal lithology at cellIndex, carrying upper-mantle
// specific enthalpy and incompatible-element enriched radiogenic HPE bounded by
// remainingUpperRadiogenicBudgetKilograms.
inline void recordUpperMantleToCrustExtraction(std::uint32_t cellIndex, double extractedMassKilograms,
                                               double radiogenicEnrichmentFactor, double sourceSpecificRadiogenicRatio,
                                               std::span<double> targetLithologyRadiogenicDeltaKilograms,
                                               CrustThermalExchangeBuffers& buffers) noexcept {
    if (!buffers.enabled || extractedMassKilograms <= 0.0) {
        return;
    }
    const double enthalpyTransfer = extractedMassKilograms * buffers.upperSpecificEnthalpy[cellIndex];
    const double requestedRadiogenic =
        radiogenicEnrichmentFactor * extractedMassKilograms * std::max(0.0, sourceSpecificRadiogenicRatio);
    const double radiogenicTransfer = std::min(
        std::max(0.0, buffers.remainingUpperRadiogenicBudgetKilograms[cellIndex]), std::max(0.0, requestedRadiogenic));
    buffers.remainingUpperRadiogenicBudgetKilograms[cellIndex] -= radiogenicTransfer;

    buffers.upperMantleMassDeltaKilograms[cellIndex] -= extractedMassKilograms;
    buffers.upperMantleEnthalpyDeltaJoules[cellIndex] -= enthalpyTransfer;
    buffers.upperMantleRadiogenicDeltaKilograms[cellIndex] -= radiogenicTransfer;
    buffers.crustEnthalpyDeltaJoules[cellIndex] += enthalpyTransfer;
    targetLithologyRadiogenicDeltaKilograms[cellIndex] += radiogenicTransfer;
}

} // namespace derivean::simulation::crustEvolution
