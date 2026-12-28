#include "column-stratigraphy/fn/ColumnStratigraphySummary.hpp"

#include "column-stratigraphy/fn/ColumnStratigraphySummaryInternal.hpp"

#include <algorithm>
#include <array>
#include <cstdint>

namespace derivean::simulation::columnStratigraphy {

ColumnStratigraphyDerivedSummary evaluateColumnStratigraphyDerivedSummary(const ColumnStratigraphyState& state,
                                                                          std::size_t columnIndex,
                                                                          double referenceTemperatureKelvin) noexcept {
    ColumnStratigraphyDerivedSummary summary{};
    if (columnIndex >= state.activeUnitCount.size()) {
        return summary;
    }
    const std::uint32_t activeCount = std::min(static_cast<std::uint32_t>(state.activeUnitCount[columnIndex]),
                                               static_cast<std::uint32_t>(state.layers.size()));
    if (activeCount == 0U) {
        return summary;
    }
    if (activeCount == 1U) {
        const auto layerZero = detail::buildLayerReadPointers(state.layers[0U]);
        if (detail::tryEvaluateSingleUnitPureCrystallineSummary(layerZero, columnIndex, summary)) {
            return summary;
        }
        return detail::evaluateMultiUnitDerivedSummaryFromLayerPointers(&layerZero, 1U, columnIndex,
                                                                        referenceTemperatureKelvin);
    }
    std::array<detail::StratigraphicLayerReadPointers, maximumStratigraphicUnitsPerColumn> layerPointers{};
    for (std::uint32_t unitIndex = 0U; unitIndex < activeCount; ++unitIndex) {
        layerPointers[unitIndex] = detail::buildLayerReadPointers(state.layers[unitIndex]);
    }
    return detail::evaluateMultiUnitDerivedSummaryFromLayerPointers(layerPointers.data(), activeCount, columnIndex,
                                                                    referenceTemperatureKelvin);
}

void writeExposedSurfaceSummaryForColumn(ColumnStratigraphyState& state, std::size_t columnIndex,
                                         const ColumnStratigraphyDerivedSummary& summary) noexcept {
    if (columnIndex >= state.exposedSurface.exposedThicknessMeters.size()) {
        return;
    }
    auto& exposed = state.exposedSurface;
    exposed.exposedThicknessMeters[columnIndex] = summary.exposedThicknessMeters;
    exposed.exposedCrystallineMaficFraction[columnIndex] = summary.exposedCrystallineMaficFraction;
    exposed.exposedCrystallineFelsicFraction[columnIndex] = summary.exposedCrystallineFelsicFraction;
    exposed.exposedCoarseClasticFraction[columnIndex] = summary.exposedCoarseClasticFraction;
    exposed.exposedFineClasticFraction[columnIndex] = summary.exposedFineClasticFraction;
    exposed.exposedCarbonateFraction[columnIndex] = summary.exposedCarbonateFraction;
    exposed.exposedEvaporiteFraction[columnIndex] = summary.exposedEvaporiteFraction;
    exposed.exposedPorosityFraction[columnIndex] = summary.exposedPorosityFraction;
    exposed.exposedCementationFraction[columnIndex] = summary.exposedCementationFraction;
    exposed.exposedBrittleDamageFraction[columnIndex] = summary.exposedBrittleDamageFraction;
}

} // namespace derivean::simulation::columnStratigraphy
