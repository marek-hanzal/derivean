#pragma once

#include "arithmetic/fn/ExactSum.hpp"
#include "column-stratigraphy/schema/StratigraphicHorizonUnit.hpp"
#include "stratigraphic-subgrid/schema/StratigraphicInventorySubgrid.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <span>
#include <vector>

namespace derivean::engine::stratigraphicSubgrid::detail {

[[nodiscard]] inline double computeSubgridExactSum(std::span<const double> values) noexcept {
    double runningSum = 0.0;
    double residual = 0.0;
    for (const double value : values) {
        const auto [nextSum, roundingError] = core::exactSum(runningSum, value);
        runningSum = nextSum;
        residual += roundingError;
    }
    return runningSum + residual;
}

inline void auditDisaggregatedHorizonConservation(
    const simulation::columnStratigraphy::StratigraphicHorizonUnit& parentUnit, std::uint32_t unitIndex,
    std::span<const std::uint32_t> memberIndices, std::span<const double> memberAreas, double targetReferenceArea,
    std::span<const StratigraphicSubgridCell> cells, std::vector<double>& scratchTerms,
    StratigraphicSubgridConservationReport& outColumnReport) noexcept {
    const std::size_t memberCount = memberIndices.size();
    const auto auditField = [&](double parentDensity, auto readMemberDensity, bool isPoreFluid) noexcept {
        for (std::size_t slot = 0U; slot < memberCount; ++slot) {
            const double value = readMemberDensity(cells[memberIndices[slot]].horizons[unitIndex]);
            if (value < 0.0 || !std::isfinite(value)) {
                outColumnReport.hasNegativeMassViolation = true;
            }
            scratchTerms[slot] = value * memberAreas[slot];
        }
        const double actualTotalMass = computeSubgridExactSum(scratchTerms);
        const double expectedTotalMass = parentDensity * targetReferenceArea;
        if (expectedTotalMass > 0.0) {
            const double relativeError = std::abs(actualTotalMass - expectedTotalMass) / expectedTotalMass;
            if (isPoreFluid) {
                outColumnReport.maximumPoreFluidRelativeError =
                    std::max(outColumnReport.maximumPoreFluidRelativeError, relativeError);
            } else {
                outColumnReport.maximumSolidConstituentRelativeError =
                    std::max(outColumnReport.maximumSolidConstituentRelativeError, relativeError);
            }
        }
    };

    auditField(
        parentUnit.maficSilicateMassPerAreaKilogramsPerSquareMeter,
        [](const auto& unit) {
            return unit.maficSilicateMassPerAreaKilogramsPerSquareMeter;
        },
        false);
    auditField(
        parentUnit.felsicSilicateMassPerAreaKilogramsPerSquareMeter,
        [](const auto& unit) {
            return unit.felsicSilicateMassPerAreaKilogramsPerSquareMeter;
        },
        false);
    auditField(
        parentUnit.coarseClasticMassPerAreaKilogramsPerSquareMeter,
        [](const auto& unit) {
            return unit.coarseClasticMassPerAreaKilogramsPerSquareMeter;
        },
        false);
    auditField(
        parentUnit.fineClasticMassPerAreaKilogramsPerSquareMeter,
        [](const auto& unit) {
            return unit.fineClasticMassPerAreaKilogramsPerSquareMeter;
        },
        false);
    auditField(
        parentUnit.carbonateCarbonDioxideMassPerAreaKilogramsPerSquareMeter,
        [](const auto& unit) {
            return unit.carbonateCarbonDioxideMassPerAreaKilogramsPerSquareMeter;
        },
        false);
    auditField(
        parentUnit.evaporiteMassPerAreaKilogramsPerSquareMeter,
        [](const auto& unit) {
            return unit.evaporiteMassPerAreaKilogramsPerSquareMeter;
        },
        false);
    auditField(
        parentUnit.surfaceIronMassPerAreaKilogramsPerSquareMeter,
        [](const auto& unit) {
            return unit.surfaceIronMassPerAreaKilogramsPerSquareMeter;
        },
        false);
    auditField(
        parentUnit.poreFluidMassPerAreaKilogramsPerSquareMeter,
        [](const auto& unit) {
            return unit.poreFluid.carrierFluidMassPerAreaKilogramsPerSquareMeter;
        },
        true);
}

} // namespace derivean::engine::stratigraphicSubgrid::detail
