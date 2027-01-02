#pragma once

#include "arithmetic/fn/ExactSum.hpp"
#include "column-stratigraphy/schema/StratigraphicHorizonUnit.hpp"
#include "planet-columns/schema/PlanetColumns.hpp"
#include "stratigraphic-subgrid/fn/DisaggregateColumnStratigraphyWeights.hpp"
#include "stratigraphic-subgrid/schema/ParentColumnNormalizationScaleTable.hpp"
#include "stratigraphic-subgrid/schema/StratigraphicSubgridCell.hpp"
#include "stratigraphic-subgrid/schema/StratigraphicSubgridConservationReport.hpp"
#include "voronoi-sphere/location/fn/LocateDelaunayCell.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <span>
#include <vector>

namespace derivean::engine::stratigraphicSubgrid::detail {

[[nodiscard]] inline double interpolateDelaunayColumnElevation(
    const simulation::planetColumns::PlanetColumns& columns,
    const world::voronoiSphere::DelaunayBarycentricLocation& location) noexcept {
    double elevationMeters = 0.0;
    for (std::size_t corner = 0U; corner < 3U; ++corner) {
        const std::uint32_t cellIndex = location.vertexCellIndices[corner];
        if (cellIndex < columns.elevationMeters.size()) {
            elevationMeters += location.barycentricWeights[corner] * columns.elevationMeters[cellIndex];
        }
    }
    return elevationMeters;
}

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

template <typename ReadSlotValue>
inline void auditSingleChannelConservation(std::size_t memberCount, double parentDensity,
                                           std::span<const double> memberAreas, double targetReferenceArea,
                                           ReadSlotValue&& readSlotValue, bool isPoreFluid,
                                           std::vector<double>& scratchTerms,
                                           StratigraphicSubgridConservationReport& outColumnReport) noexcept {
    for (std::size_t slot = 0U; slot < memberCount; ++slot) {
        const double value = readSlotValue(slot);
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
}

inline void auditDisaggregatedHorizonConservation(
    const simulation::columnStratigraphy::StratigraphicHorizonUnit& parentUnit, std::uint32_t unitIndex,
    std::span<const std::uint32_t> memberIndices, std::span<const double> memberAreas, double targetReferenceArea,
    std::span<const StratigraphicSubgridCell> cells, std::vector<double>& scratchTerms,
    StratigraphicSubgridConservationReport& outColumnReport) noexcept {
    const std::size_t memberCount = memberIndices.size();
    const auto auditMember = [&](double parentDensity, auto memberSelector, bool isPoreFluid) noexcept {
        auditSingleChannelConservation(
            memberCount, parentDensity, memberAreas, targetReferenceArea,
            [&](std::size_t slot) noexcept {
                return memberSelector(cells[memberIndices[slot]].horizons[unitIndex]);
            },
            isPoreFluid, scratchTerms, outColumnReport);
    };
    auditMember(
        parentUnit.maficSilicateMassPerAreaKilogramsPerSquareMeter,
        [](const auto& unit) {
            return unit.maficSilicateMassPerAreaKilogramsPerSquareMeter;
        },
        false);
    auditMember(
        parentUnit.felsicSilicateMassPerAreaKilogramsPerSquareMeter,
        [](const auto& unit) {
            return unit.felsicSilicateMassPerAreaKilogramsPerSquareMeter;
        },
        false);
    auditMember(
        parentUnit.coarseClasticMassPerAreaKilogramsPerSquareMeter,
        [](const auto& unit) {
            return unit.coarseClasticMassPerAreaKilogramsPerSquareMeter;
        },
        false);
    auditMember(
        parentUnit.fineClasticMassPerAreaKilogramsPerSquareMeter,
        [](const auto& unit) {
            return unit.fineClasticMassPerAreaKilogramsPerSquareMeter;
        },
        false);
    auditMember(
        parentUnit.carbonateCarbonDioxideMassPerAreaKilogramsPerSquareMeter,
        [](const auto& unit) {
            return unit.carbonateCarbonDioxideMassPerAreaKilogramsPerSquareMeter;
        },
        false);
    auditMember(
        parentUnit.evaporiteMassPerAreaKilogramsPerSquareMeter,
        [](const auto& unit) {
            return unit.evaporiteMassPerAreaKilogramsPerSquareMeter;
        },
        false);
    auditMember(
        parentUnit.surfaceIronMassPerAreaKilogramsPerSquareMeter,
        [](const auto& unit) {
            return unit.surfaceIronMassPerAreaKilogramsPerSquareMeter;
        },
        false);
    auditMember(
        parentUnit.poreFluidMassPerAreaKilogramsPerSquareMeter,
        [](const auto& unit) {
            return unit.poreFluid.carrierFluidMassPerAreaKilogramsPerSquareMeter;
        },
        true);
}

// Audits conservation directly from member spatial weights without materializing 2.3 KB StratigraphicSubgridCell rows.
inline void auditDisaggregatedHorizonConservationFromWeights(
    const simulation::columnStratigraphy::StratigraphicHorizonUnit& parentUnit,
    const ParentColumnNormalizationScaleTable& scaleTable, std::uint32_t unitIndex,
    std::span<const DisaggregationSpatialWeights> memberWeights, std::span<const double> memberAreas,
    double targetReferenceArea, std::vector<double>& scratchTerms,
    StratigraphicSubgridConservationReport& outColumnReport) noexcept {
    const std::size_t memberCount = memberWeights.size();
    const auto& channelScales = scaleTable.channelScaleFactors[unitIndex];
    const double maficShare = scaleTable.maficSilicateShares[unitIndex];
    const auto computeTotalSilicate = [&](std::size_t slot) noexcept {
        const auto& weights = memberWeights[slot].channelWeights;
        return std::max(0.0, channelScales[0U] * weights[0U]) + std::max(0.0, channelScales[1U] * weights[1U]) +
               std::max(0.0, channelScales[2U] * weights[2U]);
    };
    for (std::size_t slot = 0U; slot < memberCount; ++slot) {
        const auto& weights = memberWeights[slot].channelWeights;
        const double coarseMass = std::max(0.0, channelScales[1U] * weights[1U]);
        const double fineMass = std::max(0.0, channelScales[2U] * weights[2U]);
        const double totalSilicateMass = std::max(0.0, channelScales[0U] * weights[0U]) + coarseMass + fineMass;
        const double maficMass = totalSilicateMass * maficShare;
        const double felsicMass = std::max(0.0, totalSilicateMass - maficMass);
        if (coarseMass + fineMass > maficMass + felsicMass + 1.0e-12 * std::max(1.0, totalSilicateMass)) {
            outColumnReport.hasSubpartitionViolation = true;
        }
    }
    auditSingleChannelConservation(
        memberCount, parentUnit.maficSilicateMassPerAreaKilogramsPerSquareMeter, memberAreas, targetReferenceArea,
        [&](std::size_t slot) noexcept {
            return computeTotalSilicate(slot) * maficShare;
        },
        false, scratchTerms, outColumnReport);
    auditSingleChannelConservation(
        memberCount, parentUnit.felsicSilicateMassPerAreaKilogramsPerSquareMeter, memberAreas, targetReferenceArea,
        [&](std::size_t slot) noexcept {
            const double totalSilicate = computeTotalSilicate(slot);
            return std::max(0.0, totalSilicate - totalSilicate * maficShare);
        },
        false, scratchTerms, outColumnReport);
    auditSingleChannelConservation(
        memberCount, parentUnit.coarseClasticMassPerAreaKilogramsPerSquareMeter, memberAreas, targetReferenceArea,
        [&](std::size_t slot) noexcept {
            return std::max(0.0, channelScales[1U] * memberWeights[slot].channelWeights[1U]);
        },
        false, scratchTerms, outColumnReport);
    auditSingleChannelConservation(
        memberCount, parentUnit.fineClasticMassPerAreaKilogramsPerSquareMeter, memberAreas, targetReferenceArea,
        [&](std::size_t slot) noexcept {
            return std::max(0.0, channelScales[2U] * memberWeights[slot].channelWeights[2U]);
        },
        false, scratchTerms, outColumnReport);
    auditSingleChannelConservation(
        memberCount, parentUnit.carbonateCarbonDioxideMassPerAreaKilogramsPerSquareMeter, memberAreas,
        targetReferenceArea,
        [&](std::size_t slot) noexcept {
            return std::max(0.0, channelScales[3U] * memberWeights[slot].channelWeights[3U]);
        },
        false, scratchTerms, outColumnReport);
    auditSingleChannelConservation(
        memberCount, parentUnit.evaporiteMassPerAreaKilogramsPerSquareMeter, memberAreas, targetReferenceArea,
        [&](std::size_t slot) noexcept {
            return std::max(0.0, channelScales[4U] * memberWeights[slot].channelWeights[4U]);
        },
        false, scratchTerms, outColumnReport);
    auditSingleChannelConservation(
        memberCount, parentUnit.surfaceIronMassPerAreaKilogramsPerSquareMeter, memberAreas, targetReferenceArea,
        [&](std::size_t slot) noexcept {
            return std::max(0.0, channelScales[5U] * memberWeights[slot].channelWeights[5U]);
        },
        false, scratchTerms, outColumnReport);
    auditSingleChannelConservation(
        memberCount, parentUnit.poreFluidMassPerAreaKilogramsPerSquareMeter, memberAreas, targetReferenceArea,
        [&](std::size_t slot) noexcept {
            return std::max(0.0, channelScales[6U] * memberWeights[slot].channelWeights[6U]);
        },
        true, scratchTerms, outColumnReport);
}

} // namespace derivean::engine::stratigraphicSubgrid::detail
