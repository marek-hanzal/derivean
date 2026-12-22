#include "column-impacts/fn/EvolveMacroCraterCatalog.hpp"
#include "column-impacts/fn/EvolveMacroCraterCatalogInternal.hpp"

#include "column-impacts/constant/ColumnImpactConstants.hpp"
#include "column-impacts/fn/SampleColumnImpactProperties.hpp"
#include "crustal-impacts/constant/ImpactScalingConstants.hpp"
#include "crustal-impacts/fn/EvaluateFreshCraterShape.hpp"
#include "crustal-impacts/fn/EvaluateObliqueCraterGeometry.hpp"
#include "crustal-impacts/fn/ImpactCraterScaling.hpp"
#include "crustal-impacts/fn/MaterialCoordinateMapping.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <numbers>

namespace derivean::simulation::columnImpacts {
namespace {

struct PositiveRimVolumeBasisFactors {
    double simpleFactor = 0.0;
    double complexTwoTerraceFactor = 0.0;
    double complexThreeTerraceFactor = 0.0;
};

[[nodiscard]] const PositiveRimVolumeBasisFactors& sharedPositiveRimVolumeBasisFactors() noexcept {
    static const PositiveRimVolumeBasisFactors basisFactors = []() noexcept {
        const auto computeBasisFactor = [](double diameterMeters) noexcept -> double {
            constexpr double referenceGravity = crustalImpacts::earthReferenceSurfaceGravityMetersPerSecondSquared;
            const auto dimensions =
                crustalImpacts::computeVolumeConservingCraterDimensions(diameterMeters, referenceGravity);
            crustalImpacts::ImpactCraterRecord probe{};
            probe.rimRadiusMeters = static_cast<float>(dimensions.rimRadiusMeters);
            probe.excavationDepthMeters = static_cast<float>(dimensions.excavationDepthMeters);
            probe.rimHeightMeters = static_cast<float>(dimensions.rimHeightMeters);
            probe.centralUpliftHeightMeters = static_cast<float>(dimensions.centralUpliftHeightMeters);
            probe.complexityBlend = static_cast<float>(dimensions.complexityBlend);
            probe.impactAngleRadians = static_cast<float>(0.5 * std::numbers::pi);
            const double volume = crustalImpacts::computeCraterPositiveRimVolumeCubicMeters(probe, referenceGravity);
            const double referenceScale =
                std::numbers::pi * dimensions.rimRadiusMeters * dimensions.rimRadiusMeters * dimensions.rimHeightMeters;
            return referenceScale > 0.0 ? (volume / referenceScale) : 0.0;
        };
        return PositiveRimVolumeBasisFactors{
            .simpleFactor = computeBasisFactor(1'000.0),
            .complexTwoTerraceFactor = computeBasisFactor(20'000.0),
            .complexThreeTerraceFactor = computeBasisFactor(200'000.0),
        };
    }();
    return basisFactors;
}

} // namespace

double computeEvictedCraterPositiveRimVolumeCubicMeters(const crustalImpacts::ImpactCraterRecord& record,
                                                        double gravityMetersPerSecondSquared) noexcept {
    const auto geometry = crustalImpacts::prepareObliqueCraterGeometry(record, gravityMetersPerSecondSquared);
    if (!(geometry.rimRadiusMeters > 0.0)) {
        return 0.0;
    }
    const double degradation = std::clamp(static_cast<double>(record.degradationFraction), 0.0, 1.0);
    const double retentionScale = std::max(1.0 - degradation, 0.0);
    const double obliqueDepthScale =
        geometry.isElliptical ? (geometry.semiMinorAxisMeters / geometry.rimRadiusMeters) : 1.0;
    const double effectiveExcavation =
        static_cast<double>(record.excavationDepthMeters) * retentionScale * obliqueDepthScale;
    const double effectiveRim = static_cast<double>(record.rimHeightMeters) * retentionScale * obliqueDepthScale;
    const double burialFill = std::max(static_cast<double>(record.burialFillMeters), 0.0);
    if (!(effectiveRim > 0.0) || burialFill >= effectiveExcavation + effectiveRim) {
        return 0.0;
    }
    if (burialFill > effectiveExcavation) {
        return crustalImpacts::computeCraterPositiveRimVolumeCubicMeters(record, gravityMetersPerSecondSquared);
    }

    const double complexity = std::clamp(static_cast<double>(record.complexityBlend), 0.0, 1.0);
    const double peakRingBlend =
        crustalImpacts::computePeakRingBlend(2.0 * geometry.rimRadiusMeters, gravityMetersPerSecondSquared);
    const auto& basis = sharedPositiveRimVolumeBasisFactors();
    const double complexFactor =
        (1.0 - peakRingBlend) * basis.complexTwoTerraceFactor + peakRingBlend * basis.complexThreeTerraceFactor;
    const double blendedFactor = (1.0 - complexity) * basis.simpleFactor + complexity * complexFactor;
    return std::numbers::pi * geometry.rimRadiusMeters * geometry.rimRadiusMeters * effectiveRim * blendedFactor;
}

namespace detail {

std::expected<void, std::string> retainOrEvictMacroCraters(planetColumns::PlanetColumns& columns,
                                                           std::size_t inputCount, double gravityMetersPerSecondSquared,
                                                           MacroCraterEvolutionWorkspace& workspace) {
    const auto& grid = *columns.grid;
    const std::uint32_t cellCount = grid.totalCellCount;
    auto& catalog = columns.impactCraters;
    auto& priorMacroCraters = catalog.macroCraters;

    workspace.scoredEntries.clear();
    for (std::size_t index = 0U; index < inputCount; ++index) {
        if (workspace.survivedFlags[index] == 0U) {
            continue;
        }
        const auto& crater = workspace.evolvedRecords[index];
        const double score =
            computeResidualMacroCraterReliefMeters(crater) + 0.04 * static_cast<double>(crater.rimRadiusMeters);
        workspace.scoredEntries.push_back(ScoredMacroCraterEntry{
            .retentionScore = score,
            .recordIndex = static_cast<std::uint32_t>(index),
        });
    }

    priorMacroCraters.clear();
    if (workspace.scoredEntries.size() <= maximumRetainedSubResolutionMacroCraters) {
        for (const auto& entry : workspace.scoredEntries) {
            if (auto appended = priorMacroCraters.append(workspace.evolvedRecords[entry.recordIndex]); !appended) {
                return std::unexpected("Column impacts macro crater retention write failed: " + appended.error());
            }
        }
        return {};
    }

    std::ranges::sort(workspace.scoredEntries, [](const auto& left, const auto& right) noexcept {
        if (left.retentionScore != right.retentionScore) {
            return left.retentionScore > right.retentionScore;
        }
        return left.recordIndex < right.recordIndex;
    });

    if (workspace.cellBurialDeltaMeters.size() != cellCount) {
        workspace.cellBurialDeltaMeters.assign(cellCount, 0.0);
        workspace.cellOpticalDelta.assign(cellCount, 0.0);
        workspace.cellTouchStamp.assign(cellCount, 0U);
        workspace.currentTouchStamp = 0U;
    }
    if (workspace.currentTouchStamp == std::numeric_limits<std::uint32_t>::max()) {
        std::ranges::fill(workspace.cellTouchStamp, 0U);
        workspace.currentTouchStamp = 0U;
    }
    const std::uint32_t activeStamp = ++workspace.currentTouchStamp;
    workspace.touchedCells.clear();

    for (std::size_t slot = maximumRetainedSubResolutionMacroCraters; slot < workspace.scoredEntries.size(); ++slot) {
        const auto& evicted = workspace.evolvedRecords[workspace.scoredEntries[slot].recordIndex];
        const std::uint32_t hostCell = evicted.hostCellIndex;
        if (hostCell >= cellCount) {
            continue;
        }
        const double cellArea = std::max(grid.cellAreasSquareMeters[hostCell], 1.0);
        const double rimVolume =
            computeEvictedCraterPositiveRimVolumeCubicMeters(evicted, gravityMetersPerSecondSquared);
        const double gardeningBurialMeters = std::max(0.0, rimVolume / cellArea);
        const double rimRadius = std::max(static_cast<double>(evicted.rimRadiusMeters), 0.0);
        const double footprintFraction = std::clamp((std::numbers::pi * rimRadius * rimRadius) / cellArea, 0.0, 0.5);
        const double gardeningOpticalIncrement =
            footprintFraction > 0.0 ? -std::log(std::max(1.0 - footprintFraction, 1.0e-6)) : 0.0;

        if (workspace.cellTouchStamp[hostCell] != activeStamp) {
            workspace.cellTouchStamp[hostCell] = activeStamp;
            workspace.cellBurialDeltaMeters[hostCell] = 0.0;
            workspace.cellOpticalDelta[hostCell] = 0.0;
            workspace.touchedCells.push_back(hostCell);
        }
        workspace.cellBurialDeltaMeters[hostCell] += gardeningBurialMeters;
        workspace.cellOpticalDelta[hostCell] += gardeningOpticalIncrement;
    }

    const bool hasBandArrays = catalog.cellMesoscaleBandFluencePerSquareKilometer.size() == cellCount &&
                               catalog.cellMesoscaleBandReferenceFluencePerSquareKilometer.size() == cellCount &&
                               catalog.cellMesoscaleBandHistoryTracks.size() == cellCount;

    for (const std::uint32_t hostCell : workspace.touchedCells) {
        const double updatedBurial = std::min(static_cast<double>(catalog.cellImpactBurialDepthMeters[hostCell]) +
                                                  workspace.cellBurialDeltaMeters[hostCell],
                                              crustalImpacts::maximumCumulativeBurialDepthMeters);
        const double priorOptical = readPriorDegradationOpticalDepth(catalog.cellImpactHistoryTracks[hostCell],
                                                                     catalog.cellImpactDegradation[hostCell]);
        const double updatedOptical = priorOptical + workspace.cellOpticalDelta[hostCell];
        catalog.cellImpactBurialDepthMeters[hostCell] = static_cast<float>(updatedBurial);
        catalog.cellImpactDegradation[hostCell] =
            static_cast<float>(std::clamp(1.0 - std::exp(-std::min(updatedOptical, 60.0)), 0.0, 1.0));
        crustalImpacts::appendCellImpactHistoryKnot(
            catalog.cellImpactHistoryTracks[hostCell],
            static_cast<double>(catalog.cellImpactFluencePerSquareKilometer[hostCell]), updatedBurial, updatedOptical);
        if (hasBandArrays && crustalImpacts::hasCellSynchronizedMesoscaleBandData(catalog, hostCell)) {
            for (std::uint32_t bandIndex = 0U; bandIndex < crustalImpacts::mesoscaleBandCount; ++bandIndex) {
                const double bandFluence = std::max(
                    static_cast<double>(catalog.cellMesoscaleBandFluencePerSquareKilometer[hostCell][bandIndex]), 0.0);
                auto& bandTrack = catalog.cellMesoscaleBandHistoryTracks[hostCell][bandIndex];
                const double priorBandOpticalDepth =
                    bandTrack.knotCount > 0U
                        ? readPriorDegradationOpticalDepth(bandTrack, catalog.cellImpactDegradation[hostCell])
                        : priorOptical;
                crustalImpacts::appendCellImpactHistoryKnot(bandTrack, bandFluence, updatedBurial,
                                                            priorBandOpticalDepth +
                                                                workspace.cellOpticalDelta[hostCell]);
            }
            catalog.cellMesoscaleBandReferenceFluencePerSquareKilometer[hostCell] =
                catalog.cellImpactFluencePerSquareKilometer[hostCell];
        }
    }

    for (std::uint32_t slot = 0U; slot < maximumRetainedSubResolutionMacroCraters; ++slot) {
        if (auto appended =
                priorMacroCraters.append(workspace.evolvedRecords[workspace.scoredEntries[slot].recordIndex]);
            !appended) {
            return std::unexpected("Column impacts macro crater pruning write failed: " + appended.error());
        }
    }
    return {};
}

} // namespace detail
} // namespace derivean::simulation::columnImpacts
