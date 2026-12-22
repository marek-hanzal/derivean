#include "surface-flow-patch/fn/PublishLocalSurfaceFlowSnapshot.hpp"

#include "surface-flow/constant/SurfaceFlowConstants.hpp"
#include "surface-relief/fn/EvaluateLocalSurfaceFlowSnapshot.hpp"
#include "surface-relief/fn/EvaluateMagmaOceanCrust.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <numbers>

namespace derivean::engine::surfaceFlowPatch {

void blendUnvisitedNeighborhoodApronCell(const LocalSurfaceFlowPatch& activePatch,
                                         const surfaceExplorer::LocalSurfaceFlowSnapshot& snapshot,
                                         double localEastMeters, double localSouthMeters, double baseElevationMeters,
                                         float baseTemperatureKelvin, float baseMobileDepthMeters,
                                         double& elevationMetersOut, float& temperatureKelvinOut) noexcept {
    const bool apronCellIsWet =
        static_cast<double>(baseMobileDepthMeters) > simulation::surfaceFlow::defaultWettingThresholdMeters;
    if (!apronCellIsWet) {
        // Strict wet/dry phase isolation: never smear wet rim temperatures or wave elevations onto dry solid rock.
        elevationMetersOut = baseElevationMeters;
        temperatureKelvinOut = baseTemperatureKelvin;
        return;
    }

    const float ambientBaseTemperature =
        surfaceExplorer::evaluateAmbientQuiescentSkinTemperatureKelvin(snapshot, baseTemperatureKelvin);
    elevationMetersOut = baseElevationMeters;
    temperatureKelvinOut = ambientBaseTemperature;

    const std::uint32_t side = activePatch.gridSideCells;
    const std::size_t cellCount = static_cast<std::size_t>(side) * static_cast<std::size_t>(side);
    if (!activePatch.hasActiveMobileFlow || side == 0U || activePatch.state.cells.size() != cellCount ||
        activePatch.cellBaseElevationsMeters.size() != cellCount ||
        activePatch.cellSkinTemperaturesKelvin.size() != cellCount || !(activePatch.cellSpacingMeters > 0.0)) {
        return;
    }
    const double tileHalfExtentMeters = 0.5 * static_cast<double>(side) * activePatch.cellSpacingMeters;
    const double spacingMeters = activePatch.cellSpacingMeters;
    const double columnCoordinate =
        std::clamp((localEastMeters + tileHalfExtentMeters) / spacingMeters - 0.5, 0.0, static_cast<double>(side - 1U));
    const double rowCoordinate = std::clamp((localSouthMeters + tileHalfExtentMeters) / spacingMeters - 0.5, 0.0,
                                            static_cast<double>(side - 1U));
    const std::size_t firstColumn = static_cast<std::size_t>(columnCoordinate);
    const std::size_t firstRow = static_cast<std::size_t>(rowCoordinate);
    const std::size_t secondColumn = std::min(firstColumn + 1U, static_cast<std::size_t>(side - 1U));
    const std::size_t secondRow = std::min(firstRow + 1U, static_cast<std::size_t>(side - 1U));
    const double weightEast = columnCoordinate - static_cast<double>(firstColumn);
    const double weightSouth = rowCoordinate - static_cast<double>(firstRow);

    double wetWeightSum = 0.0;
    double elevationDeltaSum = 0.0;
    double skinTemperatureSum = 0.0;
    const auto accumulateWetRim = [&](std::size_t row, std::size_t column, double weight) noexcept {
        const std::size_t cellIndex = row * side + column;
        const auto& cell = activePatch.state.cells[cellIndex];
        if (!(cell.mobileDepthMeters > simulation::surfaceFlow::defaultWettingThresholdMeters)) {
            return;
        }
        wetWeightSum += weight;
        elevationDeltaSum += weight * ((cell.bedElevationMeters + cell.mobileDepthMeters) -
                                       activePatch.cellBaseElevationsMeters[cellIndex]);
        skinTemperatureSum += weight * activePatch.cellSkinTemperaturesKelvin[cellIndex];
    };
    accumulateWetRim(firstRow, firstColumn, (1.0 - weightEast) * (1.0 - weightSouth));
    accumulateWetRim(firstRow, secondColumn, weightEast * (1.0 - weightSouth));
    accumulateWetRim(secondRow, firstColumn, (1.0 - weightEast) * weightSouth);
    accumulateWetRim(secondRow, secondColumn, weightEast * weightSouth);
    if (!(wetWeightSum > 1.0e-6)) {
        return;
    }
    const double rimElevationDelta = elevationDeltaSum / wetWeightSum;
    const double rimSkinTemperature = skinTemperatureSum / wetWeightSum;

    const double outsideBoxMeters =
        std::max(0.0, std::max(std::abs(localEastMeters), std::abs(localSouthMeters)) - tileHalfExtentMeters);
    const double radialDistanceMeters = std::hypot(localEastMeters, localSouthMeters);
    const double tileCornerRadiusMeters = tileHalfExtentMeters * std::numbers::sqrt2;
    constexpr double boxFadeDistanceMeters = 24.0;
    const double outerBlendStartRadiusMeters =
        std::max(tileCornerRadiusMeters + 6.0, snapshot.halfExtentMeters - snapshot.edgeBlendMarginMeters);
    const double boxProgress = std::clamp(outsideBoxMeters / boxFadeDistanceMeters, 0.0, 1.0);
    const double radialProgress = std::clamp((radialDistanceMeters - tileCornerRadiusMeters) /
                                                 std::max(1.0, outerBlendStartRadiusMeters - tileCornerRadiusMeters),
                                             0.0, 1.0);
    const double progress = std::max(boxProgress, radialProgress);
    const double quinticToAmbient =
        progress * progress * progress * (10.0 - 15.0 * progress + 6.0 * progress * progress);
    const double activeRimTaper = 1.0 - quinticToAmbient;

    elevationMetersOut = baseElevationMeters + rimElevationDelta * activeRimTaper;
    temperatureKelvinOut =
        static_cast<float>(static_cast<double>(ambientBaseTemperature) +
                           (rimSkinTemperature - static_cast<double>(ambientBaseTemperature)) * activeRimTaper);
}

} // namespace derivean::engine::surfaceFlowPatch
