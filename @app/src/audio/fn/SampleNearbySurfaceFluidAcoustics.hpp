#pragma once

#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"
#include "surface-explorer/schema/SurfaceExplorer.hpp"
#include "surface-relief/fn/BuildPlanetarySurfaceRelief.hpp"
#include "surface-relief/fn/EvaluateLocalSurfaceFlowSnapshot.hpp"
#include "surface-relief/fn/SampleLocalSurfaceFlow.hpp"
#include "surface-relief/schema/SurfaceRelief.hpp"
#include "voronoi-sphere/location/fn/LocateDelaunayCell.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <glm/geometric.hpp>
#include <glm/vec2.hpp>
#include <glm/vec3.hpp>

namespace derivean::application::audio {

struct NearbyFluidAcousticSample {
    double dischargeCubicMetersPerSecond = 0.0;
    double speedMetersPerSecond = 0.0;
    double depthMeters = 0.0;
    double foamFraction = 0.0;
    double waveExposureFraction = 0.0;
    double fluidDensityKilogramsPerCubicMeter = 998.0;
    double distanceMeters = 32.0;
    double stereoPan = 0.0;
};

// Samples authoritative local 128x128 shallow-fluid flow patches and (when local liquid is present) macro hydrologic
// discharge Q (#683) around the observer for directional turbulent fluid and Minnaert bubble synthesis (#721).
[[nodiscard]] inline NearbyFluidAcousticSample sampleNearbySurfaceFluidAcoustics(
    const engine::surfaceExplorer::SurfaceExplorer& explorer, const engine::surfaceExplorer::SurfaceRelief* relief,
    double planetRadiusMeters, glm::dvec3 listenerRightChartUnit, double localSurfaceWaterDepthMeters) noexcept {
    NearbyFluidAcousticSample result{};
    if (relief == nullptr) {
        return result;
    }

    const glm::dvec3 observerDirection = engine::surfaceExplorer::surfaceGroundDirection(explorer, planetRadiusMeters);

    double macroColumnDischargeCubicMetersPerSecond = 0.0;
    if (relief->planetaryCells != nullptr &&
        engine::surfaceExplorer::hasValidPlanetarySurfaceRelief(*relief->planetaryCells) &&
        relief->planetaryCells->grid != nullptr) {
        const auto& planetary = *relief->planetaryCells;
        const auto& drainage = planetary.processFields.drainage;
        if (!drainage.runoffDischargeCubicMetersPerSecond.empty()) {
            const std::uint32_t cellIndex = world::voronoiSphere::locateVoronoiCell(
                *planetary.grid, {observerDirection.x, observerDirection.y, observerDirection.z});
            if (cellIndex < drainage.runoffDischargeCubicMetersPerSecond.size()) {
                const double columnDischarge =
                    static_cast<double>(drainage.runoffDischargeCubicMetersPerSecond[cellIndex]);
                if (std::isfinite(columnDischarge) && columnDischarge > 0.0) {
                    macroColumnDischargeCubicMetersPerSecond = columnDischarge;
                }
            }
        }
    }

    bool foundLocalFluid = false;
    if (relief->localFlow != nullptr && engine::surfaceExplorer::hasValidLocalSurfaceFlowSnapshot(*relief->localFlow)) {
        const auto& patch = *relief->localFlow;
        const std::size_t gridSide = static_cast<std::size_t>(patch.gridSideCells);
        constexpr std::array<glm::dvec2, 5U> probeOffsetsMeters{
            glm::dvec2{0.0, 0.0}, glm::dvec2{8.0, 0.0},  glm::dvec2{-8.0, 0.0},
            glm::dvec2{0.0, 8.0}, glm::dvec2{0.0, -8.0},
        };
        double bestActivity = -1.0;
        const double safeRadius = std::max(planetRadiusMeters, 1.0);
        for (const glm::dvec2 offsetMeters : probeOffsetsMeters) {
            const glm::dvec2 probeChart = explorer.chartMeters + offsetMeters;
            const glm::dvec3 probeDirection = glm::normalize(explorer.up + explorer.east * (probeChart.x / safeRadius) +
                                                             explorer.south * (probeChart.y / safeRadius));
            glm::dvec2 patchLocalMeters{0.0, 0.0};
            if (!engine::surfaceExplorer::projectDirectionOntoLocalFlowPatch(patch, probeDirection, patchLocalMeters)) {
                continue;
            }
            const double gridEast =
                (patchLocalMeters.x + patch.halfExtentMeters) / std::max(patch.cellSpacingMeters, 1.0e-3) - 0.5;
            const double gridSouth =
                (patchLocalMeters.y + patch.halfExtentMeters) / std::max(patch.cellSpacingMeters, 1.0e-3) - 0.5;
            if (gridEast < 0.0 || gridSouth < 0.0 || gridEast >= static_cast<double>(gridSide - 1U) ||
                gridSouth >= static_cast<double>(gridSide - 1U)) {
                continue;
            }
            const auto cellEast = static_cast<std::size_t>(gridEast);
            const auto cellSouth = static_cast<std::size_t>(gridSouth);
            const double weightEast = gridEast - static_cast<double>(cellEast);
            const double weightSouth = gridSouth - static_cast<double>(cellSouth);
            const std::size_t northWestIndex = cellSouth * gridSide + cellEast;
            const std::size_t northEastIndex = northWestIndex + 1U;
            const std::size_t southWestIndex = (cellSouth + 1U) * gridSide + cellEast;
            const std::size_t southEastIndex = southWestIndex + 1U;
            double patchElevationMeters = 0.0;
            const auto attributes = engine::surfaceExplorer::sampleLocalFlowGridAttributes(
                patch, southWestIndex, southEastIndex, northWestIndex, northEastIndex, weightEast, weightSouth,
                patchElevationMeters);
            if (attributes.mobileDepthMeters <= 0.01f) {
                continue;
            }
            const double flowSpeed = std::hypot(static_cast<double>(attributes.surfaceVelocityEastMetersPerSecond),
                                                static_cast<double>(attributes.surfaceVelocitySouthMetersPerSecond));
            const double foam = std::clamp(static_cast<double>(attributes.shallowWaterBreakingFoamFraction), 0.0, 1.0);
            const double waveExposure = std::clamp(static_cast<double>(attributes.waveExposureFraction), 0.0, 1.0);
            const double activity = flowSpeed + foam * 2.5 + waveExposure * 0.6;
            if (activity > bestActivity) {
                bestActivity = activity;
                foundLocalFluid = true;
                result.speedMetersPerSecond = flowSpeed;
                result.depthMeters = static_cast<double>(attributes.mobileDepthMeters);
                result.foamFraction = foam;
                result.waveExposureFraction = waveExposure;
                // Continuous thermal liquid density proxy (hot silicate melt ~2650 kg/m^3 vs cool liquid ~998 kg/m^3).
                const double hotMeltBlend =
                    std::clamp((static_cast<double>(attributes.temperatureKelvin) - 600.0) / 500.0, 0.0, 1.0);
                result.fluidDensityKilogramsPerCubicMeter = 998.0 + 1'652.0 * hotMeltBlend;
                const double probeDistance = glm::length(offsetMeters);
                result.distanceMeters = std::max(probeDistance, 1.0);
                if (probeDistance > 0.5) {
                    const glm::dvec3 offsetChart{offsetMeters.x / probeDistance, 0.0, offsetMeters.y / probeDistance};
                    result.stereoPan = std::clamp(glm::dot(offsetChart, listenerRightChartUnit), -1.0, 1.0);
                } else {
                    result.stereoPan = 0.0;
                }
                const double localUnitDischarge =
                    result.depthMeters * result.speedMetersPerSecond * patch.cellSpacingMeters;
                result.dischargeCubicMetersPerSecond =
                    std::max(localUnitDischarge,
                             macroColumnDischargeCubicMetersPerSecond * std::clamp(flowSpeed * 0.5 + foam, 0.05, 1.0));
            }
        }
    }

    // Only couple macro runoff discharge when local surface liquid is actually present at the observer (no phantom
    // river sound on dry hilltops).
    if (!foundLocalFluid && localSurfaceWaterDepthMeters > 0.02) {
        result.depthMeters = localSurfaceWaterDepthMeters;
        result.distanceMeters = 2.0;
        result.dischargeCubicMetersPerSecond = macroColumnDischargeCubicMetersPerSecond;
        result.speedMetersPerSecond = macroColumnDischargeCubicMetersPerSecond > 0.05 ? 0.65 : 0.12;
        result.waveExposureFraction = localSurfaceWaterDepthMeters > 0.4 ? 0.25 : 0.0;
    }

    return result;
}

} // namespace derivean::application::audio
