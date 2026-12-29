#pragma once

#include "archetype-fluid/constant/ArchetypeFluidRenderConstants.hpp"
#include "archetype-fluid/fn/BuildArchetypeFluidMeshTopology.hpp"
#include "surface-explorer/schema/SurfaceExplorer.hpp"
#include "terrain-archetypes/schema/ArchetypeFluidSample.hpp"
#include "terrain-archetypes/schema/WorldArchetypeContext.hpp"

#include <algorithm>
#include <cmath>
#include <glm/geometric.hpp>
#include <glm/vec3.hpp>

namespace derivean::render::archetypeFluid::detail {

inline void projectWorldDirectionToFluidChart(const glm::dvec3& worldDirection,
                                              const engine::surfaceExplorer::SurfaceExplorer& explorer,
                                              float& chartEastOut, float& chartSouthOut) noexcept {
    const double projectedEast = glm::dot(worldDirection, explorer.east);
    const double projectedSouth = glm::dot(worldDirection, explorer.south);
    const double projectedLength = std::hypot(projectedEast, projectedSouth);
    if (projectedLength > 1.0e-6) {
        chartEastOut = static_cast<float>(projectedEast / projectedLength);
        chartSouthOut = static_cast<float>(projectedSouth / projectedLength);
    }
}

// Single authoritative SampledFluidNode populator shared identically by near-field Dual Contouring fluid tiles
// (BuildArchetypeFluidTile.cpp) and CDLOD companion fluid tiles (BuildCdlodCompanionFluidTile.hpp) so every shared
// border vertex across tile representations evaluates bitwise-identical elevation, flow vector, and aeration state.
inline void populateSampledFluidNode(const engine::terrainArchetypes::WorldArchetypeContext& worldContext,
                                     const engine::terrainArchetypes::ArchetypeFluidSample& fluidSample,
                                     double sculptedTerrainElevationMeters,
                                     const engine::surfaceExplorer::SurfaceExplorer& explorer, double eastMeters,
                                     double southMeters, SampledFluidNode& nodeOut, bool& anyFluidNodeInOut,
                                     float& maximumMeltFractionInOut, float& minimumFluidIceCoverInOut) noexcept {
    nodeOut = SampledFluidNode{};
    nodeOut.eastMeters = eastMeters;
    nodeOut.southMeters = southMeters;
    const double bedElevationMeters = std::isfinite(sculptedTerrainElevationMeters)
                                          ? sculptedTerrainElevationMeters
                                          : worldContext.solidSeabedElevationMeters;
    nodeOut.terrainElevationMeters = bedElevationMeters;
    nodeOut.hasNearbyWaterSurface =
        worldContext.hasNearbyWaterSurface && std::isfinite(worldContext.waterSurfaceReferenceElevationMeters);
    nodeOut.waterSurfaceReferenceElevationMeters =
        nodeOut.hasNearbyWaterSurface ? worldContext.waterSurfaceReferenceElevationMeters : bedElevationMeters;

    const bool isOpaqueMeltFluid = fluidSample.fluidMeltFraction > archetypeFluidOpaqueMeltThreshold;
    const bool hasConsolidatedSeaIce =
        !isOpaqueMeltFluid && worldContext.hasWater &&
        fluidSample.surfaceIceCoverFraction >= archetypeFluidOpaqueConsolidatedIceThreshold;
    const double resolvedFluidElevationMeters =
        (!isOpaqueMeltFluid && worldContext.hasWater &&
         std::isfinite(worldContext.waterSurfaceReferenceElevationMeters))
            ? (hasConsolidatedSeaIce ? (worldContext.waterSurfaceReferenceElevationMeters +
                                        std::max(0.0, worldContext.seaIceFreeboardDeltaMeters))
                                     : worldContext.waterSurfaceReferenceElevationMeters)
            : fluidSample.fluidSurfaceElevationMeters;
    const double resolvedFluidDepthMeters =
        (!isOpaqueMeltFluid && worldContext.hasWater && worldContext.waterDepthMeters > 0.0)
            ? worldContext.waterDepthMeters
            : std::max(0.0, fluidSample.fluidDepthMeters);

    const bool emitFluidSurfaceNode =
        fluidSample.hasFluid && (!isOpaqueMeltFluid || resolvedFluidElevationMeters > bedElevationMeters + 0.05);
    if (emitFluidSurfaceNode) {
        anyFluidNodeInOut = true;
        nodeOut.hasFluid = true;
        nodeOut.fluidSurfaceElevationMeters = resolvedFluidElevationMeters;
        nodeOut.fluidDepthMeters = resolvedFluidDepthMeters;
        nodeOut.fluidTemperatureKelvin = fluidSample.fluidTemperatureKelvin;
        nodeOut.fluidMeltFraction = std::clamp(fluidSample.fluidMeltFraction, 0.0f, 1.0f);
        nodeOut.surfaceIceCoverFraction = std::clamp(
            std::max(fluidSample.surfaceIceCoverFraction, static_cast<float>(worldContext.surfaceIceFraction)), 0.0f,
            1.0f);
        nodeOut.flowVelocityMetersPerSecond = std::max(0.0f, fluidSample.flowVelocityMetersPerSecond);
        nodeOut.opticalAbsorptionRgb = fluidSample.opticalAbsorptionRgb;
        if (!isOpaqueMeltFluid && worldContext.hasWater) {
            nodeOut.coolingCrustSkinFraction = 0.0f;
            nodeOut.oceanSignificantWaveHeightMeters = std::max(0.0f, worldContext.oceanSignificantWaveHeightMeters);
            nodeOut.oceanPeakWavePeriodSeconds = std::max(0.0f, worldContext.oceanPeakWavePeriodSeconds);
            projectWorldDirectionToFluidChart(glm::dvec3{worldContext.oceanDominantWaveDirectionUnit.coordinateX,
                                                         worldContext.oceanDominantWaveDirectionUnit.coordinateY,
                                                         worldContext.oceanDominantWaveDirectionUnit.coordinateZ},
                                              explorer, nodeOut.dominantWaveDirectionChartEast,
                                              nodeOut.dominantWaveDirectionChartSouth);
        } else if (isOpaqueMeltFluid) {
            nodeOut.coolingCrustSkinFraction = std::clamp(fluidSample.coolingCrustSkinFraction, 0.0f, 1.0f);
            nodeOut.oceanSignificantWaveHeightMeters = 0.0f;
            nodeOut.oceanPeakWavePeriodSeconds = 0.0f;
        } else {
            // Terrestrial stepped cascade / canyon river / brook: suppress open-ocean JONSWAP swell and carry
            // authoritative aeration fraction and local downhill chart flow direction in the existing 80-byte vertex.
            nodeOut.coolingCrustSkinFraction = std::clamp(fluidSample.aerationFraction, 0.0f, 1.0f);
            nodeOut.oceanSignificantWaveHeightMeters = 0.0f;
            nodeOut.oceanPeakWavePeriodSeconds = 0.0f;
            projectWorldDirectionToFluidChart(
                glm::dvec3{fluidSample.flowDirectionWorldUnit.x, fluidSample.flowDirectionWorldUnit.y,
                           fluidSample.flowDirectionWorldUnit.z},
                explorer, nodeOut.dominantWaveDirectionChartEast, nodeOut.dominantWaveDirectionChartSouth);
        }
        maximumMeltFractionInOut = std::max(maximumMeltFractionInOut, nodeOut.fluidMeltFraction);
        minimumFluidIceCoverInOut = std::min(minimumFluidIceCoverInOut, nodeOut.surfaceIceCoverFraction);
        return;
    }

    // Dry node: preserve deterministic local reference elevation on terrestrial banks/rimstone crests so shared border
    // vertices match bit-for-bit across independent tiles without floating water aprons or vertical edge plunges.
    const float absorptionSum =
        fluidSample.opticalAbsorptionRgb.r + fluidSample.opticalAbsorptionRgb.g + fluidSample.opticalAbsorptionRgb.b;
    if (!worldContext.hasWater && !nodeOut.hasNearbyWaterSurface && absorptionSum > 1.0e-5f &&
        std::isfinite(fluidSample.fluidSurfaceElevationMeters)) {
        nodeOut.hasNearbyWaterSurface = true;
        nodeOut.waterSurfaceReferenceElevationMeters = fluidSample.fluidSurfaceElevationMeters;
        nodeOut.fluidSurfaceElevationMeters = std::min(fluidSample.fluidSurfaceElevationMeters, bedElevationMeters);
        nodeOut.fluidTemperatureKelvin = fluidSample.fluidTemperatureKelvin;
        nodeOut.opticalAbsorptionRgb = fluidSample.opticalAbsorptionRgb;
        nodeOut.flowVelocityMetersPerSecond = std::max(0.0f, fluidSample.flowVelocityMetersPerSecond);
        nodeOut.coolingCrustSkinFraction = std::clamp(fluidSample.aerationFraction, 0.0f, 1.0f);
        projectWorldDirectionToFluidChart(
            glm::dvec3{fluidSample.flowDirectionWorldUnit.x, fluidSample.flowDirectionWorldUnit.y,
                       fluidSample.flowDirectionWorldUnit.z},
            explorer, nodeOut.dominantWaveDirectionChartEast, nodeOut.dominantWaveDirectionChartSouth);
    } else {
        nodeOut.fluidSurfaceElevationMeters = bedElevationMeters;
    }
}

} // namespace derivean::render::archetypeFluid::detail
