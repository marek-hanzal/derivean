#pragma once

#include "surface-chunk-cache/fn/PlanSurfaceChunkSampling.hpp"
#include "surface-clipmap/constant/SurfaceClipmapSettings.hpp"
#include "surface-clipmap/fn/EncodeHalfFloat.hpp"
#include "surface-explorer/fn/ProjectSurfaceChart.hpp"
#include "surface-explorer/schema/SurfaceExplorer.hpp"
#include "surface-relief/fn/EvaluateCrustalStratigraphyOptical.hpp"
#include "surface-relief/fn/EvaluateSurfaceRelief.hpp"
#include "surface-relief/fn/SampleLocalSurfaceFlow.hpp"
#include "surface-relief/schema/LocalSurfaceFlowSnapshot.hpp"
#include "surface-relief/schema/SurfaceRelief.hpp"
#include "voronoi-sphere/location/fn/LocateDelaunayCell.hpp"
#include "world/fn/PhysicalCameraExposure.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <glm/vec2.hpp>
#include <glm/vec3.hpp>

namespace derivean::render::world {

[[nodiscard]] inline std::uint8_t encodeLinearAlbedoChannelByte(float linearChannel) noexcept {
    const float clamped = std::clamp(linearChannel, 0.0f, 1.0f);
    return static_cast<std::uint8_t>(std::lround(std::sqrt(clamped) * 255.0f));
}

// Samples authoritative terrain elevation, strictly matte linear diffuse albedo, and physical Planck blackbody
// emission directly from SurfaceRelief (unified L_surface crustal relief plus active LocalSurfaceFlowSnapshot).
inline void sampleSurfaceClipmapTexel(const engine::surfaceExplorer::SurfaceRelief* relief,
                                      const engine::surfaceExplorer::PlanetarySurfaceRelief* planetary,
                                      const engine::surfaceExplorer::LocalSurfaceFlowSnapshot* activeFlow,
                                      bool sampleActiveFlow, const engine::surfaceExplorer::SurfaceExplorer& explorer,
                                      double radiusMeters, glm::dvec2 chartMeters, double baseElevationMeters,
                                      std::uint32_t& hintTriangleIndex, std::uint16_t* destinationFourHalfs,
                                      std::uint8_t* destinationAlbedoFourBytes) noexcept {
    using namespace engine::surfaceExplorer;

    double elevationMeters = relief != nullptr ? surfaceVoxelColumnElevationMeters(relief->reference) : 0.0;
    float skinTemperatureKelvin = 0.0f;
    glm::vec3 matteAlbedo{0.18f, 0.17f, 0.16f};

    if (planetary != nullptr) {
        const bool hasAlbedos = planetary->cellMatteAlbedoRgb.size() == planetary->cellElevationsMeters.size();
        if (planetary->isUniformElevation && planetary->isUniformTemperature && !hasAlbedos &&
            !planetary->hasImpactCraters) {
            elevationMeters = planetary->cellElevationsMeters.front();
            skinTemperatureKelvin = readPlanetaryCellTemperatureKelvin(*planetary, 0U);
        } else {
            const glm::dvec3 direction = computeSurfaceChartDirection(explorer, chartMeters, radiusMeters);
            const bool highSpeedFlight =
                explorer.flying && std::hypot(explorer.lastObservedFlightVelocityMetersPerSecond.x,
                                              explorer.lastObservedFlightVelocityMetersPerSecond.y) > 150.0;
            const double planetDistanceFromObserverMeters =
                glm::length(projectSurfaceChart(chartMeters, radiusMeters) -
                            projectSurfaceChart(explorer.chartMeters, radiusMeters));
            const engine::regionalCrustCascade::RegionalCascadeSamplingOptions cascadeOptions{
                .anchorDistanceMeters = planetDistanceFromObserverMeters,
                .forceAuthoritativeStageB = false,
                .allowNonBlockingVisualFallback = highSpeedFlight,
                .allowStageCVisualDetail =
                    explorer.altitudeMeters < engine::regionalCrustCascade::stageCActivationMaximumAltitudeMeters,
            };
            const auto sample = samplePlanetarySurfaceWithHint(*planetary, direction, hintTriangleIndex,
                                                               &elevationMeters, &cascadeOptions);
            skinTemperatureKelvin = sample.surfaceTemperatureKelvin;
            matteAlbedo = sample.matteAlbedoRgb;
        }
    }

    if (activeFlow != nullptr) {
        skinTemperatureKelvin = evaluateAmbientQuiescentSkinTemperatureKelvin(*activeFlow, skinTemperatureKelvin);
        if (sampleActiveFlow) {
            const glm::dvec3 direction = computeSurfaceChartDirection(explorer, chartMeters, radiusMeters);
            double blendedElevationMeters = elevationMeters;
            float blendedTemperatureKelvin = skinTemperatureKelvin;
            glm::vec3 blendedAlbedo = matteAlbedo;
            if (sampleLocalSurfaceFlowOverlay(*activeFlow, direction, elevationMeters, skinTemperatureKelvin,
                                              matteAlbedo, blendedElevationMeters, blendedTemperatureKelvin,
                                              blendedAlbedo)) {
                elevationMeters = blendedElevationMeters;
                skinTemperatureKelvin = blendedTemperatureKelvin;
                matteAlbedo = blendedAlbedo;
            }
        }
    }

    glm::vec3 emissionRadiance{0.0f, 0.0f, 0.0f};
    if (skinTemperatureKelvin >= surfaceClipmapEmissionMinimumTemperatureKelvin) {
        emissionRadiance = computePhysicalBlackbodyLinearColor(static_cast<double>(skinTemperatureKelvin));
    }

    destinationFourHalfs[0] =
        encodeSinglePrecisionToHalfBits(static_cast<float>(elevationMeters - baseElevationMeters));
    destinationFourHalfs[1] = encodeSinglePrecisionToHalfBits(emissionRadiance.r);
    destinationFourHalfs[2] = encodeSinglePrecisionToHalfBits(emissionRadiance.g);
    destinationFourHalfs[3] = encodeSinglePrecisionToHalfBits(emissionRadiance.b);
    destinationAlbedoFourBytes[0] = encodeLinearAlbedoChannelByte(matteAlbedo.r);
    destinationAlbedoFourBytes[1] = encodeLinearAlbedoChannelByte(matteAlbedo.g);
    destinationAlbedoFourBytes[2] = encodeLinearAlbedoChannelByte(matteAlbedo.b);
    destinationAlbedoFourBytes[3] = 255U;
}

} // namespace derivean::render::world
