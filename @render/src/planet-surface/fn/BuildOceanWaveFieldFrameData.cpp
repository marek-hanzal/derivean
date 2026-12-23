#include "planet-surface/fn/BuildOceanWaveFieldFrameData.hpp"

#include "column-hydrosphere/fn/ExportOceanWaveGpuField.hpp"
#include "surface-explorer/fn/ProjectSurfaceChart.hpp"
#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"
#include "surface-relief/fn/BuildPlanetarySurfaceRelief.hpp"
#include "surface-relief/fn/EvaluateLocalSurfaceFlowSnapshot.hpp"
#include "surface-relief/fn/EvaluateSurfaceRelief.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <glm/geometric.hpp>
#include <glm/vec3.hpp>

namespace derivean::render::world {
namespace {

using namespace engine::surfaceExplorer;

constexpr float minimumActiveSignificantWaveHeightMeters = 1.0e-4f;
constexpr float minimumActivePeakWavePeriodSeconds = 0.1f;
constexpr double offshoreProbeDepthThresholdMeters = 5.0;

[[nodiscard]] bool hasActiveOceanWaveState(const OceanAndSeaIceSurfaceDecomposition& decomposition) noexcept {
    return decomposition.hasWater &&
           decomposition.oceanSignificantWaveHeightMeters > minimumActiveSignificantWaveHeightMeters &&
           decomposition.oceanPeakWavePeriodSeconds > minimumActivePeakWavePeriodSeconds;
}

[[nodiscard]] glm::vec4 packVector3AndScalar(const core::Vector3Double& vector, double scalar) noexcept {
    return {static_cast<float>(vector.coordinateX), static_cast<float>(vector.coordinateY),
            static_cast<float>(vector.coordinateZ), static_cast<float>(scalar)};
}

[[nodiscard]] glm::dvec3 projectTangentUnitOrFallback(const glm::dvec3& vector, const glm::dvec3& normalUnit,
                                                      const glm::dvec3& fallbackUnit) noexcept {
    const glm::dvec3 tangent = vector - glm::dot(vector, normalUnit) * normalUnit;
    const double tangentLength = glm::length(tangent);
    return tangentLength > 1.0e-6 ? (tangent / tangentLength) : glm::normalize(fallbackUnit);
}

[[nodiscard]] bool probeCoastalLookDirections(const PlanetarySurfaceRelief& planetary, const SurfaceExplorer& explorer,
                                              const SurfaceExplorerView& view, const glm::dvec3& observerDirectionWorld,
                                              double safeRadiusMeters, std::uint32_t& triangleHintInOut,
                                              OceanAndSeaIceSurfaceDecomposition& selectedOceanInOut,
                                              glm::dvec3& selectedDirectionWorldInOut) noexcept {
    const glm::dvec3 forwardChart =
        projectTangentUnitOrFallback(view.look, view.radialUp, glm::cross(view.radialUp, view.right));
    const glm::dvec3 rightChart =
        projectTangentUnitOrFallback(view.right, view.radialUp, glm::cross(forwardChart, view.radialUp));
    const glm::dvec3 forwardWorld = glm::normalize(surfaceDirectionToWorld(explorer, forwardChart));
    const glm::dvec3 rightWorld = glm::normalize(surfaceDirectionToWorld(explorer, rightChart));
    const std::array<glm::dvec3, 5U> probeTangentsWorld{{
        forwardWorld,
        glm::normalize(forwardWorld + rightWorld),
        glm::normalize(forwardWorld - rightWorld),
        rightWorld,
        -rightWorld,
    }};
    constexpr std::array<double, 2U> probeDistancesMeters{{500.0, 4000.0}};

    bool foundActive = hasActiveOceanWaveState(selectedOceanInOut);
    for (const double probeDistanceMeters : probeDistancesMeters) {
        const double angularOffset = probeDistanceMeters / safeRadiusMeters;
        const double cosineOffset = std::cos(angularOffset);
        const double sineOffset = std::sin(angularOffset);
        bool foundOffshoreInRing = false;
        for (const glm::dvec3& tangentWorld : probeTangentsWorld) {
            const glm::dvec3 probeDirection =
                glm::normalize(observerDirectionWorld * cosineOffset + tangentWorld * sineOffset);
            const auto& candidate = samplePlanetarySurfaceWithHint(planetary, probeDirection, triangleHintInOut,
                                                                   nullptr, nullptr, nullptr, true)
                                        .oceanSurfaceDecomposition;
            if (!hasActiveOceanWaveState(candidate)) {
                continue;
            }
            const bool candidateOffshore = candidate.effectiveWaterDepthMeters >= offshoreProbeDepthThresholdMeters;
            const bool currentOffshore =
                foundActive && selectedOceanInOut.effectiveWaterDepthMeters >= offshoreProbeDepthThresholdMeters;
            if (!foundActive || (candidateOffshore && !currentOffshore) ||
                (candidateOffshore == currentOffshore &&
                 candidate.oceanSignificantWaveHeightMeters > selectedOceanInOut.oceanSignificantWaveHeightMeters)) {
                selectedOceanInOut = candidate;
                selectedDirectionWorldInOut = probeDirection;
                foundActive = true;
            }
            foundOffshoreInRing = foundOffshoreInRing || candidateOffshore;
        }
        if (foundOffshoreInRing) {
            break;
        }
    }
    return foundActive;
}

} // namespace

OceanWaveFieldFrameData buildOceanWaveFieldFrameData(const SurfaceExplorer& explorer, const SurfaceExplorerView& view,
                                                     double radiusMeters, const SurfaceRelief* relief,
                                                     double displayTimeSeconds) noexcept {
    OceanWaveFieldFrameData frameData{};
    if (relief == nullptr || !relief->planetaryCells || !hasValidPlanetarySurfaceRelief(*relief->planetaryCells) ||
        !relief->planetaryCells->hasAuthoritativeSurfaceWater) {
        return frameData;
    }

    const PlanetarySurfaceRelief& planetary = *relief->planetaryCells;
    const double safeRadiusMeters = std::max(radiusMeters > 0.0 ? radiusMeters : planetary.referenceRadiusMeters, 1.0);
    const glm::dvec3 chartFootprint =
        projectSurfaceChart(explorer.chartMeters, safeRadiusMeters) + glm::dvec3{0.0, safeRadiusMeters, 0.0};
    const glm::dvec3 observerDirectionWorld =
        glm::normalize(surfaceDirectionToWorld(explorer, glm::normalize(chartFootprint)));

    std::uint32_t triangleHint = invalidDelaunayTriangleHint;
    auto selectedOcean =
        samplePlanetarySurfaceWithHint(planetary, observerDirectionWorld, triangleHint, nullptr, nullptr, nullptr, true)
            .oceanSurfaceDecomposition;
    glm::dvec3 selectedDirectionWorld = observerDirectionWorld;
    bool foundOceanWaves = hasActiveOceanWaveState(selectedOcean);
    if (!foundOceanWaves || selectedOcean.effectiveWaterDepthMeters < offshoreProbeDepthThresholdMeters) {
        foundOceanWaves =
            probeCoastalLookDirections(planetary, explorer, view, observerDirectionWorld, safeRadiusMeters,
                                       triangleHint, selectedOcean, selectedDirectionWorld);
    }
    if (!foundOceanWaves) {
        return frameData;
    }

    const LocalSurfaceFlowSnapshot* activeWaterFlow =
        (relief->localFlow && hasValidLocalSurfaceFlowSnapshot(*relief->localFlow) && !relief->localFlow->ambientOnly &&
         relief->localFlow->fluidKind == SurfaceFlowFluidKind::Water)
            ? relief->localFlow.get()
            : nullptr;
    const simulation::columnHydrosphere::DispersiveOceanWaveQuery waveQuery{
        .surfaceDirectionUnit = {selectedDirectionWorld.x, selectedDirectionWorld.y, selectedDirectionWorld.z},
        .planetRadiusMeters = (activeWaterFlow != nullptr && activeWaterFlow->planetRadiusMeters > 0.0)
                                  ? activeWaterFlow->planetRadiusMeters
                                  : safeRadiusMeters,
        .surfaceGravityMetersPerSecondSquared =
            static_cast<double>(selectedOcean.oceanSurfaceGravityMetersPerSecondSquared),
        .localWaterDepthMeters = selectedOcean.effectiveWaterDepthMeters,
        .significantWaveHeightMeters = static_cast<double>(selectedOcean.oceanSignificantWaveHeightMeters),
        .peakWavePeriodSeconds = static_cast<double>(selectedOcean.oceanPeakWavePeriodSeconds),
        .dominantWaveDirectionUnit = {selectedOcean.oceanDominantWaveDirectionUnit.x,
                                      selectedOcean.oceanDominantWaveDirectionUnit.y,
                                      selectedOcean.oceanDominantWaveDirectionUnit.z},
        .elapsedSeconds = activeWaterFlow != nullptr ? activeWaterFlow->sessionElapsedSeconds : displayTimeSeconds,
        .planetSeed = (activeWaterFlow != nullptr && activeWaterFlow->worldCrustSeed != 0U)
                          ? activeWaterFlow->worldCrustSeed
                          : planetary.planetSeed,
        .filterWidthMeters = 0.25,
        .seaIceConcentrationFraction = static_cast<double>(selectedOcean.seaIceConcentrationFraction),
        .seaIceThicknessMeters = static_cast<double>(selectedOcean.seaIceThicknessMeters),
        .marginalIcePenetrationMeters = static_cast<double>(selectedOcean.marginalIcePenetrationMeters),
        .floatingFloeDiameterMeters = 0.0,
    };

    frameData.snapshot = simulation::columnHydrosphere::exportOceanWaveGpuFieldSnapshot(waveQuery);
    if (!frameData.snapshot.active) {
        return frameData;
    }

    glm::dvec3 localFlowCenterChartMeters{0.0, 0.0, 0.0};
    float fadeStartMeters = 0.0f;
    float fadeEndMeters = 0.0f;
    if (activeWaterFlow != nullptr) {
        const double centerLength = glm::length(activeWaterFlow->centerDirectionUnit);
        if (centerLength > 1.0e-9) {
            const glm::dvec3 centerWorldUnit = activeWaterFlow->centerDirectionUnit / centerLength;
            const glm::dvec3 deltaWorldMeters = (centerWorldUnit - explorer.up) * safeRadiusMeters;
            localFlowCenterChartMeters = {
                glm::dot(deltaWorldMeters, explorer.east),
                glm::dot(deltaWorldMeters, explorer.up),
                glm::dot(deltaWorldMeters, explorer.south),
            };
        }
        fadeEndMeters = static_cast<float>(std::max(0.0, activeWaterFlow->halfExtentMeters));
        fadeStartMeters = static_cast<float>(
            std::max(0.0, activeWaterFlow->halfExtentMeters - activeWaterFlow->edgeBlendMarginMeters));
    }

    const auto& snapshot = frameData.snapshot;
    const glm::dvec3 faceNormalWorld{snapshot.faceNormalWorldUnit.coordinateX, snapshot.faceNormalWorldUnit.coordinateY,
                                     snapshot.faceNormalWorldUnit.coordinateZ};
    const glm::dvec3 faceHorizontalWorld{snapshot.faceHorizontalTangentWorldUnit.coordinateX,
                                         snapshot.faceHorizontalTangentWorldUnit.coordinateY,
                                         snapshot.faceHorizontalTangentWorldUnit.coordinateZ};
    const glm::dvec3 faceVerticalWorld{snapshot.faceVerticalTangentWorldUnit.coordinateX,
                                       snapshot.faceVerticalTangentWorldUnit.coordinateY,
                                       snapshot.faceVerticalTangentWorldUnit.coordinateZ};
    const double originDenominator = std::max(1.0 + glm::dot(explorer.up, faceNormalWorld), 0.25);
    const double originHorizontalMeters =
        snapshot.stereographicScaledRadiusMeters * (glm::dot(explorer.up, faceHorizontalWorld) / originDenominator);
    const double originVerticalMeters =
        snapshot.stereographicScaledRadiusMeters * (glm::dot(explorer.up, faceVerticalWorld) / originDenominator);
    const auto wrapPhaseCycle = [](double coordinateMeters, double patchLengthMeters) noexcept -> float {
        const double normalized = coordinateMeters / std::max(patchLengthMeters, 1.0);
        const double wrapped = normalized - std::floor(normalized);
        return static_cast<float>(wrapped >= 1.0 ? 0.0 : wrapped);
    };

    frameData.uniforms = OceanWaveFieldUniforms{
        .faceNormalWorldAndScaledRadiusMeters =
            packVector3AndScalar(snapshot.faceNormalWorldUnit, snapshot.stereographicScaledRadiusMeters),
        .faceHorizontalWorldAndSwellAmplitudeMeters =
            packVector3AndScalar(snapshot.faceHorizontalTangentWorldUnit, snapshot.swellRootVarianceMeters),
        .faceVerticalWorldAndChopAmplitudeMeters =
            packVector3AndScalar(snapshot.faceVerticalTangentWorldUnit, snapshot.chopRootVarianceMeters),
        .localFlowCenterChartAndFadeStartMeters = {glm::vec3(localFlowCenterChartMeters), fadeStartMeters},
        .dominantWindWorldAndFadeEndMeters =
            packVector3AndScalar(snapshot.dominantWindDirectionWorldUnit, fadeEndMeters),
        .stokesSteepnessCapillaryAndSlopeVariances = {static_cast<float>(snapshot.boundedStokesSteepnessCoefficient),
                                                      static_cast<float>(snapshot.capillaryRippleSlopeScale),
                                                      static_cast<float>(snapshot.swellSlopeVariance),
                                                      static_cast<float>(snapshot.chopSlopeVariance)},
        .elapsedSecondsWaveHeightIceDampingAndActive = {static_cast<float>(snapshot.elapsedSeconds),
                                                        static_cast<float>(snapshot.significantWaveHeightMeters),
                                                        static_cast<float>(snapshot.seaIceWaveDampingFactor), 1.0f},
        .chartOriginTilePhaseCoordinates = {wrapPhaseCycle(originHorizontalMeters, snapshot.swellPatchLengthMeters),
                                            wrapPhaseCycle(originVerticalMeters, snapshot.swellPatchLengthMeters),
                                            wrapPhaseCycle(originHorizontalMeters, snapshot.chopPatchLengthMeters),
                                            wrapPhaseCycle(originVerticalMeters, snapshot.chopPatchLengthMeters)},
    };
    return frameData;
}

} // namespace derivean::render::world
