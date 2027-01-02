// Automated Seed 597 steep-relief forward/backward flight stability regression probe (Issue #867): verifies both
// clipmap ring-handoff stability (Ring 2 <-> Ring 3 exact 5 m lattice parity) and synthesized GPU adaptive quadtree
// summit height, cross-section peak/width, steep-wall geomorph factor, and split-budget stability across
// Altitude 246.4 -> 238.5 -> 232.0 -> 238.5 -> 246.4 m flight motion with progressive streaming enabled.
#pragma once

#include "SteepReliefProbeDiscoveryHelpers.hpp"
#include "SurfaceLightingFixtures.hpp"
#include "TemporalSuperResolutionTestHelpers.hpp"
#include "geography/fn/GeographicCoordinates.hpp"
#include "planet-run/schema/PlanetModel.hpp"
#include "sandbox-planet/constant/SandboxPlanetLayout.hpp"
#include "surface-destination/fn/SurfaceDestination.hpp"
#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"
#include "surface-player-collision/service/SurfacePlayerCollision.hpp"
#include "surface-relief/fn/PrepareSurfaceRelief.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <glm/geometric.hpp>
#include <limits>
#include <vector>

namespace derivean::application::test {

struct SteepReliefStabilitySummary {
    bool valid = false;
    double maximumRingTwoToThreeBoundaryDifferenceMeters = 0.0;
    double maximumNearMidSummitClipmapDriftMeters = 0.0;
    double maximumNearMidClipmapDriftMeters = 0.0;
    double maximumTriangleSummitDriftMeters = 0.0;
    double maximumCrossSectionPeakDriftMeters = 0.0;
    double maximumCrossSectionWidthDriftMeters = 0.0;
    double maximumSteepWallMorphFactor = 0.0;
    std::uint32_t maximumSaturatedSplitRejections = 0U;
    std::uint32_t maximumActiveLeafCount = 0U;
};

[[nodiscard]] inline SteepReliefStabilitySummary runSeed597SteepReliefFlightStabilityCheck(
    render::device::GraphicsDevice& graphicsDevice, std::uint32_t viewportWidthPixels,
    std::uint32_t viewportHeightPixels, bool zeroVelocityReference, const char* runLabel) {
    SteepReliefStabilitySummary summary{};
    core::WorkQueue workQueue(4U);
    engine::planetRun::Configuration configuration{};
    configuration.seed = engine::sandboxPlanet::defaultSandboxPlanetSeed;
    configuration.surfaceRefinements = engine::sandboxPlanet::defaultSandboxSurfaceRefinements;
    configuration.stepCount = engine::sandboxPlanet::defaultSandboxStepCount;
    configuration.targetStep = engine::sandboxPlanet::defaultSandboxStepCount;
    configuration.potentialTemperatureKelvin = engine::sandboxPlanet::defaultSandboxMantlePotentialTemperatureKelvin;
    configuration.initializationMode = engine::planetRun::PlanetInitializationMode::SandboxShowcase;
    auto snapshotResult = engine::planetRun::PlanetModel::initialize(configuration, 1U, {}, workQueue);
    auto relief = (snapshotResult && *snapshotResult)
                      ? engine::surfaceExplorer::prepareSurfaceRelief(**snapshotResult, nullptr, &workQueue)
                      : nullptr;
    if (!relief) {
        return summary;
    }
    const double planetRadiusMeters = (*snapshotResult)->reference.meanSurfaceRadiusMeters;
    const auto directionVector = simulation::sphere::computeDirectionFromGeographicDegrees(-40.0, -72.0);
    engine::surfaceExplorer::SurfaceExplorer explorer = engine::surfaceExplorer::placeSurfaceExplorer(glm::normalize(
        glm::dvec3{directionVector.coordinateX, directionVector.coordinateY, directionVector.coordinateZ}));
    explorer.yawRadians = 0.55;
    explorer.pitchRadians = -0.16;
    explorer.altitudeMeters = 246.4;
    engine::surfaceExplorer::settleSurfaceLanding(explorer, planetRadiusMeters, *relief);
    explorer.flying = true;
    explorer.altitudeMeters = 246.4;
    explorer.hasAbsoluteFlightElevation = false;
    engine::surfaceExplorer::SurfacePlayerCollision collision{};
    render::world::SpaceSkyTextures skyTextures;
    render::world::PlanetSurfaceRenderer renderer;
    OffscreenGpuReadbackTarget offscreenTarget;
    if (!skyTextures.initialize(graphicsDevice) || !renderer.initialize(graphicsDevice)) {
        return summary;
    }
    const render::world::SpaceSkyLayout daylightSky =
        makeDirectionalSunSkyLayout(glm::normalize(explorer.up * 0.55 + explorer.east * 0.70 + explorer.south * 0.45));
    render::world::PlanetSurfaceDrawOptions drawOptions = makeClearDaylightDrawOptions();
    drawOptions.allowProgressiveChunkStreaming = true;
    drawOptions.allowStaggeredClipmapReset = true;
    for (int warmupFrame = 0; warmupFrame < 8; ++warmupFrame) {
        const auto warmupRendered = renderTimedTemporalSurfaceFrame(
            graphicsDevice, renderer, skyTextures, offscreenTarget, explorer, planetRadiusMeters, daylightSky,
            relief.get(), drawOptions, viewportWidthPixels, viewportHeightPixels, false);
        if (!warmupRendered.succeeded) {
            return summary;
        }
    }

    const double yawRadians = engine::surfaceExplorer::surfaceChartYawRadians(explorer);
    const glm::dvec2 forwardHorizontal{std::sin(yawRadians), -std::cos(yawRadians)};
    const glm::dvec2 rightHorizontal{std::cos(yawRadians), std::sin(yawRadians)};
    const auto& initialClipmapState = renderer.sparseSignedDistanceRenderer().columnContextClipmapState();
    const auto& initialGridUniforms = renderer.sparseSignedDistanceRenderer().activeGridUniforms();
    summary.maximumRingTwoToThreeBoundaryDifferenceMeters = measureRingTwoToThreeBoundaryDifferenceMeters(
        initialClipmapState, initialGridUniforms, explorer.chartMeters, forwardHorizontal, rightHorizontal);

    std::vector<SteepReliefProbePoint> probePoints;
    std::vector<SteepReliefCrossSection> crossSections;
    discoverSteepReliefProbesAndCrossSections(initialClipmapState, initialGridUniforms, explorer.chartMeters,
                                              forwardHorizontal, rightHorizontal, probePoints, crossSections);
    const std::size_t pointCount = probePoints.size();
    const std::size_t sectionCount = crossSections.size();
    constexpr double positiveInfinity = std::numeric_limits<double>::infinity();
    std::vector<double> minimumClipmapElevation(pointCount, positiveInfinity);
    std::vector<double> maximumClipmapElevation(pointCount, -positiveInfinity);
    std::vector<double> minimumTriangleElevation(pointCount, positiveInfinity);
    std::vector<double> maximumTriangleElevation(pointCount, -positiveInfinity);
    std::vector<double> minimumSectionPeak(sectionCount, positiveInfinity);
    std::vector<double> maximumSectionPeak(sectionCount, -positiveInfinity);
    std::vector<double> minimumSectionWidth(sectionCount, positiveInfinity);
    std::vector<double> maximumSectionWidth(sectionCount, -positiveInfinity);

    const auto recordSampleAtCurrentPose = [&](int frameIndex) -> bool {
        auto frameExplorer = explorer;
        if (zeroVelocityReference) {
            frameExplorer.horizontalVelocityMetersPerSecond = {0.0, 0.0};
            frameExplorer.lastObservedFlightVelocityMetersPerSecond = {0.0, 0.0};
            frameExplorer.radialVelocityMetersPerSecond = 0.0;
        }
        if (!renderTimedTemporalSurfaceFrame(graphicsDevice, renderer, skyTextures, offscreenTarget, frameExplorer,
                                             planetRadiusMeters, daylightSky, relief.get(), drawOptions,
                                             viewportWidthPixels, viewportHeightPixels, false)
                 .succeeded) {
            return false;
        }
        if ((frameIndex % 8 != 0) && frameIndex != 45 && frameIndex != 90 && frameIndex != 100 && frameIndex != 180) {
            return true;
        }
        const auto& clipmapState = renderer.sparseSignedDistanceRenderer().columnContextClipmapState();
        const auto& gridUniforms = renderer.sparseSignedDistanceRenderer().activeGridUniforms();
        const DownloadedAdaptiveMeshCache mesh =
            downloadAllAdaptiveMeshLeaves(graphicsDevice, renderer.adaptiveTerrainRenderer());
        if (!mesh.valid) {
            return false;
        }
        summary.maximumSaturatedSplitRejections =
            std::max(summary.maximumSaturatedSplitRejections, mesh.snapshot.counters[28U]);
        summary.maximumActiveLeafCount = std::max(summary.maximumActiveLeafCount, mesh.snapshot.activeLeafCount);
        for (std::size_t index = 0U; index < pointCount; ++index) {
            const SteepReliefProbePoint& probe = probePoints[index];
            std::uint32_t unusedRing = 0U;
            const double clipmapElevation = sampleCpuClipmapBlendedElevationMeters(
                clipmapState, gridUniforms, probe.worldEastMeters, probe.worldSouthMeters, unusedRing);
            minimumClipmapElevation[index] = std::min(minimumClipmapElevation[index], clipmapElevation);
            maximumClipmapElevation[index] = std::max(maximumClipmapElevation[index], clipmapElevation);
            double triangleElevation = 0.0;
            double morphFactor = 0.0;
            if (mesh.samplePoint(probe.worldEastMeters, probe.worldSouthMeters, triangleElevation, morphFactor)) {
                minimumTriangleElevation[index] = std::min(minimumTriangleElevation[index], triangleElevation);
                maximumTriangleElevation[index] = std::max(maximumTriangleElevation[index], triangleElevation);
                if (probe.isWallEdge) {
                    summary.maximumSteepWallMorphFactor = std::max(summary.maximumSteepWallMorphFactor, morphFactor);
                }
            }
        }
        for (std::size_t sectionIndex = 0U; sectionIndex < sectionCount; ++sectionIndex) {
            const SteepReliefCrossSection& section = crossSections[sectionIndex];
            const double halfHeightThreshold = 0.5 * (section.floorElevationMeters + section.peakElevationMeters);
            double peakMeters = -positiveInfinity;
            double leftHitOffset = positiveInfinity;
            double rightHitOffset = -positiveInfinity;
            for (double offsetMeters = -36.0; offsetMeters <= 36.0; offsetMeters += 0.5) {
                const glm::dvec2 samplePosition =
                    glm::dvec2{section.centerEastMeters, section.centerSouthMeters} + rightHorizontal * offsetMeters;
                double triangleElevation = 0.0;
                double unusedMorph = 0.0;
                if (mesh.samplePoint(samplePosition.x, samplePosition.y, triangleElevation, unusedMorph)) {
                    peakMeters = std::max(peakMeters, triangleElevation);
                    if (triangleElevation >= halfHeightThreshold) {
                        leftHitOffset = std::min(leftHitOffset, offsetMeters);
                        rightHitOffset = std::max(rightHitOffset, offsetMeters);
                    }
                }
            }
            if (std::isfinite(peakMeters)) {
                minimumSectionPeak[sectionIndex] = std::min(minimumSectionPeak[sectionIndex], peakMeters);
                maximumSectionPeak[sectionIndex] = std::max(maximumSectionPeak[sectionIndex], peakMeters);
            }
            if (rightHitOffset >= leftHitOffset) {
                const double widthMeters = rightHitOffset - leftHitOffset;
                minimumSectionWidth[sectionIndex] = std::min(minimumSectionWidth[sectionIndex], widthMeters);
                maximumSectionWidth[sectionIndex] = std::max(maximumSectionWidth[sectionIndex], widthMeters);
            }
        }
        return true;
    };

    for (int frameIndex = 0; frameIndex <= 190; ++frameIndex) {
        if (frameIndex > 0) {
            engine::surfaceExplorer::SurfaceMotion motion{};
            motion.cruiseMetersPerSecond = 60.0;
            motion.forward = (frameIndex <= 45 || (frameIndex >= 56 && frameIndex <= 90))
                                 ? 1.0
                                 : ((frameIndex >= 101 && frameIndex <= 180) ? -1.0 : 0.0);
            engine::surfaceExplorer::advanceSurfaceExplorer(collision, explorer, motion, planetRadiusMeters, 9.81,
                                                            engine::surfaceExplorer::maximumSurfaceAltitudeMeters,
                                                            1.0 / 60.0, relief.get(), &workQueue);
        }
        if (!recordSampleAtCurrentPose(frameIndex)) {
            return summary;
        }
    }
    for (std::size_t index = 0U; index < pointCount; ++index) {
        const double clipmapDrift = maximumClipmapElevation[index] - minimumClipmapElevation[index];
        if (std::isfinite(clipmapDrift) && probePoints[index].initialDistanceMeters <= 540.0) {
            summary.maximumNearMidClipmapDriftMeters = std::max(summary.maximumNearMidClipmapDriftMeters, clipmapDrift);
            if (!probePoints[index].isWallEdge) {
                summary.maximumNearMidSummitClipmapDriftMeters =
                    std::max(summary.maximumNearMidSummitClipmapDriftMeters, clipmapDrift);
            }
        }
        const double triangleDrift = maximumTriangleElevation[index] - minimumTriangleElevation[index];
        if (std::isfinite(triangleDrift) && !probePoints[index].isWallEdge) {
            summary.maximumTriangleSummitDriftMeters =
                std::max(summary.maximumTriangleSummitDriftMeters, triangleDrift);
        }
    }
    for (std::size_t sectionIndex = 0U; sectionIndex < sectionCount; ++sectionIndex) {
        if (std::isfinite(maximumSectionPeak[sectionIndex]) && std::isfinite(minimumSectionPeak[sectionIndex])) {
            summary.maximumCrossSectionPeakDriftMeters =
                std::max(summary.maximumCrossSectionPeakDriftMeters,
                         maximumSectionPeak[sectionIndex] - minimumSectionPeak[sectionIndex]);
        }
        if (std::isfinite(maximumSectionWidth[sectionIndex]) && std::isfinite(minimumSectionWidth[sectionIndex])) {
            summary.maximumCrossSectionWidthDriftMeters =
                std::max(summary.maximumCrossSectionWidthDriftMeters,
                         maximumSectionWidth[sectionIndex] - minimumSectionWidth[sectionIndex]);
        }
    }
    std::printf("[steep-relief-stability:%s] %ux%u points=%zu sections=%zu | leaves=%u saturatedRejections=%u | "
                "ring2To3Diff=%.3fm nearMidSummitClipmapDrift=%.3fm nearMidClipmapDrift=%.3fm | summitDrift=%.3fm "
                "sectionPeakDrift=%.3fm sectionWidthDrift=%.2fm wallMorph=%.2f\n",
                runLabel, viewportWidthPixels, viewportHeightPixels, pointCount, sectionCount,
                summary.maximumActiveLeafCount, summary.maximumSaturatedSplitRejections,
                summary.maximumRingTwoToThreeBoundaryDifferenceMeters, summary.maximumNearMidSummitClipmapDriftMeters,
                summary.maximumNearMidClipmapDriftMeters, summary.maximumTriangleSummitDriftMeters,
                summary.maximumCrossSectionPeakDriftMeters, summary.maximumCrossSectionWidthDriftMeters,
                summary.maximumSteepWallMorphFactor);
    summary.valid = pointCount >= 16U && sectionCount >= 3U;
    offscreenTarget.release();
    renderer.release();
    skyTextures.release();
    return summary;
}

} // namespace derivean::application::test
