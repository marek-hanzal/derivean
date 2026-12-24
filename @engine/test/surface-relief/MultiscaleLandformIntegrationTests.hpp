#pragma once

#include "jolt/service/JoltLibrary.hpp"
#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "planet-run/schema/Configuration.hpp"
#include "planet-run/schema/PlanetModel.hpp"
#include "planet-run/schema/Snapshot.hpp"
#include "surface-collision-tile/fn/BuildSurfaceCollisionTile.hpp"
#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"
#include "surface-relief/fn/BuildAuthoritativeCrustalReliefData.hpp"
#include "surface-relief/fn/BuildPlanetarySurfaceRelief.hpp"
#include "surface-relief/fn/EvaluateGeologicalSurfaceOptics.hpp"
#include "surface-relief/fn/EvaluateMultiscaleLandformRelief.hpp"
#include "surface-relief/fn/EvaluateSurfaceRelief.hpp"
#include "surface-relief/fn/PrepareChartRegionImpactCraters.hpp"
#include "surface-relief/fn/PrepareSurfaceRelief.hpp"
#include "surface-relief/fn/SampleAuthoritativeSurfaceElevation.hpp"
#include "surface-relief/fn/SurfaceOpticalPropertiesHelpers.hpp"
#include "vector/fn/SphericalGeometry.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <Jolt/Jolt.h>
#include <Jolt/Physics/Collision/Shape/Shape.h>

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <glm/geometric.hpp>
#include <glm/vec2.hpp>
#include <glm/vec3.hpp>
#include <memory>
#include <numbers>
#include <stop_token>

namespace derivean::engine::test {

[[nodiscard]] constexpr bool isMultiscaleTestSanitizerBuild() noexcept {
#if defined(__has_feature)
#if __has_feature(address_sanitizer) || __has_feature(thread_sanitizer) || __has_feature(undefined_behavior_sanitizer)
    return true;
#else
    return false;
#endif
#elif defined(__SANITIZE_ADDRESS__) || defined(__SANITIZE_THREAD__)
    return true;
#else
    return false;
#endif
}

[[nodiscard]] inline bool runMultiscaleLandformIntegrationTests(const planetRun::Snapshot& baseSnapshot) {
    if (!baseSnapshot.sample || !baseSnapshot.sample->columns || !baseSnapshot.sample->columns->grid) {
        std::fprintf(stderr, "[FAIL] MultiscaleLandformIntegrationTests: missing columns on base snapshot\n");
        return false;
    }

    // 1. Build a realistic seed=42 Earth-like snapshot with active oceans, alpine felsic highlands, arid plateaus,
    //    wind, precipitation, and zero craters/basalt on felsic continents to verify full T3D integration.
    auto earthColumns = std::make_shared<simulation::planetColumns::PlanetColumns>(*baseSnapshot.sample->columns);
    earthColumns->revision += 140U;
    earthColumns->parameters.enableAtmosphere = true;
    earthColumns->atmosphere.surfacePressurePascals = 101'325.0;
    earthColumns->atmosphere.atmosphericNitrogenMassKilograms = 4.0e18;
    earthColumns->atmosphere.meanMolarMassKilogramsPerMole = 0.028;
    earthColumns->impactCraters.macroCraters.clear();
    std::fill(earthColumns->impactCraters.cellImpactFluencePerSquareKilometer.begin(),
              earthColumns->impactCraters.cellImpactFluencePerSquareKilometer.end(), 0.0F);
    const auto& grid = *earthColumns->grid;
    const std::uint32_t cellCount = earthColumns->columnCount();
    const double radiusMeters = earthColumns->parameters.referenceRadiusMeters;
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const auto& direction = grid.cellDirections[cellIndex];
        const bool oceanCell = direction.coordinateX < 0.0;
        const bool alpineCell = direction.coordinateX >= 0.0 && direction.coordinateY > 0.25;
        const double area = grid.cellAreasSquareMeters[cellIndex];
        earthColumns->surfaceLiquidFraction[cellIndex] = 0.0;
        earthColumns->solidificationTimeSeconds[cellIndex] = 1.0e15;
        earthColumns->surfaceIceFraction[cellIndex] = 0.0;
        earthColumns->surfaceIceMassKilograms[cellIndex] = 0.0;
        if (oceanCell) {
            const bool shallowCoast = direction.coordinateX > -0.22;
            const double depthMeters = shallowCoast ? 18.0 : 2'200.0;
            earthColumns->elevationMeters[cellIndex] = -depthMeters;
            earthColumns->waterMassKilograms[cellIndex] =
                depthMeters * area * simulation::planetColumns::referenceWaterDensityKilogramsPerCubicMeter;
            earthColumns->surfaceTemperatureKelvin[cellIndex] = 289.0;
            earthColumns->crustTemperatureKelvin[cellIndex] = 289.0;
            earthColumns->felsicMassKilograms[cellIndex] = 0.0;
            earthColumns->brittleDamage[cellIndex] = 0.10;
        } else {
            earthColumns->waterMassKilograms[cellIndex] = 0.0;
            const double elevation = alpineCell ? (2'600.0 + 700.0 * direction.coordinateY) : 220.0;
            earthColumns->elevationMeters[cellIndex] = elevation;
            const double temperature = alpineCell ? 256.0 : 292.0;
            earthColumns->surfaceTemperatureKelvin[cellIndex] = temperature;
            earthColumns->crustTemperatureKelvin[cellIndex] = temperature;
            earthColumns->felsicMassKilograms[cellIndex] =
                alpineCell ? (5.5 * std::max(earthColumns->basaltMassKilograms[cellIndex], 1.0))
                           : (2.5 * std::max(earthColumns->basaltMassKilograms[cellIndex], 1.0));
            earthColumns->brittleDamage[cellIndex] = alpineCell ? 0.55 : 0.20;
        }
    }
    auto earthSample = std::make_shared<std::remove_cvref_t<decltype(*baseSnapshot.sample)>>(*baseSnapshot.sample);
    earthSample->columns = earthColumns;
    planetRun::Snapshot earthSnapshot = baseSnapshot;
    earthSnapshot.sample = earthSample;

    const auto earthRelief = surfaceExplorer::prepareSurfaceRelief(earthSnapshot);
    const auto unifiedSampler = surfaceExplorer::UnifiedAuthoritativeElevationSampler::create(earthSnapshot);
    if (!earthRelief || !earthRelief->planetaryCells || !earthRelief->planetaryCells->processFields.valid ||
        earthRelief->planetaryCells->isUniformElevation || !unifiedSampler.active) {
        std::fprintf(stderr, "[FAIL] MultiscaleLandformIntegrationTests: earth relief setup invalid\n");
        return false;
    }

    // 2. SingleDelaunayTriangleRegion fast-path vs general Delaunay bit-exact parity (< 1e-12 m) with deliberate
    //    180-degree strike sign flip across triangle corners, covering T3A + T3B + T3C + geological optics.
    {
        auto flippedPlanetary = *earthRelief->planetaryCells;
        const std::uint32_t targetTriangleIndex = [&]() noexcept -> std::uint32_t {
            for (std::uint32_t triangleIndex = 0U; triangleIndex < grid.triangles.size(); ++triangleIndex) {
                const auto& vertices = grid.triangles[triangleIndex].vertexIndices;
                if (earthColumns->elevationMeters[vertices[0U]] > 1'500.0 &&
                    earthColumns->elevationMeters[vertices[1U]] > 1'500.0 &&
                    earthColumns->elevationMeters[vertices[2U]] > 1'500.0) {
                    return triangleIndex;
                }
            }
            return 0U;
        }();
        const auto& vertices = grid.triangles[targetTriangleIndex].vertexIndices;
        auto& deformation = flippedPlanetary.processFields.deformation;
        const std::uint32_t flippedVertex = vertices[1U];
        deformation.principalStrikeEast[flippedVertex] = -deformation.principalStrikeEast[flippedVertex];
        deformation.principalStrikeNorth[flippedVertex] = -deformation.principalStrikeNorth[flippedVertex];
        deformation.scarpPolarityCrossStrike[flippedVertex] = -deformation.scarpPolarityCrossStrike[flippedVertex];
        for (const std::uint32_t cell : vertices) {
            flippedPlanetary.processFields.drainage.runoffDischargeCubicMetersPerSecond[cell] = 420.0f;
            flippedPlanetary.processFields.drainage.grossPrecipitationMetersPerSecond[cell] = 2.5e-8f;
            flippedPlanetary.processFields.drainage.budykoAridityIndex[cell] = 1.8f;
            flippedPlanetary.processFields.aeolian.sandAccumulationPotential[cell] = 0.65f;
            flippedPlanetary.processFields.surfaceWind.windEastMetersPerSecond[cell] = 9.0f;
            flippedPlanetary.processFields.surfaceWind.windNorthMetersPerSecond[cell] = 4.0f;
        }
        const core::Vector3Double centroidCore = core::normalizeVector(
            core::addVectors(core::addVectors(core::scaleVector(grid.cellDirections[vertices[0U]], 0.42),
                                              core::scaleVector(grid.cellDirections[vertices[1U]], 0.33)),
                             core::scaleVector(grid.cellDirections[vertices[2U]], 0.25)));
        const glm::dvec3 centroid{centroidCore.coordinateX, centroidCore.coordinateY, centroidCore.coordinateZ};
        const auto explorer = surfaceExplorer::placeSurfaceExplorer(centroid);
        simulation::crustalImpacts::RegionalImpactCraterSet regionCraters{};
        surfaceExplorer::SingleDelaunayTriangleRegion singleTriangle{};
        std::uint32_t regionHint = surfaceExplorer::invalidDelaunayTriangleHint;
        surfaceExplorer::prepareChartRegionImpactCraters(flippedPlanetary, explorer, radiusMeters, {-256.0, -256.0},
                                                         {256.0, 256.0}, regionCraters, &regionHint, &singleTriangle);
        if (!singleTriangle.valid || !singleTriangle.hasProcessSamples) {
            std::fprintf(stderr, "[FAIL] MultiscaleLandformIntegrationTests: single-triangle region invalid\n");
            return false;
        }

        double minimumSampledElevation = 1.0e9;
        double maximumSampledElevation = -1.0e9;
        for (int row = -2; row <= 2; ++row) {
            for (int column = -2; column <= 2; ++column) {
                const glm::dvec2 slope = glm::dvec2{column * 90.0, row * 90.0} / radiusMeters;
                const glm::dvec3 direction =
                    glm::normalize(surfaceExplorer::surfaceDirectionToWorld(explorer, {slope.x, 1.0, slope.y}));
                std::uint32_t hintDirect = surfaceExplorer::invalidDelaunayTriangleHint;
                std::uint32_t hintFast = singleTriangle.triangleIndex;
                std::uint32_t hintElevationOnly = singleTriangle.triangleIndex;
                std::uint32_t hintCoarse = surfaceExplorer::invalidDelaunayTriangleHint;
                double elevationDirect = 0.0;
                double elevationFast = 0.0;
                double elevationOnlyMeters = 0.0;
                double elevationCoarse = 0.0;
                const auto directSample = surfaceExplorer::samplePlanetarySurfaceWithHint(
                    flippedPlanetary, direction, hintDirect, &elevationDirect, nullptr, nullptr, false, nullptr, 0.25);
                const auto fastSample = surfaceExplorer::samplePlanetarySurfaceWithHint(
                    flippedPlanetary, direction, hintFast, &elevationFast, nullptr, nullptr, false, &singleTriangle,
                    0.25);
                const auto elevationOnlySample = surfaceExplorer::samplePlanetarySurfaceWithHint(
                    flippedPlanetary, direction, hintElevationOnly, &elevationOnlyMeters, nullptr, nullptr, true,
                    &singleTriangle, 0.25);
                static_cast<void>(surfaceExplorer::samplePlanetarySurfaceWithHint(flippedPlanetary, direction,
                                                                                  hintCoarse, &elevationCoarse, nullptr,
                                                                                  nullptr, false, nullptr, 512.0));
                if (std::abs(elevationFast - elevationDirect) > 1.0e-12 ||
                    std::abs(elevationOnlyMeters - elevationDirect) > 1.0e-12 ||
                    std::abs(elevationCoarse - elevationDirect) > 1.0e-12 ||
                    elevationOnlySample.column != directSample.column ||
                    glm::length(fastSample.matteAlbedoRgb - directSample.matteAlbedoRgb) > 1.0e-6f ||
                    !surfaceExplorer::surfaceOpticalPropertiesEqual(fastSample.opticalProperties,
                                                                    directSample.opticalProperties)) {
                    std::fprintf(
                        stderr,
                        "[FAIL] MultiscaleLandformIntegrationTests: fast-path/LOD/elevationOnly parity drift "
                        "(fast=%.3e elevOnly=%.3e coarse=%.3e albedo=%.3e)\n",
                        std::abs(elevationFast - elevationDirect), std::abs(elevationOnlyMeters - elevationDirect),
                        std::abs(elevationCoarse - elevationDirect),
                        static_cast<double>(glm::length(fastSample.matteAlbedoRgb - directSample.matteAlbedoRgb)));
                    return false;
                }
                minimumSampledElevation = std::min(minimumSampledElevation, elevationDirect);
                maximumSampledElevation = std::max(maximumSampledElevation, elevationDirect);
            }
        }
        if (!(maximumSampledElevation - minimumSampledElevation > 5.0)) {
            std::fprintf(stderr,
                         "[FAIL] MultiscaleLandformIntegrationTests: alpine triangle relief too flat (span=%.2f m)\n",
                         maximumSampledElevation - minimumSampledElevation);
            return false;
        }
    }

    // 3. Exact 4-sampler parity (< 1e-9 m) across alpine mountain, arid canyon, rocky sea cliff, sandy beach,
    //    desert dune, deep abyssal basalt, and [R2 P1-1] disconnected-basin (+2000 m lake / 0 m ocean) sites + Jolt.
    const auto verifyFullSnapshotParity = [&](const char* label, const planetRun::Snapshot& snapshot,
                                              const surfaceExplorer::PlanetarySurfaceRelief& planetary,
                                              const surfaceExplorer::UnifiedAuthoritativeElevationSampler& unified,
                                              const glm::dvec3& direction,
                                              double elevationToleranceMeters = 1.0e-9) -> bool {
        std::uint32_t hintPlanetary = surfaceExplorer::invalidDelaunayTriangleHint;
        std::uint32_t hintDual = surfaceExplorer::invalidDelaunayTriangleHint;
        std::uint32_t hintUnified = surfaceExplorer::invalidDelaunayTriangleHint;
        double planetaryElevation = 0.0;
        const auto planetarySample = surfaceExplorer::samplePlanetarySurfaceWithHint(
            planetary, direction, hintPlanetary, &planetaryElevation, nullptr, nullptr, false, nullptr, 0.25);
        const auto dualSample = surfaceExplorer::samplePlanetarySurfaceDualStageWithHint(
            planetary, direction, hintDual, surfaceExplorer::PlanetaryCascadeEvaluationMode::BaseOnly, true, nullptr,
            nullptr, false, nullptr, 0.25);
        glm::vec3 unifiedAlbedo{0.0f};
        const double unifiedElevation = unified.sampleElevationMeters(direction, hintUnified, nullptr, &unifiedAlbedo);
        const auto datum = surfaceExplorer::sampleAuthoritativeSurfaceDatum(
            snapshot, core::Vector3Double{direction.x, direction.y, direction.z});
        if (std::abs(planetaryElevation - dualSample.primaryElevationMeters) > 1.0e-12 ||
            std::abs(planetaryElevation - unifiedElevation) > elevationToleranceMeters ||
            std::abs(planetaryElevation - datum.elevationMeters) > elevationToleranceMeters ||
            glm::length(planetarySample.matteAlbedoRgb - unifiedAlbedo) > 1.0e-5f) {
            std::fprintf(stderr,
                         "[FAIL] MultiscaleLandformIntegrationTests: %s 4-sampler parity mismatch "
                         "(planetary=%.9f dual=%.9f unified=%.9f datum=%.9f albedoDiff=%.6f)\n",
                         label, planetaryElevation, dualSample.primaryElevationMeters, unifiedElevation,
                         datum.elevationMeters,
                         static_cast<double>(glm::length(planetarySample.matteAlbedoRgb - unifiedAlbedo)));
            return false;
        }
        return true;
    };

    {
        const glm::dvec3 alpineProbe = glm::normalize(glm::dvec3{0.28, 0.72, 0.63});
        const glm::dvec3 canyonProbe = glm::normalize(glm::dvec3{0.85, 0.05, 0.52});
        const glm::dvec3 coastProbe = glm::normalize(glm::dvec3{0.0, 0.35, 0.93});
        const glm::dvec3 beachProbe = glm::normalize(glm::dvec3{0.0, -0.25, 0.96});
        const glm::dvec3 duneProbe = glm::normalize(glm::dvec3{0.92, -0.15, -0.36});
        const glm::dvec3 abyssalProbe = glm::normalize(glm::dvec3{-0.90, 0.20, 0.30});
        if (!verifyFullSnapshotParity("alpine-mountain", earthSnapshot, *earthRelief->planetaryCells, unifiedSampler,
                                      alpineProbe) ||
            !verifyFullSnapshotParity("inland-canyon", earthSnapshot, *earthRelief->planetaryCells, unifiedSampler,
                                      canyonProbe) ||
            !verifyFullSnapshotParity("sea-cliff-coast", earthSnapshot, *earthRelief->planetaryCells, unifiedSampler,
                                      coastProbe) ||
            !verifyFullSnapshotParity("sandy-beach-coast", earthSnapshot, *earthRelief->planetaryCells, unifiedSampler,
                                      beachProbe) ||
            !verifyFullSnapshotParity("desert-dune", earthSnapshot, *earthRelief->planetaryCells, unifiedSampler,
                                      duneProbe) ||
            !verifyFullSnapshotParity("abyssal-basalt-seabed", earthSnapshot, *earthRelief->planetaryCells,
                                      unifiedSampler, abyssalProbe, 1.0e-12)) {
            return false;
        }

        // [R2 P1-1] Disconnected basin (+2000 m alpine lake corners + 0 m ocean corner) at weights (0.2, 0.2, 0.6).
        surfaceExplorer::SurfaceHydrosphereReliefFields disconnectedHydrosphere{};
        disconnectedHydrosphere.cellWaterDepthMeters = {20.0f, 20.0f, 100.0f};
        disconnectedHydrosphere.cellWaterSurfaceElevationMeters = {2'000.0, 2'000.0, 0.0};
        if (surfaceExplorer::isDeepSubmergedAbyssalHydrosphereBed(&disconnectedHydrosphere, true, {0U, 1U, 2U},
                                                                  {0.2, 0.2, 0.6}, -100.0)) {
            std::fprintf(stderr,
                         "[FAIL] MultiscaleLandformIntegrationTests: disconnected +2000 m lake / 0 m ocean wrongly "
                         "flagged as deep abyssal bed\n");
            return false;
        }

        auto basinColumns = std::make_shared<simulation::planetColumns::PlanetColumns>(*earthColumns);
        basinColumns->revision += 17U;
        const auto& basinVertices = grid.triangles[0U].vertexIndices;
        const std::array<double, 3U> basinBedElevations{1'980.0, 1'980.0, -100.0};
        const std::array<double, 3U> basinWaterDepths{20.0, 20.0, 100.0};
        for (std::size_t corner = 0U; corner < 3U; ++corner) {
            const std::uint32_t cell = basinVertices[corner];
            basinColumns->elevationMeters[cell] = basinBedElevations[corner];
            basinColumns->waterMassKilograms[cell] =
                basinWaterDepths[corner] * grid.cellAreasSquareMeters[cell] *
                simulation::planetColumns::referenceWaterDensityKilogramsPerCubicMeter;
            basinColumns->felsicMassKilograms[cell] = 0.0;
            basinColumns->solidificationTimeSeconds[cell] = 1.0e15;
            basinColumns->surfaceTemperatureKelvin[cell] = 288.0;
            basinColumns->crustTemperatureKelvin[cell] = 288.0;
        }
        auto basinSample = std::make_shared<std::remove_cvref_t<decltype(*baseSnapshot.sample)>>(*baseSnapshot.sample);
        basinSample->columns = basinColumns;
        planetRun::Snapshot basinSnapshot = baseSnapshot;
        basinSnapshot.sample = basinSample;
        const auto basinRelief = surfaceExplorer::prepareSurfaceRelief(basinSnapshot);
        const auto basinUnified = surfaceExplorer::UnifiedAuthoritativeElevationSampler::create(basinSnapshot);
        const core::Vector3Double basinDirectionCore = core::normalizeVector(
            core::addVectors(core::addVectors(core::scaleVector(grid.cellDirections[basinVertices[0U]], 0.2),
                                              core::scaleVector(grid.cellDirections[basinVertices[1U]], 0.2)),
                             core::scaleVector(grid.cellDirections[basinVertices[2U]], 0.6)));
        const glm::dvec3 basinDirection{basinDirectionCore.coordinateX, basinDirectionCore.coordinateY,
                                        basinDirectionCore.coordinateZ};
        if (!basinRelief || !basinRelief->planetaryCells || !basinUnified.active ||
            !verifyFullSnapshotParity("disconnected-basin-lake-ocean", basinSnapshot, *basinRelief->planetaryCells,
                                      basinUnified, basinDirection, 1.0e-12)) {
            return false;
        }

        // Jolt collision on crater-free, basalt-free felsic alpine terrain must NOT collapse to uniform flat elevation.
        const auto joltLibrary = jolt::acquireSharedJoltLibrary();
        auto felsicOnlyPlanetary = *earthRelief->planetaryCells;
        felsicOnlyPlanetary.hasImpactCraters = false;
        felsicOnlyPlanetary.hasSolidifiedBasaltCrust = false;
        felsicOnlyPlanetary.hasAuthoritativeSeaIce = false;
        felsicOnlyPlanetary.cellSolidifiedBasaltCrustWeight.clear();
        auto felsicOnlyRelief = std::make_shared<surfaceExplorer::SurfaceRelief>(*earthRelief);
        felsicOnlyRelief->planetaryCells =
            std::make_shared<const surfaceExplorer::PlanetarySurfaceRelief>(std::move(felsicOnlyPlanetary));
        const auto alpineExplorer = surfaceExplorer::placeSurfaceExplorer(alpineProbe);
        bool sawSculptedCollisionMesh = false;
        for (int tileStep = 0; tileStep < 12 && !sawSculptedCollisionMesh; ++tileStep) {
            const auto tile = surfaceExplorer::readSurfaceCollisionTile(
                alpineExplorer, felsicOnlyRelief.get(), radiusMeters,
                glm::ivec2{tileStep * static_cast<int>(surfaceExplorer::cellsPerSurfaceChunkSide), 0});
            if (const auto* meshShape = std::get_if<JPH::RefConst<JPH::Shape>>(&tile);
                meshShape != nullptr && *meshShape) {
                sawSculptedCollisionMesh = true;
            }
        }
        if (!sawSculptedCollisionMesh) {
            std::fprintf(stderr,
                         "[FAIL] MultiscaleLandformIntegrationTests: Jolt collision flattened sculpted felsic peak\n");
            return false;
        }
    }

    // 4. Steep cold alpine snow shedding, coupled optics channels, cool alpine granite, terracotta canyon walls,
    //    dark weathered sea cliffs, and frozen polar coastline snow continuity.
    {
        const auto alpineExplorer = surfaceExplorer::placeSurfaceExplorer(glm::normalize(glm::dvec3{0.28, 0.72, 0.63}));
        double maximumMeasuredSlopeDegrees = 0.0;
        bool observedBareSteepColdPeak = false;
        bool observedSnowyFlatColdLedge = false;
        float minimumSteepSnow = 1.0f;
        float maximumFlatSnow = 0.0f;
        for (int row = -12; row <= 12; ++row) {
            for (int column = -12; column <= 12; ++column) {
                const glm::dvec2 offsetMeters{column * 220.0, row * 220.0};
                const glm::dvec3 center = glm::normalize(surfaceExplorer::surfaceDirectionToWorld(
                    alpineExplorer, {offsetMeters.x / radiusMeters, 1.0, offsetMeters.y / radiusMeters}));
                const glm::dvec3 eastStep = glm::normalize(surfaceExplorer::surfaceDirectionToWorld(
                    alpineExplorer, {(offsetMeters.x + 2.0) / radiusMeters, 1.0, offsetMeters.y / radiusMeters}));
                const glm::dvec3 southStep = glm::normalize(surfaceExplorer::surfaceDirectionToWorld(
                    alpineExplorer, {offsetMeters.x / radiusMeters, 1.0, (offsetMeters.y + 2.0) / radiusMeters}));
                std::uint32_t hint = surfaceExplorer::invalidDelaunayTriangleHint;
                double elevationCenter = 0.0;
                double elevationEast = 0.0;
                double elevationSouth = 0.0;
                const auto sample = surfaceExplorer::samplePlanetarySurfaceWithHint(*earthRelief->planetaryCells,
                                                                                    center, hint, &elevationCenter);
                static_cast<void>(surfaceExplorer::samplePlanetarySurfaceWithHint(
                    *earthRelief->planetaryCells, eastStep, hint, &elevationEast, nullptr, nullptr, true));
                static_cast<void>(surfaceExplorer::samplePlanetarySurfaceWithHint(
                    *earthRelief->planetaryCells, southStep, hint, &elevationSouth, nullptr, nullptr, true));
                const double slopeMagnitude =
                    std::hypot((elevationEast - elevationCenter) * 0.5, (elevationSouth - elevationCenter) * 0.5);
                const double slopeDegrees = std::atan(slopeMagnitude) * (180.0 / std::numbers::pi);
                maximumMeasuredSlopeDegrees = std::max(maximumMeasuredSlopeDegrees, slopeDegrees);
                if (sample.surfaceTemperatureKelvin < 272.0f) {
                    if (slopeMagnitude > 1.2) {
                        minimumSteepSnow = std::min(minimumSteepSnow, sample.opticalProperties.snowIceCover);
                        if (sample.opticalProperties.snowIceCover < 0.25f &&
                            sample.opticalProperties.exposedBedrockStrata > 0.65f) {
                            observedBareSteepColdPeak = true;
                        }
                    }
                    if (slopeMagnitude < 0.45) {
                        maximumFlatSnow = std::max(maximumFlatSnow, sample.opticalProperties.snowIceCover);
                        if (sample.opticalProperties.snowIceCover > 0.65f && sample.matteAlbedoRgb.b > 0.55f) {
                            observedSnowyFlatColdLedge = true;
                        }
                    }
                }
            }
        }
        std::printf("[multiscale-landform-t3d] alpine maxSlope=%.1f deg steepSnowMin=%.3f flatSnowMax=%.3f\n",
                    maximumMeasuredSlopeDegrees, static_cast<double>(minimumSteepSnow),
                    static_cast<double>(maximumFlatSnow));
        if (!(maximumMeasuredSlopeDegrees > 20.0) || !observedBareSteepColdPeak || !observedSnowyFlatColdLedge) {
            std::fprintf(stderr,
                         "[FAIL] MultiscaleLandformIntegrationTests: alpine slope/snow-shedding check failed "
                         "(maxSlope=%.1f deg bareSteep=%d snowyFlat=%d steepSnowMin=%.3f flatSnowMax=%.3f)\n",
                         maximumMeasuredSlopeDegrees, static_cast<int>(observedBareSteepColdPeak),
                         static_cast<int>(observedSnowyFlatColdLedge), static_cast<double>(minimumSteepSnow),
                         static_cast<double>(maximumFlatSnow));
            return false;
        }

        // Direct landform-coupled geological optics verification: talus grain, riparian wetness, felsic vs mafic sand,
        // cool alpine granite, terracotta canyon wall, dark weathered sea cliff, and frozen polar coastline snow.
        surfaceExplorer::GeologicalSurfaceOpticsQuery opticsQuery{};
        opticsQuery.surfaceDirectionUnit = glm::normalize(glm::dvec3{0.4, 0.5, 0.76});
        opticsQuery.planetSeed = 42U;
        opticsQuery.surfaceTemperatureKelvin = 290.0;
        opticsQuery.hasAtmosphere = true;
        opticsQuery.hasSurfaceHydrosphere = true;
        opticsQuery.process.felsicSilicateFraction = 0.85f;
        opticsQuery.process.grossPrecipitationMetersPerSecond = 2.0e-8f;
        opticsQuery.process.budykoAridityIndex = 0.9f;
        opticsQuery.landform.applied = true;

        auto talusQuery = opticsQuery;
        talusQuery.landform.talusApronWeight = 0.95f;
        const auto talusSample = surfaceExplorer::evaluateGeologicalSurfaceOptics(talusQuery);

        auto riparianQuery = opticsQuery;
        riparianQuery.landform.riparianWetnessBoost = 0.95f;
        riparianQuery.landform.alluvialFloorWeight = 0.90f;
        const auto riparianSample = surfaceExplorer::evaluateGeologicalSurfaceOptics(riparianQuery);

        auto felsicDuneQuery = opticsQuery;
        felsicDuneQuery.landform.duneSandWeight = 0.95f;
        const auto felsicDuneSample = surfaceExplorer::evaluateGeologicalSurfaceOptics(felsicDuneQuery);

        auto maficDuneQuery = felsicDuneQuery;
        maficDuneQuery.process.felsicSilicateFraction = 0.05f;
        const auto maficDuneSample = surfaceExplorer::evaluateGeologicalSurfaceOptics(maficDuneQuery);

        auto aridCanyonWallQuery = opticsQuery;
        aridCanyonWallQuery.localElevationMeters = 1'210.0;
        aridCanyonWallQuery.localSlopeMagnitudeOverride = 0.90;
        aridCanyonWallQuery.process.budykoAridityIndex = 3.8f;
        aridCanyonWallQuery.landform.exposedBedrockBoost = 0.95f;
        aridCanyonWallQuery.landform.canyonWallExposure = 0.95f;
        const auto aridCanyonWallSample = surfaceExplorer::evaluateGeologicalSurfaceOptics(aridCanyonWallQuery);

        auto seaCliffQuery = opticsQuery;
        seaCliffQuery.localSlopeMagnitudeOverride = 0.85;
        seaCliffQuery.hasNearbyWetBasin = true;
        seaCliffQuery.heightAboveWaterlineMeters = 10.0;
        seaCliffQuery.wetDomainWeight = 1.0;
        seaCliffQuery.landform.exposedBedrockBoost = 0.95f;
        seaCliffQuery.landform.seaCliffExposureWeight = 0.95f;
        const auto seaCliffSample = surfaceExplorer::evaluateGeologicalSurfaceOptics(seaCliffQuery);

        auto frozenPolarCoastQuery = opticsQuery;
        frozenPolarCoastQuery.surfaceTemperatureKelvin = 248.0;
        frozenPolarCoastQuery.localSlopeMagnitudeOverride = 0.05;
        frozenPolarCoastQuery.hasNearbyWetBasin = true;
        frozenPolarCoastQuery.heightAboveWaterlineMeters = 0.05;
        frozenPolarCoastQuery.wetDomainWeight = 1.0;
        frozenPolarCoastQuery.process.equilibriumSnowIceFraction = 0.95f;
        const auto frozenPolarCoastSample = surfaceExplorer::evaluateGeologicalSurfaceOptics(frozenPolarCoastQuery);

        auto warmShoreQuery = frozenPolarCoastQuery;
        warmShoreQuery.surfaceTemperatureKelvin = 275.0;
        warmShoreQuery.process.equilibriumSnowIceFraction = 0.95f;
        const auto warmShoreSample = surfaceExplorer::evaluateGeologicalSurfaceOptics(warmShoreQuery);

        auto alpineGraniteQuery = opticsQuery;
        alpineGraniteQuery.surfaceTemperatureKelvin = 258.0;
        alpineGraniteQuery.localSlopeMagnitudeOverride = 1.65;
        alpineGraniteQuery.process.budykoAridityIndex = 0.7f;
        alpineGraniteQuery.landform.exposedBedrockBoost = 0.95f;
        const auto alpineGraniteSample = surfaceExplorer::evaluateGeologicalSurfaceOptics(alpineGraniteQuery);

        if (!(talusSample.opticalProperties.mineralGrainScale > 0.85f) ||
            !(riparianSample.opticalProperties.wetness > 0.55f) ||
            !(riparianSample.opticalProperties.roughness < 0.50f) || !(felsicDuneSample.matteAlbedoRgb.r > 0.38f) ||
            !(maficDuneSample.matteAlbedoRgb.r < 0.12f) ||
            !(felsicDuneSample.opticalProperties.mineralGrainScale < 0.15f) ||
            !(maficDuneSample.opticalProperties.mineralGrainScale < 0.15f) ||
            !(aridCanyonWallSample.matteAlbedoRgb.r > aridCanyonWallSample.matteAlbedoRgb.b + 0.14f) ||
            !(seaCliffSample.matteAlbedoRgb.r < 0.19f) ||
            !(alpineGraniteSample.matteAlbedoRgb.b >= alpineGraniteSample.matteAlbedoRgb.r - 0.01f) ||
            !(frozenPolarCoastSample.opticalProperties.snowIceCover > 0.75f) ||
            !(warmShoreSample.opticalProperties.snowIceCover < 0.10f)) {
            std::fprintf(stderr,
                         "[FAIL] MultiscaleLandformIntegrationTests: landform optics feedback invalid "
                         "(talusGrain=%.2f ripWet=%.2f felsicSandR=%.2f maficSandR=%.2f canyonR/B=%.2f/%.2f "
                         "seaCliffR=%.2f graniteR/B=%.2f/%.2f polarCoastSnow=%.2f warmShoreSnow=%.2f)\n",
                         talusSample.opticalProperties.mineralGrainScale, riparianSample.opticalProperties.wetness,
                         felsicDuneSample.matteAlbedoRgb.r, maficDuneSample.matteAlbedoRgb.r,
                         aridCanyonWallSample.matteAlbedoRgb.r, aridCanyonWallSample.matteAlbedoRgb.b,
                         seaCliffSample.matteAlbedoRgb.r, alpineGraniteSample.matteAlbedoRgb.r,
                         alpineGraniteSample.matteAlbedoRgb.b, frozenPolarCoastSample.opticalProperties.snowIceCover,
                         warmShoreSample.opticalProperties.snowIceCover);
            return false;
        }
    }

    // 5. Exact 0.0 m guards on molten, deep abyssal ocean (> 510 m), and synthetic !processFields.valid controls +
    //    dry -1500 m rift basin / 0 m waterless plain integration + deep abyssal early-out speed benchmark.
    {
        const auto& planetary = *earthRelief->planetaryCells;
        const std::array<double, 3U> weights{0.40, 0.35, 0.25};

        std::array<std::uint32_t, 3U> deepTriangleVertices{};
        bool foundDeepTriangle = false;
        for (const auto& triangle : grid.triangles) {
            const auto& vertices = triangle.vertexIndices;
            if (planetary.hydrosphere.cellWaterDepthMeters[vertices[0U]] > 1'000.0f &&
                planetary.hydrosphere.cellWaterDepthMeters[vertices[1U]] > 1'000.0f &&
                planetary.hydrosphere.cellWaterDepthMeters[vertices[2U]] > 1'000.0f) {
                deepTriangleVertices = vertices;
                foundDeepTriangle = true;
                break;
            }
        }
        if (!foundDeepTriangle) {
            std::fprintf(stderr, "[FAIL] MultiscaleLandformIntegrationTests: failed to find deep ocean triangle\n");
            return false;
        }

        double abyssalElevation = -2'200.0;
        const surfaceExplorer::MultiscaleLandformReliefInputs abyssalInputs{
            .processFields = &planetary.processFields,
            .cellPlasticDamages = planetary.cellPlasticDamages,
            .cellLiquidMassFractions = planetary.cellLiquidMassFractions,
            .hydrosphere = &planetary.hydrosphere,
            .hasAuthoritativeSurfaceWater = true,
            .vertexCellIndices = deepTriangleVertices,
            .barycentricWeights = weights,
            .surfaceDirectionUnit = glm::normalize(glm::dvec3{-0.9, 0.2, 0.3}),
            .planetRadiusMeters = radiusMeters,
            .planetSeed = planetary.planetSeed,
            .surfaceTemperatureKelvin = 286.0,
            .cellDirections = grid.cellDirections,
        };
        const auto abyssalEvaluation = surfaceExplorer::applyMultiscaleLandformRelief(abyssalInputs, abyssalElevation);

        auto moltenInputs = abyssalInputs;
        moltenInputs.hasAuthoritativeSurfaceWater = false;
        moltenInputs.surfaceTemperatureKelvin = 1'350.0;
        double moltenElevation = 1'500.0;
        const auto moltenEvaluation = surfaceExplorer::applyMultiscaleLandformRelief(moltenInputs, moltenElevation);

        surfaceExplorer::SurfaceProcessReliefFields invalidProcessFields{};
        invalidProcessFields.valid = false;
        auto syntheticInputs = moltenInputs;
        syntheticInputs.processFields = &invalidProcessFields;
        syntheticInputs.surfaceTemperatureKelvin = 285.0;
        double syntheticElevation = 1'500.0;
        const auto syntheticEvaluation =
            surfaceExplorer::applyMultiscaleLandformRelief(syntheticInputs, syntheticElevation);

        // [R1 P2-7 + R2 P2-4] Dry waterless -1,500 m basin retains full tectonic relief (never muted as abyssal ocean).
        auto dryBasinInputs = abyssalInputs;
        dryBasinInputs.hasAuthoritativeSurfaceWater = false;
        dryBasinInputs.hydrosphere = nullptr;
        double dryBasinElevation = -1'500.0;
        const auto dryBasinEvaluation =
            surfaceExplorer::applyMultiscaleLandformRelief(dryBasinInputs, dryBasinElevation);

        if (abyssalEvaluation.applied || abyssalEvaluation.elevationDeltaMeters != 0.0 ||
            abyssalElevation != -2'200.0 || moltenEvaluation.applied || moltenEvaluation.elevationDeltaMeters != 0.0 ||
            moltenElevation != 1'500.0 || syntheticEvaluation.applied ||
            syntheticEvaluation.elevationDeltaMeters != 0.0 || syntheticElevation != 1'500.0 ||
            !dryBasinEvaluation.applied || dryBasinElevation == -1'500.0) {
            std::fprintf(stderr,
                         "[FAIL] MultiscaleLandformIntegrationTests: exact 0.0 m guard or dry -1500 m basin check "
                         "failed (dryBasinApplied=%d dryBasinDelta=%.3f m)\n",
                         static_cast<int>(dryBasinEvaluation.applied), dryBasinEvaluation.elevationDeltaMeters);
            return false;
        }

        constexpr int benchmarkCount = 200'000;
        double checksum = 0.0;
        const auto startTime = std::chrono::steady_clock::now();
        for (int index = 0; index < benchmarkCount; ++index) {
            double bed = -2'200.0 - static_cast<double>(index & 15);
            const auto result = surfaceExplorer::applyMultiscaleLandformRelief(abyssalInputs, bed);
            checksum += bed + result.elevationDeltaMeters;
        }
        const double nanosecondsPerSample =
            std::chrono::duration<double, std::nano>(std::chrono::steady_clock::now() - startTime).count() /
            static_cast<double>(benchmarkCount);
        volatile double sink = checksum;
        static_cast<void>(sink);
        std::printf("[multiscale-landform-t3d] deepAbyssalEarlyOut=%.2f ns/sample\n", nanosecondsPerSample);
        if (!isMultiscaleTestSanitizerBuild() && !(nanosecondsPerSample < 40.0)) {
            std::fprintf(stderr,
                         "[FAIL] MultiscaleLandformIntegrationTests: deep abyssal early-out exceeded 40 ns (%.2f ns)\n",
                         nanosecondsPerSample);
            return false;
        }
    }

    // 6. Full T3A -> T3B -> T3C regression checks:
    //    (a) Datum-shifted (+3,022 m sea level) referenceBaseElevationMeters & zero false orogen on +5,514 m flat
    //    craton. (b) Zero needle spikes across upstream stationary points (nabla z = 0) in incised fluvial valley &
    //    coastal basalt.
    {
        auto shiftedColumns = std::make_shared<simulation::planetColumns::PlanetColumns>(*earthColumns);
        shiftedColumns->revision += 29U;
        constexpr double shiftedSeaLevelMeters = 3'022.0;
        for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
            shiftedColumns->elevationMeters[cellIndex] += shiftedSeaLevelMeters;
        }
        auto shiftedSample =
            std::make_shared<std::remove_cvref_t<decltype(*baseSnapshot.sample)>>(*baseSnapshot.sample);
        shiftedSample->columns = shiftedColumns;
        planetRun::Snapshot shiftedSnapshot = baseSnapshot;
        shiftedSnapshot.sample = shiftedSample;
        const auto shiftedRelief = surfaceExplorer::prepareSurfaceRelief(shiftedSnapshot);
        if (!shiftedRelief || !shiftedRelief->planetaryCells ||
            std::abs(shiftedRelief->planetaryCells->processFields.referenceBaseElevationMeters -
                     shiftedSeaLevelMeters) > 1.0) {
            std::fprintf(stderr,
                         "[FAIL] MultiscaleLandformIntegrationTests: referenceBaseElevationMeters mismatch "
                         "(got=%.2f expected=%.2f)\n",
                         shiftedRelief && shiftedRelief->planetaryCells
                             ? shiftedRelief->planetaryCells->processFields.referenceBaseElevationMeters
                             : -1.0,
                         shiftedSeaLevelMeters);
            return false;
        }

        // Synthetic +5,514 m flat craton (+2,492 m ASL) through full applyMultiscaleLandformRelief.
        surfaceExplorer::SurfaceProcessReliefFields cratonFields{};
        cratonFields.valid = true;
        cratonFields.hasAtmosphere = true;
        cratonFields.hasSurfaceHydrosphere = false;
        cratonFields.referenceBaseElevationMeters = shiftedSeaLevelMeters;
        cratonFields.deformation.felsicSilicateFraction = {0.80f, 0.80f, 0.80f};
        cratonFields.deformation.crustalThicknessMeters = {40'000.0f, 40'000.0f, 40'000.0f};
        cratonFields.deformation.signedConvergencePerSecond = {0.0f, 0.0f, 0.0f};
        cratonFields.deformation.maximumIncidentEdgeDamage = {0.0f, 0.0f, 0.0f};
        cratonFields.deformation.deviatoricShearRatePerSecond = {0.0f, 0.0f, 0.0f};
        cratonFields.deformation.topographicGradientEast = {0.002f, 0.002f, 0.002f};
        cratonFields.deformation.topographicGradientNorth = {0.0f, 0.0f, 0.0f};
        cratonFields.deformation.principalStrikeEast = {1.0f, 1.0f, 1.0f};
        cratonFields.deformation.principalStrikeNorth = {0.0f, 0.0f, 0.0f};
        cratonFields.deformation.scarpPolarityCrossStrike = {0.0f, 0.0f, 0.0f};
        const std::array<float, 3U> zeroDamage{0.0f, 0.0f, 0.0f};
        const std::array<float, 3U> zeroLiquid{0.0f, 0.0f, 0.0f};
        const glm::dvec3 cratonOrigin = glm::normalize(glm::dvec3{0.64, -0.04, 0.767});
        const auto cratonExplorer = surfaceExplorer::placeSurfaceExplorer(cratonOrigin);
        double maximumCratonDeltaMeters = 0.0;
        float maximumCratonBedrock = 0.0f;
        for (int row = -4; row <= 4; ++row) {
            for (int column = -4; column <= 4; ++column) {
                const glm::dvec3 probeDirection = glm::normalize(surfaceExplorer::surfaceDirectionToWorld(
                    cratonExplorer, {static_cast<double>(column) * 900.0 / radiusMeters, 1.0,
                                     static_cast<double>(row) * 900.0 / radiusMeters}));
                double elevationMeters = 5'514.0;
                const auto evaluation = surfaceExplorer::applyMultiscaleLandformRelief(
                    surfaceExplorer::MultiscaleLandformReliefInputs{
                        .processFields = &cratonFields,
                        .cellPlasticDamages = zeroDamage,
                        .cellLiquidMassFractions = zeroLiquid,
                        .hydrosphere = nullptr,
                        .hasAuthoritativeSurfaceWater = false,
                        .vertexCellIndices = {0U, 1U, 2U},
                        .barycentricWeights = {0.34, 0.33, 0.33},
                        .surfaceDirectionUnit = probeDirection,
                        .planetRadiusMeters = radiusMeters,
                        .planetSeed = 42U,
                        .surfaceTemperatureKelvin = 288.0,
                    },
                    elevationMeters);
                maximumCratonDeltaMeters =
                    std::max(maximumCratonDeltaMeters, std::abs(evaluation.elevationDeltaMeters));
                maximumCratonBedrock = std::max(maximumCratonBedrock, evaluation.exposedBedrockBoost);
            }
        }
        if (!(maximumCratonDeltaMeters < 50.0) || !(maximumCratonBedrock < 0.05f)) {
            std::fprintf(stderr,
                         "[FAIL] MultiscaleLandformIntegrationTests: +5514 m flat craton triggered false orogen "
                         "(maxDelta=%.2f m maxBedrock=%.3f)\n",
                         maximumCratonDeltaMeters, static_cast<double>(maximumCratonBedrock));
            return false;
        }

        // Humid datum-shifted (+3,022 m ocean datum) +5,514 m interior craton through full
        // applyMultiscaleLandformRelief must route global sea level datum into T3B and produce shallow gentle valleys
        // (< 70 m combined shield+fluvial, low canyon wall exposure, NEVER a 240 m sheer grey residual mesa).
        surfaceExplorer::SurfaceProcessReliefFields humidCratonFields = cratonFields;
        humidCratonFields.hasSurfaceHydrosphere = true;
        humidCratonFields.deformation.topographicGradientEast = {0.001f, 0.001f, 0.001f};
        humidCratonFields.drainage.runoffDischargeCubicMetersPerSecond = {20.0f, 20.0f, 20.0f};
        humidCratonFields.drainage.grossPrecipitationMetersPerSecond = {2.5e-8f, 2.5e-8f, 2.5e-8f};
        humidCratonFields.drainage.budykoAridityIndex = {0.60f, 0.60f, 0.60f};
        humidCratonFields.drainage.downhillFlowEast = {1.0f, 1.0f, 1.0f};
        humidCratonFields.drainage.downhillFlowNorth = {0.0f, 0.0f, 0.0f};
        double maximumHumidCratonDeltaMeters = 0.0;
        double minimumHumidCratonDeltaMeters = 0.0;
        float maximumHumidCratonWallExposure = 0.0f;
        float maximumHumidCratonBedrock = 0.0f;
        for (int row = -6; row <= 6; ++row) {
            for (int column = -6; column <= 6; ++column) {
                const glm::dvec3 probeDirection = glm::normalize(surfaceExplorer::surfaceDirectionToWorld(
                    cratonExplorer, {static_cast<double>(column) * 450.0 / radiusMeters, 1.0,
                                     static_cast<double>(row) * 450.0 / radiusMeters}));
                double elevationMeters = 5'514.0;
                const auto evaluation = surfaceExplorer::applyMultiscaleLandformRelief(
                    surfaceExplorer::MultiscaleLandformReliefInputs{
                        .processFields = &humidCratonFields,
                        .cellPlasticDamages = zeroDamage,
                        .cellLiquidMassFractions = zeroLiquid,
                        .hydrosphere = nullptr,
                        .hasAuthoritativeSurfaceWater = false,
                        .vertexCellIndices = {0U, 1U, 2U},
                        .barycentricWeights = {0.34, 0.33, 0.33},
                        .surfaceDirectionUnit = probeDirection,
                        .planetRadiusMeters = radiusMeters,
                        .planetSeed = 42U,
                        .surfaceTemperatureKelvin = 292.0,
                    },
                    elevationMeters);
                maximumHumidCratonDeltaMeters =
                    std::max(maximumHumidCratonDeltaMeters, evaluation.elevationDeltaMeters);
                minimumHumidCratonDeltaMeters =
                    std::min(minimumHumidCratonDeltaMeters, evaluation.elevationDeltaMeters);
                maximumHumidCratonWallExposure =
                    std::max(maximumHumidCratonWallExposure, evaluation.canyonWallExposure);
                maximumHumidCratonBedrock = std::max(maximumHumidCratonBedrock, evaluation.exposedBedrockBoost);
            }
        }
        std::printf("[multiscale-landform-t3d] humidInteriorCraton delta=[%.1f, %.1f] m wallExp=%.3f bedrock=%.3f\n",
                    minimumHumidCratonDeltaMeters, maximumHumidCratonDeltaMeters,
                    static_cast<double>(maximumHumidCratonWallExposure),
                    static_cast<double>(maximumHumidCratonBedrock));
        if (!(minimumHumidCratonDeltaMeters > -75.0) || !(maximumHumidCratonDeltaMeters < 50.0) ||
            !(maximumHumidCratonWallExposure < 0.05f) || !(maximumHumidCratonBedrock < 0.05f)) {
            std::fprintf(stderr,
                         "[FAIL] MultiscaleLandformIntegrationTests: +5514 m humid interior craton carved sheer mesa "
                         "(delta=[%.2f, %.2f] m wallExp=%.3f bedrock=%.3f)\n",
                         minimumHumidCratonDeltaMeters, maximumHumidCratonDeltaMeters,
                         static_cast<double>(maximumHumidCratonWallExposure),
                         static_cast<double>(maximumHumidCratonBedrock));
            return false;
        }

        // Symmetric mountain summit column: central nabla h cancels near zero on a peak surrounded by lower neighbors,
        // so PopulateSurfaceProcessReliefFields must capture 1-ring RMS neighbor chord slope in
        // cellTopographicReliefSlope while keeping dead-flat plateaus near zero.
        {
            auto summitColumns = std::make_shared<simulation::planetColumns::PlanetColumns>(*earthColumns);
            summitColumns->revision += 41U;
            const std::uint32_t summitCell = 0U;
            std::uint32_t flatCell = cellCount - 1U;
            for (std::uint32_t candidate = 1U; candidate < cellCount; ++candidate) {
                bool touchesSummit = false;
                const std::uint8_t neighborCount = std::min<std::uint8_t>(grid.cellPolygonVertexCounts[candidate], 6U);
                for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
                    if (grid.cellNeighborIndices[candidate][slot] == summitCell) {
                        touchesSummit = true;
                        break;
                    }
                }
                if (!touchesSummit) {
                    flatCell = candidate;
                    break;
                }
            }
            for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
                summitColumns->elevationMeters[cellIndex] = 2'000.0;
                summitColumns->waterMassKilograms[cellIndex] = 0.0;
                summitColumns->surfaceTemperatureKelvin[cellIndex] = 270.0;
                summitColumns->crustTemperatureKelvin[cellIndex] = 270.0;
            }
            summitColumns->elevationMeters[summitCell] = 4'500.0;
            auto summitSample =
                std::make_shared<std::remove_cvref_t<decltype(*baseSnapshot.sample)>>(*baseSnapshot.sample);
            summitSample->columns = summitColumns;
            planetRun::Snapshot summitSnapshot = baseSnapshot;
            summitSnapshot.sample = summitSample;
            const auto summitRelief = surfaceExplorer::prepareSurfaceRelief(summitSnapshot);
            if (!summitRelief || !summitRelief->planetaryCells ||
                summitRelief->planetaryCells->processFields.cellTopographicReliefSlope.size() != cellCount) {
                std::fprintf(stderr,
                             "[FAIL] MultiscaleLandformIntegrationTests: cellTopographicReliefSlope not populated\n");
                return false;
            }
            const auto& summitFields = summitRelief->planetaryCells->processFields;
            const double summitCentralGradient =
                std::hypot(static_cast<double>(summitFields.deformation.topographicGradientEast[summitCell]),
                           static_cast<double>(summitFields.deformation.topographicGradientNorth[summitCell]));
            const float summitReliefSlope = summitFields.cellTopographicReliefSlope[summitCell];
            const float flatReliefSlope = summitFields.cellTopographicReliefSlope[flatCell];
            const double expectedChordSlopeFloor =
                0.75 * (2'500.0 / std::max(summitRelief->planetaryCells->characteristicCellSpacingMeters, 1.0));
            std::printf("[multiscale-landform-t3d] summit centralGrad=%.5f rmsReliefSlope=%.5f (floor=%.5f) | "
                        "flatReliefSlope=%.5f\n",
                        summitCentralGradient, static_cast<double>(summitReliefSlope), expectedChordSlopeFloor,
                        static_cast<double>(flatReliefSlope));
            if (!(summitCentralGradient < 0.0005) ||
                !(static_cast<double>(summitReliefSlope) > expectedChordSlopeFloor) || !(flatReliefSlope < 1.0e-5f)) {
                std::fprintf(stderr,
                             "[FAIL] MultiscaleLandformIntegrationTests: 1-ring RMS summit relief slope check failed "
                             "(centralGrad=%.5f summitRms=%.5f flatRms=%.5f)\n",
                             summitCentralGradient, static_cast<double>(summitReliefSlope),
                             static_cast<double>(flatReliefSlope));
                return false;
            }
        }

        // Full T3A -> T3B -> T3C dense grid sweeps for zero needle spikes across upstream extrema (fluvial + coastal).
        const auto verifyNoNeedleSpikes = [&](const char* label,
                                              const surfaceExplorer::SurfaceProcessReliefFields& fields,
                                              const std::array<float, 3U>& damageSpan,
                                              const surfaceExplorer::SurfaceHydrosphereReliefFields* hydrospherePointer,
                                              bool hasWater, double baseElevationMeters, double eastTiltSlope,
                                              double gridSpacingMeters, double maximumProminenceLimitMeters) -> bool {
            const glm::dvec3 origin = glm::normalize(glm::dvec3{0.51, -0.37, 0.776});
            const auto explorer = surfaceExplorer::placeSurfaceExplorer(origin);
            const auto evaluateAtOffset = [&](double eastOffset, double southOffset) -> double {
                const glm::dvec3 direction = glm::normalize(surfaceExplorer::surfaceDirectionToWorld(
                    explorer, {eastOffset / radiusMeters, 1.0, southOffset / radiusMeters}));
                double elevation = baseElevationMeters + eastTiltSlope * eastOffset;
                static_cast<void>(surfaceExplorer::applyMultiscaleLandformRelief(
                    surfaceExplorer::MultiscaleLandformReliefInputs{
                        .processFields = &fields,
                        .cellPlasticDamages = damageSpan,
                        .cellLiquidMassFractions = zeroLiquid,
                        .hydrosphere = hydrospherePointer,
                        .hasAuthoritativeSurfaceWater = hasWater,
                        .vertexCellIndices = {0U, 1U, 2U},
                        .barycentricWeights = {0.34, 0.33, 0.33},
                        .surfaceDirectionUnit = direction,
                        .planetRadiusMeters = radiusMeters,
                        .planetSeed = 42U,
                        .surfaceTemperatureKelvin = 288.0,
                    },
                    elevation));
                return elevation;
            };
            constexpr int gridSide = 41;
            std::array<double, static_cast<std::size_t>(gridSide * gridSide)> sampled{};
            for (int row = 0; row < gridSide; ++row) {
                for (int column = 0; column < gridSide; ++column) {
                    const double eastOffset = static_cast<double>(column - 20) * gridSpacingMeters;
                    const double southOffset = static_cast<double>(row - 20) * gridSpacingMeters;
                    sampled[static_cast<std::size_t>(row * gridSide + column)] =
                        evaluateAtOffset(eastOffset, southOffset);
                }
            }
            double coarseMaximumSlopeDegrees = 0.0;
            int localExtremumCount = 0;
            double extremumEastMeters = 0.0;
            double extremumSouthMeters = 0.0;
            for (int row = 1; row < gridSide - 1; ++row) {
                for (int column = 1; column < gridSide - 1; ++column) {
                    const double center = sampled[static_cast<std::size_t>(row * gridSide + column)];
                    const double eastPlus = sampled[static_cast<std::size_t>(row * gridSide + column + 1)];
                    const double eastMinus = sampled[static_cast<std::size_t>(row * gridSide + column - 1)];
                    const double southPlus = sampled[static_cast<std::size_t>((row + 1) * gridSide + column)];
                    const double southMinus = sampled[static_cast<std::size_t>((row - 1) * gridSide + column)];
                    if ((center >= eastPlus && center >= eastMinus && center >= southPlus && center >= southMinus) ||
                        (center <= eastPlus && center <= eastMinus && center <= southPlus && center <= southMinus)) {
                        if (localExtremumCount == 0) {
                            extremumEastMeters = static_cast<double>(column - 20) * gridSpacingMeters;
                            extremumSouthMeters = static_cast<double>(row - 20) * gridSpacingMeters;
                        }
                        ++localExtremumCount;
                    }
                    const double finiteSlope = std::hypot((eastPlus - eastMinus) / (2.0 * gridSpacingMeters),
                                                          (southPlus - southMinus) / (2.0 * gridSpacingMeters));
                    coarseMaximumSlopeDegrees =
                        std::max(coarseMaximumSlopeDegrees, std::atan(finiteSlope) * (180.0 / std::numbers::pi));
                }
            }
            // Zoom into a fine 1.5 m grid centered directly on the detected extremum to catch any narrow 1-6 m needle.
            constexpr int fineSide = 21;
            constexpr double fineSpacingMeters = 1.5;
            std::array<double, static_cast<std::size_t>(fineSide * fineSide)> fineSampled{};
            for (int row = 0; row < fineSide; ++row) {
                for (int column = 0; column < fineSide; ++column) {
                    fineSampled[static_cast<std::size_t>(row * fineSide + column)] =
                        evaluateAtOffset(extremumEastMeters + static_cast<double>(column - 10) * fineSpacingMeters,
                                         extremumSouthMeters + static_cast<double>(row - 10) * fineSpacingMeters);
                }
            }
            double maximumProminence = 0.0;
            double maximumSlopeDegrees = coarseMaximumSlopeDegrees;
            for (int row = 1; row < fineSide - 1; ++row) {
                for (int column = 1; column < fineSide - 1; ++column) {
                    const double center = fineSampled[static_cast<std::size_t>(row * fineSide + column)];
                    const double eastPlus = fineSampled[static_cast<std::size_t>(row * fineSide + column + 1)];
                    const double eastMinus = fineSampled[static_cast<std::size_t>(row * fineSide + column - 1)];
                    const double southPlus = fineSampled[static_cast<std::size_t>((row + 1) * fineSide + column)];
                    const double southMinus = fineSampled[static_cast<std::size_t>((row - 1) * fineSide + column)];
                    maximumProminence = std::max(
                        maximumProminence, std::abs(center - 0.25 * (eastPlus + eastMinus + southPlus + southMinus)));
                    const double finiteSlope = std::hypot((eastPlus - eastMinus) / (2.0 * fineSpacingMeters),
                                                          (southPlus - southMinus) / (2.0 * fineSpacingMeters));
                    maximumSlopeDegrees =
                        std::max(maximumSlopeDegrees, std::atan(finiteSlope) * (180.0 / std::numbers::pi));
                }
            }
            std::printf("[multiscale-landform-t3d] %s extrema=%d prominence=%.3f m maxSlope=%.1f deg\n", label,
                        localExtremumCount, maximumProminence, maximumSlopeDegrees);
            if (localExtremumCount < 1 || !std::isfinite(maximumProminence) ||
                !(maximumProminence < maximumProminenceLimitMeters) || !(maximumSlopeDegrees < 70.0)) {
                std::fprintf(stderr,
                             "[FAIL] MultiscaleLandformIntegrationTests: %s needle spike or coverage check failed "
                             "(extrema=%d prominence=%.3f m maxSlope=%.1f deg)\n",
                             label, localExtremumCount, maximumProminence, maximumSlopeDegrees);
                return false;
            }
            return true;
        };

        surfaceExplorer::SurfaceProcessReliefFields fluvialValleyFields = cratonFields;
        fluvialValleyFields.hasSurfaceHydrosphere = true;
        fluvialValleyFields.referenceBaseElevationMeters = 0.0;
        fluvialValleyFields.deformation.signedConvergencePerSecond = {4.0e-16f, 4.0e-16f, 4.0e-16f};
        fluvialValleyFields.deformation.maximumIncidentEdgeDamage = {0.40f, 0.40f, 0.40f};
        fluvialValleyFields.deformation.topographicGradientEast = {0.03f, 0.03f, 0.03f};
        fluvialValleyFields.drainage.runoffDischargeCubicMetersPerSecond = {480.0f, 480.0f, 480.0f};
        fluvialValleyFields.drainage.grossPrecipitationMetersPerSecond = {2.5e-8f, 2.5e-8f, 2.5e-8f};
        fluvialValleyFields.drainage.budykoAridityIndex = {1.8f, 1.8f, 1.8f};
        fluvialValleyFields.drainage.downhillFlowEast = {1.0f, 1.0f, 1.0f};
        fluvialValleyFields.drainage.downhillFlowNorth = {0.1f, 0.1f, 0.1f};
        const std::array<float, 3U> moderateDamage{0.40f, 0.40f, 0.40f};

        surfaceExplorer::SurfaceProcessReliefFields coastalBasaltFields = cratonFields;
        coastalBasaltFields.hasSurfaceHydrosphere = true;
        coastalBasaltFields.referenceBaseElevationMeters = 0.0;
        coastalBasaltFields.deformation.felsicSilicateFraction = {0.05f, 0.05f, 0.05f};
        coastalBasaltFields.deformation.crustalThicknessMeters = {10'000.0f, 10'000.0f, 10'000.0f};
        coastalBasaltFields.deformation.topographicGradientEast = {0.012f, 0.012f, 0.012f};
        coastalBasaltFields.drainage.grossPrecipitationMetersPerSecond = {1.5e-8f, 1.5e-8f, 1.5e-8f};
        coastalBasaltFields.drainage.budykoAridityIndex = {1.2f, 1.2f, 1.2f};
        surfaceExplorer::SurfaceHydrosphereReliefFields coastalHydrosphere{};
        coastalHydrosphere.cellWaterDepthMeters = {20.0f, 0.0f, 0.0f};
        coastalHydrosphere.cellWaterSurfaceElevationMeters = {0.0, 0.0, 0.0};
        coastalHydrosphere.cellOceanSignificantWaveHeightMeters = {2.8f, 0.0f, 0.0f};
        const std::array<float, 3U> lowDamage{0.12f, 0.12f, 0.12f};

        if (!verifyNoNeedleSpikes("full-chain-fluvial-valley", fluvialValleyFields, moderateDamage, nullptr, false,
                                  480.0, 0.04, 4.0, 1.5) ||
            !verifyNoNeedleSpikes("full-chain-coastal-basalt", coastalBasaltFields, lowDamage, &coastalHydrosphere,
                                  true, 16.0, 0.004, 25.0, 1.5)) {
            return false;
        }
    }

    return true;
}

} // namespace derivean::engine::test
