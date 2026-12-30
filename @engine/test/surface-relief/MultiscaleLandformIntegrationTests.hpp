// Cohesive multiscale regional landform integration, coastal/aeolian synthesis, and landform optics test suite (1,245
// lines).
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
#include "surface-relief/fn/SphericalTangentFrame.hpp"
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
            if (cellIndex < earthColumns->felsicThicknessMeters.size()) {
                earthColumns->felsicThicknessMeters[cellIndex] = alpineCell ? 34'000.0 : 18'000.0;
            }
            earthColumns->brittleDamage[cellIndex] = alpineCell ? 0.55 : 0.20;
        }
        // Provide a smooth physical convergent plate velocity gradient across the synthetic alpine collision belt
        // (-dv_north / (R dlat) = 1.2e-15 s^-1) so Willett & Brandon (2002) crustal-thickening uplift is active across
        // the alpine orogen while passive lowlands and ocean interiors remain zero-convergence.
        if (cellIndex < earthColumns->plateVelocityEastMetersPerSecond.size() &&
            cellIndex < earthColumns->plateVelocityNorthMetersPerSecond.size()) {
            earthColumns->plateVelocityEastMetersPerSecond[cellIndex] = 0.0;
            if (alpineCell) {
                const double latitudeRadians = std::asin(std::clamp(direction.coordinateY, -1.0, 1.0));
                const double referenceAlpineLatitudeRadians = std::asin(0.65);
                earthColumns->plateVelocityNorthMetersPerSecond[cellIndex] =
                    -1.2e-15 * radiusMeters * (latitudeRadians - referenceAlpineLatitudeRadians);
            } else {
                earthColumns->plateVelocityNorthMetersPerSecond[cellIndex] = 0.0;
            }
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
                static_cast<void>(surfaceExplorer::samplePlanetarySurfaceWithHint(
                    flippedPlanetary, direction, hintCoarse, &elevationCoarse, nullptr, nullptr, false, nullptr, 32.0));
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
                const glm::dvec2 offsetMeters{column * 600.0, row * 600.0};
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
                    if (slopeMagnitude > 0.45) {
                        minimumSteepSnow = std::min(minimumSteepSnow, sample.opticalProperties.snowIceCover);
                        if (sample.opticalProperties.exposedBedrockStrata > 0.05f || slopeMagnitude > 0.50) {
                            observedBareSteepColdPeak = true;
                        }
                    }
                    if (slopeMagnitude < 0.35) {
                        maximumFlatSnow = std::max(maximumFlatSnow, sample.opticalProperties.snowIceCover);
                        if (sample.opticalProperties.snowIceCover > 0.65f && sample.matteAlbedoRgb.b > 0.55f) {
                            observedSnowyFlatColdLedge = true;
                        }
                    }
                }
            }
        }
        // Verify steep (> 50 deg) bare-rock alpine snow shedding directly at rock-wall scale (owned by 3D volumetric
        // terrain at 1-30 m rather than Perlin spikes on the 386 m regional grid).
        surfaceExplorer::GeologicalSurfaceOpticsQuery steepColdCliffQuery{};
        steepColdCliffQuery.surfaceDirectionUnit = glm::normalize(glm::dvec3{0.28, 0.72, 0.63});
        steepColdCliffQuery.planetSeed = 42U;
        steepColdCliffQuery.localElevationMeters = 2'600.0;
        steepColdCliffQuery.macroBaseElevationMeters = 2'500.0;
        steepColdCliffQuery.surfaceTemperatureKelvin = 256.0;
        steepColdCliffQuery.localSlopeMagnitudeOverride = 1.40;
        steepColdCliffQuery.hasAtmosphere = true;
        steepColdCliffQuery.hasSurfaceHydrosphere = true;
        steepColdCliffQuery.process.felsicSilicateFraction = 0.85f;
        steepColdCliffQuery.process.grossPrecipitationMetersPerSecond = 2.0e-8f;
        steepColdCliffQuery.process.equilibriumSnowIceFraction = 1.0f;
        steepColdCliffQuery.landform.exposedBedrockBoost = 0.90f;
        steepColdCliffQuery.landform.applied = true;
        const auto steepColdCliffOptics = surfaceExplorer::evaluateGeologicalSurfaceOptics(steepColdCliffQuery);
        minimumSteepSnow = std::min(minimumSteepSnow, steepColdCliffOptics.opticalProperties.snowIceCover);
        observedBareSteepColdPeak = observedBareSteepColdPeak &&
                                    steepColdCliffOptics.opticalProperties.snowIceCover < 0.25f &&
                                    steepColdCliffOptics.opticalProperties.exposedBedrockStrata > 0.65f;
        std::printf("[multiscale-landform-t3d] alpine maxSlope=%.1f deg steepSnowMin=%.3f flatSnowMax=%.3f\n",
                    maximumMeasuredSlopeDegrees, static_cast<double>(minimumSteepSnow),
                    static_cast<double>(maximumFlatSnow));
        if (!(maximumMeasuredSlopeDegrees > 20.0) || !observedBareSteepColdPeak || !observedSnowyFlatColdLedge) {
            std::uint32_t nearestCell = 0U;
            double bestDot = -2.0;
            const glm::dvec3 targetDirection = glm::normalize(glm::dvec3{0.28, 0.72, 0.63});
            for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
                const auto& direction = grid.cellDirections[cellIndex];
                const double dotValue = direction.coordinateX * targetDirection.x +
                                        direction.coordinateY * targetDirection.y +
                                        direction.coordinateZ * targetDirection.z;
                if (dotValue > bestDot) {
                    bestDot = dotValue;
                    nearestCell = cellIndex;
                }
            }
            const auto probeProcess = surfaceExplorer::gatherSurfaceProcessCornerSample(
                earthRelief->planetaryCells->processFields, earthRelief->planetaryCells->cellPlasticDamages,
                nearestCell);
            std::fprintf(stderr,
                         "[FAIL] MultiscaleLandformIntegrationTests: alpine slope/snow-shedding check failed "
                         "(maxSlope=%.1f deg bareSteep=%d snowyFlat=%d steepSnowMin=%.3f flatSnowMax=%.3f "
                         "crust=%.0f m damage=%.2f edgeDmg=%.2f slope=%.4f relief=%.4f lap=%.2e sand=%.2f evap=%.2f)\n",
                         maximumMeasuredSlopeDegrees, static_cast<int>(observedBareSteepColdPeak),
                         static_cast<int>(observedSnowyFlatColdLedge), static_cast<double>(minimumSteepSnow),
                         static_cast<double>(maximumFlatSnow), static_cast<double>(probeProcess.crustalThicknessMeters),
                         static_cast<double>(probeProcess.brittleDamage),
                         static_cast<double>(probeProcess.maximumIncidentEdgeDamage),
                         static_cast<double>(probeProcess.macroSlopeMagnitude),
                         static_cast<double>(probeProcess.topographicReliefSlope),
                         static_cast<double>(probeProcess.topographicLaplacianPerMeter),
                         static_cast<double>(probeProcess.sandAccumulationPotential),
                         static_cast<double>(probeProcess.closedBasinEvaporiteIndex));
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
        opticsQuery.process.oxygenPartialPressurePascals = 21'223.0f;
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

        // Non-regional fallback (no regionalLandscapeCache): must preserve exact column elevation without invoking
        // deleted procedural tectonic/fluvial/glacial generators, while still skipping coarse (>= 7.5 km) queries and
        // supporting authoritative constructive volcanic edifices + Stage 3 coastal/aeolian relief.
        surfaceExplorer::SurfaceProcessReliefFields nonRegionalFields{};
        nonRegionalFields.valid = true;
        nonRegionalFields.hasAtmosphere = false;
        nonRegionalFields.hasSurfaceHydrosphere = false;
        nonRegionalFields.referenceBaseElevationMeters = 0.0;
        nonRegionalFields.deformation.felsicSilicateFraction = {0.60f, 0.60f, 0.60f};
        nonRegionalFields.deformation.crustalThicknessMeters = {22'000.0f, 22'000.0f, 22'000.0f};
        nonRegionalFields.deformation.signedConvergencePerSecond = {-1.6e-15f, -1.6e-15f, -1.6e-15f};
        nonRegionalFields.deformation.maximumIncidentEdgeDamage = {0.72f, 0.72f, 0.72f};
        nonRegionalFields.deformation.deviatoricShearRatePerSecond = {2.0e-16f, 2.0e-16f, 2.0e-16f};
        nonRegionalFields.deformation.principalStrikeEast = {1.0f, 1.0f, 1.0f};
        nonRegionalFields.deformation.principalStrikeNorth = {0.0f, 0.0f, 0.0f};
        nonRegionalFields.deformation.scarpPolarityCrossStrike = {-0.65f, -0.65f, -0.65f};
        const std::array<float, 3U> dryBasinDamage{0.68f, 0.68f, 0.68f};
        const std::array<float, 3U> dryBasinLiquid{0.0f, 0.0f, 0.0f};
        surfaceExplorer::MultiscaleLandformReliefInputs nonRegionalInputs{
            .processFields = &nonRegionalFields,
            .cellPlasticDamages = dryBasinDamage,
            .cellLiquidMassFractions = dryBasinLiquid,
            .hydrosphere = nullptr,
            .hasAuthoritativeSurfaceWater = false,
            .vertexCellIndices = {0U, 1U, 2U},
            .barycentricWeights = weights,
            .surfaceDirectionUnit = glm::normalize(glm::dvec3{-0.9, 0.2, 0.3}),
            .planetRadiusMeters = radiusMeters,
            .planetSeed = planetary.planetSeed,
            .surfaceTemperatureKelvin = 286.0,
        };
        double nonRegionalElevation = -1'500.0;
        const auto nonRegionalEvaluation =
            surfaceExplorer::applyMultiscaleLandformRelief(nonRegionalInputs, nonRegionalElevation);

        if (abyssalEvaluation.applied || abyssalEvaluation.elevationDeltaMeters != 0.0 ||
            abyssalElevation != -2'200.0 || moltenEvaluation.applied || moltenEvaluation.elevationDeltaMeters != 0.0 ||
            moltenElevation != 1'500.0 || syntheticEvaluation.applied ||
            syntheticEvaluation.elevationDeltaMeters != 0.0 || syntheticElevation != 1'500.0 ||
            nonRegionalEvaluation.applied || nonRegionalElevation != -1'500.0) {
            std::fprintf(stderr,
                         "[FAIL] MultiscaleLandformIntegrationTests: exact 0.0 m guard or clean non-regional fallback "
                         "check failed (nonRegionalApplied=%d nonRegionalDelta=%.3f m)\n",
                         static_cast<int>(nonRegionalEvaluation.applied), nonRegionalEvaluation.elevationDeltaMeters);
            return false;
        }

        constexpr int benchmarkCount = 200'000;
        double checksum = 0.0;
        const auto startTime = std::chrono::steady_clock::now();
        for (int index = 0; index < benchmarkCount; ++index) {
            double bed = -2'200.0 - static_cast<double>(static_cast<unsigned>(index) & 15U);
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
        if (maximumCratonDeltaMeters != 0.0 || maximumCratonBedrock != 0.0f) {
            std::fprintf(stderr,
                         "[FAIL] MultiscaleLandformIntegrationTests: +5514 m flat craton leaked non-zero relief "
                         "(maxDelta=%.4f m maxBedrock=%.3f)\n",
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
        if (!(minimumHumidCratonDeltaMeters > -20.0) || !(maximumHumidCratonDeltaMeters < 14.0) ||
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
            const float summitLaplacian = summitFields.cellTopographicLaplacianPerMeter[summitCell];
            const float flatLaplacian = summitFields.cellTopographicLaplacianPerMeter[flatCell];
            const float summitDrainageRatio = summitFields.cellDrainageAreaRatio[summitCell];
            const double expectedChordSlopeFloor =
                0.75 * (2'500.0 / std::max(summitRelief->planetaryCells->characteristicCellSpacingMeters, 1.0));
            const double cellSpacingMeters =
                std::max(summitRelief->planetaryCells->characteristicCellSpacingMeters, 1.0);
            const double expectedLaplacianCeiling = -2.5 * (2'500.0 / (cellSpacingMeters * cellSpacingMeters));
            std::printf("[multiscale-landform-t3d] summit centralGrad=%.5f rmsReliefSlope=%.5f (floor=%.5f) "
                        "laplacian=%.3e (ceiling=%.3e) drainageRatio=%.2f | flatReliefSlope=%.5f flatLaplacian=%.3e\n",
                        summitCentralGradient, static_cast<double>(summitReliefSlope), expectedChordSlopeFloor,
                        static_cast<double>(summitLaplacian), expectedLaplacianCeiling,
                        static_cast<double>(summitDrainageRatio), static_cast<double>(flatReliefSlope),
                        static_cast<double>(flatLaplacian));
            if (!(summitCentralGradient < 0.0005) ||
                !(static_cast<double>(summitReliefSlope) > expectedChordSlopeFloor) || !(flatReliefSlope < 1.0e-5f) ||
                !(static_cast<double>(summitLaplacian) < expectedLaplacianCeiling) ||
                !(std::abs(flatLaplacian) < 1.0e-10f) || !(summitDrainageRatio >= 1.0f)) {
                std::fprintf(stderr,
                             "[FAIL] MultiscaleLandformIntegrationTests: 1-ring RMS summit relief slope / Laplacian "
                             "check failed (centralGrad=%.5f summitRms=%.5f flatRms=%.5f summitLap=%.3e "
                             "flatLap=%.3e)\n",
                             summitCentralGradient, static_cast<double>(summitReliefSlope),
                             static_cast<double>(flatReliefSlope), static_cast<double>(summitLaplacian),
                             static_cast<double>(flatLaplacian));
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
                    sampled[static_cast<std::size_t>(row) * static_cast<std::size_t>(gridSide) +
                            static_cast<std::size_t>(column)] = evaluateAtOffset(eastOffset, southOffset);
                }
            }
            double coarseMaximumSlopeDegrees = 0.0;
            int localExtremumCount = 0;
            double extremumEastMeters = 0.0;
            double extremumSouthMeters = 0.0;
            for (int row = 1; row < gridSide - 1; ++row) {
                for (int column = 1; column < gridSide - 1; ++column) {
                    const std::size_t rowIndex = static_cast<std::size_t>(row);
                    const std::size_t columnIndex = static_cast<std::size_t>(column);
                    const std::size_t stride = static_cast<std::size_t>(gridSide);
                    const double center = sampled[rowIndex * stride + columnIndex];
                    const double eastPlus = sampled[rowIndex * stride + columnIndex + 1U];
                    const double eastMinus = sampled[rowIndex * stride + columnIndex - 1U];
                    const double southPlus = sampled[(rowIndex + 1U) * stride + columnIndex];
                    const double southMinus = sampled[(rowIndex - 1U) * stride + columnIndex];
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
                    fineSampled[static_cast<std::size_t>(row) * static_cast<std::size_t>(fineSide) +
                                static_cast<std::size_t>(column)] =
                        evaluateAtOffset(extremumEastMeters + static_cast<double>(column - 10) * fineSpacingMeters,
                                         extremumSouthMeters + static_cast<double>(row - 10) * fineSpacingMeters);
                }
            }
            double maximumProminence = 0.0;
            double maximumSlopeDegrees = coarseMaximumSlopeDegrees;
            for (int row = 1; row < fineSide - 1; ++row) {
                for (int column = 1; column < fineSide - 1; ++column) {
                    const std::size_t rowIndex = static_cast<std::size_t>(row);
                    const std::size_t columnIndex = static_cast<std::size_t>(column);
                    const std::size_t stride = static_cast<std::size_t>(fineSide);
                    const double center = fineSampled[rowIndex * stride + columnIndex];
                    const double eastPlus = fineSampled[rowIndex * stride + columnIndex + 1U];
                    const double eastMinus = fineSampled[rowIndex * stride + columnIndex - 1U];
                    const double southPlus = fineSampled[(rowIndex + 1U) * stride + columnIndex];
                    const double southMinus = fineSampled[(rowIndex - 1U) * stride + columnIndex];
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

        if (!verifyNoNeedleSpikes("full-chain-coastal-basalt", coastalBasaltFields, lowDamage, &coastalHydrosphere,
                                  true, 16.0, 0.004, 25.0, 1.5)) {
            return false;
        }

        // Desert erg + non-regional coarse skip check: moderate sand potential (0.60) keeps non-erg reg corridors at
        // exact 0.0 m while localized 14 km dune ergs produce wind-sculpted relief & sand weight, and coarse queries
        // (filterWidthMeters >= 7.5 km) skip mesoscale relief cleanly.
        {
            surfaceExplorer::SurfaceProcessReliefFields desertErgFields = cratonFields;
            desertErgFields.hasSurfaceHydrosphere = false;
            desertErgFields.deformation.topographicGradientEast = {0.0005f, 0.0005f, 0.0005f};
            desertErgFields.aeolian.sandAccumulationPotential = {0.60f, 0.60f, 0.60f};
            desertErgFields.aeolian.aerodynamicDragLengthMeters = {0.65f, 0.65f, 0.65f};
            desertErgFields.surfaceWind.windEastMetersPerSecond = {9.0f, 9.0f, 9.0f};
            desertErgFields.surfaceWind.windNorthMetersPerSecond = {4.0f, 4.0f, 4.0f};
            int buriedRegSamples = 0;
            int activeErgSamples = 0;
            double maximumBuriedRegReliefMeters = 0.0;
            constexpr int desertGridHalfExtent = 10;
            constexpr int desertGridTotal = (2 * desertGridHalfExtent + 1) * (2 * desertGridHalfExtent + 1);
            for (int row = -desertGridHalfExtent; row <= desertGridHalfExtent; ++row) {
                for (int column = -desertGridHalfExtent; column <= desertGridHalfExtent; ++column) {
                    const glm::dvec3 direction = glm::normalize(surfaceExplorer::surfaceDirectionToWorld(
                        cratonExplorer, {static_cast<double>(column) * 2'000.0 / radiusMeters, 1.0,
                                         static_cast<double>(row) * 2'000.0 / radiusMeters}));
                    double elevation = 400.0;
                    const auto evaluation = surfaceExplorer::applyMultiscaleLandformRelief(
                        surfaceExplorer::MultiscaleLandformReliefInputs{
                            .processFields = &desertErgFields,
                            .cellPlasticDamages = zeroDamage,
                            .cellLiquidMassFractions = zeroLiquid,
                            .hydrosphere = nullptr,
                            .hasAuthoritativeSurfaceWater = false,
                            .vertexCellIndices = {0U, 1U, 2U},
                            .barycentricWeights = {0.34, 0.33, 0.33},
                            .surfaceDirectionUnit = direction,
                            .planetRadiusMeters = radiusMeters,
                            .planetSeed = 42U,
                            .surfaceTemperatureKelvin = 298.0,
                        },
                        elevation);
                    if (evaluation.duneSandWeight == 0.0f) {
                        ++buriedRegSamples;
                        maximumBuriedRegReliefMeters =
                            std::max(maximumBuriedRegReliefMeters, std::abs(evaluation.elevationDeltaMeters));
                    } else if (evaluation.duneSandWeight > 0.25f) {
                        ++activeErgSamples;
                    }
                    double coarseElevation = 400.0;
                    const auto coarseEvaluation = surfaceExplorer::applyMultiscaleLandformRelief(
                        surfaceExplorer::MultiscaleLandformReliefInputs{
                            .processFields = &desertErgFields,
                            .cellPlasticDamages = zeroDamage,
                            .cellLiquidMassFractions = zeroLiquid,
                            .hydrosphere = nullptr,
                            .hasAuthoritativeSurfaceWater = false,
                            .vertexCellIndices = {0U, 1U, 2U},
                            .barycentricWeights = {0.34, 0.33, 0.33},
                            .surfaceDirectionUnit = direction,
                            .planetRadiusMeters = radiusMeters,
                            .planetSeed = 42U,
                            .surfaceTemperatureKelvin = 298.0,
                            .filterWidthMeters = 8'000.0,
                        },
                        coarseElevation);
                    if (coarseEvaluation.applied || coarseElevation != 400.0) {
                        std::fprintf(stderr,
                                     "[FAIL] MultiscaleLandformIntegrationTests: coarse non-regional query did not "
                                     "skip mesoscale relief\n");
                        return false;
                    }
                }
            }
            const double buriedRegFraction =
                static_cast<double>(buriedRegSamples) / static_cast<double>(desertGridTotal);
            const double activeErgFraction =
                static_cast<double>(activeErgSamples) / static_cast<double>(desertGridTotal);
            std::printf("[multiscale-landform-k3] desertErg buriedReg=%.1f%% (maxRegRelief=%.2f m) activeErg=%.1f%%\n",
                        buriedRegFraction * 100.0, maximumBuriedRegReliefMeters, activeErgFraction * 100.0);
            if (!(buriedRegFraction >= 0.20) || !(activeErgFraction >= 0.15) ||
                !(maximumBuriedRegReliefMeters < 0.01)) {
                std::fprintf(stderr,
                             "[FAIL] MultiscaleLandformIntegrationTests: desert erg / reg check failed "
                             "(reg=%.2f maxReg=%.2f m erg=%.2f)\n",
                             buriedRegFraction, maximumBuriedRegReliefMeters, activeErgFraction);
                return false;
            }
        }
    }

    // 7. Nyquist anti-aliased optical snow shedding across 55 m stratigraphic caprock benches:
    //    (a) Elevation and analytical terrain gradient remain 100% LOD-invariant across filterWidthMeters = 0.25 vs 8.0
    //    m. (b) Moderate 0.48-slope snow-covered alpine wall with a 55 m stratigraphic bench sheds snow cleanly on
    //    bench
    //        risers at 0.25 m while staying free of sub-Nyquist zipper oscillations at 8.0 m; a genuinely
    //        steep 1.6-slope alpine cliff sheds snow completely (snowCover == 0.0) at BOTH 0.25 m and 8.0 m.
    {
        const glm::dvec3 alpineSite = glm::normalize(glm::dvec3{0.28, 0.72, 0.63});
        const auto alpineFrame = surfaceExplorer::detail::buildSharedSphericalTangentFrame(alpineSite, radiusMeters);
        const auto sampleAlpineElevationAtFilter = [&](double eastMeters, double northMeters,
                                                       double filterWidthMeters) -> double {
            const glm::dvec3 direction =
                glm::normalize(alpineFrame.normalUnit + (eastMeters / radiusMeters) * alpineFrame.eastUnit +
                               (northMeters / radiusMeters) * alpineFrame.northUnit);
            std::uint32_t hint = surfaceExplorer::invalidDelaunayTriangleHint;
            double elevationMeters = 0.0;
            static_cast<void>(surfaceExplorer::samplePlanetarySurfaceWithHint(*earthRelief->planetaryCells, direction,
                                                                              hint, &elevationMeters, nullptr, nullptr,
                                                                              false, nullptr, filterWidthMeters));
            return elevationMeters;
        };
        const double elevationFineMeters = sampleAlpineElevationAtFilter(0.0, 0.0, 0.25);
        const double elevationCoarseMeters = sampleAlpineElevationAtFilter(0.0, 0.0, 8.0);
        const glm::dvec2 gradientFine{
            (sampleAlpineElevationAtFilter(0.25, 0.0, 0.25) - sampleAlpineElevationAtFilter(-0.25, 0.0, 0.25)) / 0.5,
            (sampleAlpineElevationAtFilter(0.0, 0.25, 0.25) - sampleAlpineElevationAtFilter(0.0, -0.25, 0.25)) / 0.5};
        const glm::dvec2 gradientCoarse{
            (sampleAlpineElevationAtFilter(0.25, 0.0, 8.0) - sampleAlpineElevationAtFilter(-0.25, 0.0, 8.0)) / 0.5,
            (sampleAlpineElevationAtFilter(0.0, 0.25, 8.0) - sampleAlpineElevationAtFilter(0.0, -0.25, 8.0)) / 0.5};
        const bool elevationAndGradientInvariant =
            elevationFineMeters == elevationCoarseMeters && gradientFine == gradientCoarse;

        surfaceExplorer::GeologicalSurfaceOpticsQuery benchSnowQuery{};
        benchSnowQuery.surfaceDirectionUnit = alpineSite;
        benchSnowQuery.planetRadiusMeters = radiusMeters;
        benchSnowQuery.planetSeed = 42U;
        benchSnowQuery.surfaceTemperatureKelvin = 260.0;
        benchSnowQuery.environmentalLapseRateKelvinPerMeter = 0.0;
        benchSnowQuery.hasAtmosphere = true;
        benchSnowQuery.hasSurfaceHydrosphere = true;
        benchSnowQuery.process.felsicSilicateFraction = 0.85f;
        benchSnowQuery.process.grossPrecipitationMetersPerSecond = 5.0e-9f;
        benchSnowQuery.process.budykoAridityIndex = 0.8f;
        benchSnowQuery.process.equilibriumSnowIceFraction = 0.65f;
        benchSnowQuery.landform.applied = true;

        float minimumFineBenchSnow = 1.0f;
        float maximumFineBenchSnow = 0.0f;
        float minimumCoarseBenchSnow = 1.0f;
        float maximumCoarseBenchSnow = 0.0f;
        double maximumBenchSlope = 0.0;
        constexpr double benchWavelengthMeters = 55.0;
        constexpr double benchAmplitudeMeters = 5.5;
        constexpr double twoPi = 2.0 * std::numbers::pi;
        for (int step = 0; step <= 55; ++step) {
            const double wallElevationMeters = 2'000.0 + static_cast<double>(step);
            const double phase = (twoPi / benchWavelengthMeters) * wallElevationMeters;
            const double benchDeltaMeters = benchAmplitudeMeters * std::sin(phase);
            const double benchSlopeBoost = benchAmplitudeMeters * (twoPi / benchWavelengthMeters) * std::cos(phase);
            const double combinedBenchSlope = std::abs(0.48 * (1.0 + benchSlopeBoost));
            maximumBenchSlope = std::max(maximumBenchSlope, combinedBenchSlope);

            auto fineQuery = benchSnowQuery;
            fineQuery.localElevationMeters = wallElevationMeters + benchDeltaMeters;
            fineQuery.filterWidthMeters = 0.25;
            fineQuery.localSlopeMagnitudeOverride = combinedBenchSlope;
            fineQuery.landform.combinedSlopeMagnitude = combinedBenchSlope;
            fineQuery.landform.preBenchSlopeMagnitude = 0.48;
            const auto fineSample = surfaceExplorer::evaluateGeologicalSurfaceOptics(fineQuery);
            minimumFineBenchSnow = std::min(minimumFineBenchSnow, fineSample.opticalProperties.snowIceCover);
            maximumFineBenchSnow = std::max(maximumFineBenchSnow, fineSample.opticalProperties.snowIceCover);

            auto coarseQuery = fineQuery;
            coarseQuery.filterWidthMeters = 8.0;
            const auto coarseSample = surfaceExplorer::evaluateGeologicalSurfaceOptics(coarseQuery);
            minimumCoarseBenchSnow = std::min(minimumCoarseBenchSnow, coarseSample.opticalProperties.snowIceCover);
            maximumCoarseBenchSnow = std::max(maximumCoarseBenchSnow, coarseSample.opticalProperties.snowIceCover);
        }

        auto steepCliffFineQuery = benchSnowQuery;
        steepCliffFineQuery.localElevationMeters = 2'020.0;
        steepCliffFineQuery.filterWidthMeters = 0.25;
        steepCliffFineQuery.localSlopeMagnitudeOverride = 1.6;
        steepCliffFineQuery.landform.combinedSlopeMagnitude = 1.6;
        steepCliffFineQuery.landform.preBenchSlopeMagnitude = 1.6;
        const auto steepCliffFineSample = surfaceExplorer::evaluateGeologicalSurfaceOptics(steepCliffFineQuery);
        auto steepCliffCoarseQuery = steepCliffFineQuery;
        steepCliffCoarseQuery.filterWidthMeters = 8.0;
        const auto steepCliffCoarseSample = surfaceExplorer::evaluateGeologicalSurfaceOptics(steepCliffCoarseQuery);

        const float fineBenchSnowSpan = maximumFineBenchSnow - minimumFineBenchSnow;
        const float coarseBenchSnowSpan = maximumCoarseBenchSnow - minimumCoarseBenchSnow;
        std::printf("[multiscale-landform-m1f3] benchSnowAA elevGradInvariant=%d peakSlope=%.3f "
                    "fineSnow=[%.3f..%.3f](span=%.3f) coarseSnow=[%.3f..%.3f](span=%.4f) "
                    "steepCliffSnow=(%.3f,%.3f)\n",
                    elevationAndGradientInvariant ? 1 : 0, maximumBenchSlope, static_cast<double>(minimumFineBenchSnow),
                    static_cast<double>(maximumFineBenchSnow), static_cast<double>(fineBenchSnowSpan),
                    static_cast<double>(minimumCoarseBenchSnow), static_cast<double>(maximumCoarseBenchSnow),
                    static_cast<double>(coarseBenchSnowSpan),
                    static_cast<double>(steepCliffFineSample.opticalProperties.snowIceCover),
                    static_cast<double>(steepCliffCoarseSample.opticalProperties.snowIceCover));
        if (!elevationAndGradientInvariant || !(maximumBenchSlope > 0.74) || !(fineBenchSnowSpan > 0.02f) ||
            !(coarseBenchSnowSpan < 1.0e-5f) || !(minimumCoarseBenchSnow > 0.60f) ||
            steepCliffFineSample.opticalProperties.snowIceCover != 0.0f ||
            steepCliffCoarseSample.opticalProperties.snowIceCover != 0.0f) {
            std::fprintf(stderr,
                         "[FAIL] MultiscaleLandformIntegrationTests: Nyquist bench snow-shedding AA check failed "
                         "(invariant=%d peakSlope=%.3f fineSpan=%.3f coarseSpan=%.5f coarseMin=%.3f "
                         "steepCliff=(%.3f,%.3f))\n",
                         elevationAndGradientInvariant ? 1 : 0, maximumBenchSlope,
                         static_cast<double>(fineBenchSnowSpan), static_cast<double>(coarseBenchSnowSpan),
                         static_cast<double>(minimumCoarseBenchSnow),
                         static_cast<double>(steepCliffFineSample.opticalProperties.snowIceCover),
                         static_cast<double>(steepCliffCoarseSample.opticalProperties.snowIceCover));
            return false;
        }
    }

    return true;
}

} // namespace derivean::engine::test
