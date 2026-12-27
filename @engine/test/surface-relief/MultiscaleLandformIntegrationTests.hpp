// Cohesive multiscale landform integration, glacial/fluvial/coastal/aeolian synthesis, and landform optics test suite
// (2,303 lines).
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
#include "surface-relief/fn/EvaluateFluvialCanyonAndTalusRelief.hpp"
#include "surface-relief/fn/EvaluateGeologicalSurfaceOptics.hpp"
#include "surface-relief/fn/EvaluateMultiscaleLandformRelief.hpp"
#include "surface-relief/fn/EvaluateSurfaceRelief.hpp"
#include "surface-relief/fn/EvaluateTectonicMountainRelief.hpp"
#include "surface-relief/fn/InternalFluvialValleyProfile.hpp"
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

        // [R1 P2-7 + R2 P2-4] Dry waterless -1,500 m rift basin retains full tectonic relief (never muted as abyssal
        // ocean).
        surfaceExplorer::SurfaceProcessReliefFields dryBasinFields{};
        dryBasinFields.valid = true;
        dryBasinFields.hasAtmosphere = false;
        dryBasinFields.hasSurfaceHydrosphere = false;
        dryBasinFields.referenceBaseElevationMeters = 0.0;
        dryBasinFields.deformation.felsicSilicateFraction = {0.60f, 0.60f, 0.60f};
        dryBasinFields.deformation.crustalThicknessMeters = {22'000.0f, 22'000.0f, 22'000.0f};
        dryBasinFields.deformation.signedConvergencePerSecond = {-1.6e-15f, -1.6e-15f, -1.6e-15f};
        dryBasinFields.deformation.maximumIncidentEdgeDamage = {0.72f, 0.72f, 0.72f};
        dryBasinFields.deformation.deviatoricShearRatePerSecond = {2.0e-16f, 2.0e-16f, 2.0e-16f};
        dryBasinFields.deformation.principalStrikeEast = {1.0f, 1.0f, 1.0f};
        dryBasinFields.deformation.principalStrikeNorth = {0.0f, 0.0f, 0.0f};
        dryBasinFields.deformation.scarpPolarityCrossStrike = {-0.65f, -0.65f, -0.65f};
        const std::array<float, 3U> dryBasinDamage{0.68f, 0.68f, 0.68f};
        const std::array<float, 3U> dryBasinLiquid{0.0f, 0.0f, 0.0f};
        surfaceExplorer::MultiscaleLandformReliefInputs dryBasinInputs{
            .processFields = &dryBasinFields,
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

        // 7. Krok 3 end-to-end 4-regime landform differentiation check through full applyMultiscaleLandformRelief:
        //    (a) flat interior plain (Alt 465.5 m), (b) alpine massif + intermontane basin with humid valley-floor
        //    aggradation, (c) arid terraced canyon + intact flat mesa rim, (d) evaporite playa & desert dune erg.
        {
            const auto measureRegimeGrid =
                [&](const surfaceExplorer::SurfaceProcessReliefFields& fields, double baseElevationMeters,
                    double spacingMeters, int halfExtent, double& minimumDeltaOut, double& maximumDeltaOut,
                    double& standardDeviationOut, double& calmFractionOut, double& steepFractionOut) {
                    double sum = 0.0;
                    double sumSquared = 0.0;
                    minimumDeltaOut = 1.0e9;
                    maximumDeltaOut = -1.0e9;
                    int calmCount = 0;
                    int steepCount = 0;
                    const int count = (2 * halfExtent + 1) * (2 * halfExtent + 1);
                    for (int row = -halfExtent; row <= halfExtent; ++row) {
                        for (int column = -halfExtent; column <= halfExtent; ++column) {
                            const glm::dvec3 direction = glm::normalize(surfaceExplorer::surfaceDirectionToWorld(
                                cratonExplorer, {static_cast<double>(column) * spacingMeters / radiusMeters, 1.0,
                                                 static_cast<double>(row) * spacingMeters / radiusMeters}));
                            double elevation = baseElevationMeters;
                            const auto evaluation = surfaceExplorer::applyMultiscaleLandformRelief(
                                surfaceExplorer::MultiscaleLandformReliefInputs{
                                    .processFields = &fields,
                                    .cellPlasticDamages = zeroDamage,
                                    .cellLiquidMassFractions = zeroLiquid,
                                    .hydrosphere = nullptr,
                                    .hasAuthoritativeSurfaceWater = false,
                                    .vertexCellIndices = {0U, 1U, 2U},
                                    .barycentricWeights = {0.34, 0.33, 0.33},
                                    .surfaceDirectionUnit = direction,
                                    .planetRadiusMeters = radiusMeters,
                                    .planetSeed = 42U,
                                    .surfaceTemperatureKelvin = 288.0,
                                },
                                elevation);
                            sum += evaluation.elevationDeltaMeters;
                            sumSquared += evaluation.elevationDeltaMeters * evaluation.elevationDeltaMeters;
                            minimumDeltaOut = std::min(minimumDeltaOut, evaluation.elevationDeltaMeters);
                            maximumDeltaOut = std::max(maximumDeltaOut, evaluation.elevationDeltaMeters);
                            const double slopeDegrees =
                                std::atan(evaluation.combinedSlopeMagnitude) * (180.0 / std::numbers::pi);
                            if (slopeDegrees < 5.0) {
                                ++calmCount;
                            }
                            if (slopeDegrees > 30.0) {
                                ++steepCount;
                            }
                        }
                    }
                    const double mean = sum / static_cast<double>(count);
                    standardDeviationOut =
                        std::sqrt(std::max(0.0, (sumSquared / static_cast<double>(count)) - mean * mean));
                    calmFractionOut = static_cast<double>(calmCount) / static_cast<double>(count);
                    steepFractionOut = static_cast<double>(steepCount) / static_cast<double>(count);
                };

            surfaceExplorer::SurfaceProcessReliefFields flatPlainFields = cratonFields;
            flatPlainFields.hasSurfaceHydrosphere = true;
            flatPlainFields.referenceBaseElevationMeters = 0.0;
            flatPlainFields.deformation.crustalThicknessMeters = {32'000.0f, 32'000.0f, 32'000.0f};
            flatPlainFields.deformation.topographicGradientEast = {0.0025f, 0.0025f, 0.0025f};
            flatPlainFields.drainage.grossPrecipitationMetersPerSecond = {2.0e-8f, 2.0e-8f, 2.0e-8f};
            flatPlainFields.drainage.runoffDischargeCubicMetersPerSecond = {15.0f, 15.0f, 15.0f};
            flatPlainFields.drainage.budykoAridityIndex = {0.75f, 0.75f, 0.75f};
            flatPlainFields.cellDrainageAreaRatio = {1.0f, 1.0f, 1.0f};

            surfaceExplorer::SurfaceProcessReliefFields massifFields = cratonFields;
            massifFields.hasSurfaceHydrosphere = true;
            massifFields.referenceBaseElevationMeters = 0.0;
            massifFields.deformation.signedConvergencePerSecond = {8.0e-16f, 8.0e-16f, 8.0e-16f};
            massifFields.deformation.topographicGradientEast = {0.015f, 0.015f, 0.015f};
            massifFields.cellTopographicLaplacianPerMeter = {-2.5e-8f, -2.5e-8f, -2.5e-8f};
            massifFields.drainage.grossPrecipitationMetersPerSecond = {3.0e-8f, 3.0e-8f, 3.0e-8f};
            massifFields.drainage.runoffDischargeCubicMetersPerSecond = {180.0f, 180.0f, 180.0f};
            massifFields.drainage.budykoAridityIndex = {1.15f, 1.15f, 1.15f};
            massifFields.drainage.equilibriumGlacierFraction = {0.45f, 0.45f, 0.45f};
            massifFields.drainage.downhillFlowEast = {1.0f, 1.0f, 1.0f};
            massifFields.cellDrainageAreaRatio = {5.0f, 5.0f, 5.0f};

            surfaceExplorer::SurfaceProcessReliefFields humidAggradationFields = massifFields;
            humidAggradationFields.deformation.topographicGradientEast = {0.006f, 0.006f, 0.006f};
            humidAggradationFields.drainage.budykoAridityIndex = {0.55f, 0.55f, 0.55f};
            humidAggradationFields.drainage.equilibriumGlacierFraction = {0.0f, 0.0f, 0.0f};

            surfaceExplorer::SurfaceProcessReliefFields aridCanyonFields = flatPlainFields;
            aridCanyonFields.deformation.topographicGradientEast = {0.001f, 0.001f, 0.001f};
            aridCanyonFields.drainage.budykoAridityIndex = {2.8f, 2.8f, 2.8f};
            aridCanyonFields.drainage.runoffDischargeCubicMetersPerSecond = {140.0f, 140.0f, 140.0f};
            aridCanyonFields.drainage.downhillFlowEast = {1.0f, 1.0f, 1.0f};
            aridCanyonFields.cellDrainageAreaRatio = {5.0f, 5.0f, 5.0f};

            surfaceExplorer::SurfaceProcessReliefFields playaFields = flatPlainFields;
            playaFields.drainage.closedBasinEvaporiteIndex = {0.75f, 0.75f, 0.75f};
            playaFields.drainage.runoffDischargeCubicMetersPerSecond = {0.0f, 0.0f, 0.0f};
            playaFields.drainage.grossPrecipitationMetersPerSecond = {0.0f, 0.0f, 0.0f};

            double plainMinimumMeters = 0.0, plainMaximumMeters = 0.0, plainStandardDeviationMeters = 0.0;
            double plainCalmFraction = 0.0, plainSteepFraction = 0.0;
            double massifMinimumMeters = 0.0, massifMaximumMeters = 0.0, massifStandardDeviationMeters = 0.0;
            double massifCalmFraction = 0.0, massifSteepFraction = 0.0;
            double canyonMinimumMeters = 0.0, canyonMaximumMeters = 0.0, canyonStandardDeviationMeters = 0.0;
            double canyonCalmFraction = 0.0, canyonSteepFraction = 0.0;
            double playaMinimumMeters = 0.0, playaMaximumMeters = 0.0, playaStandardDeviationMeters = 0.0;
            double playaCalmFraction = 0.0, playaSteepFraction = 0.0;
            measureRegimeGrid(flatPlainFields, 465.5, 900.0, 8, plainMinimumMeters, plainMaximumMeters,
                              plainStandardDeviationMeters, plainCalmFraction, plainSteepFraction);
            measureRegimeGrid(massifFields, 2'800.0, 5'000.0, 15, massifMinimumMeters, massifMaximumMeters,
                              massifStandardDeviationMeters, massifCalmFraction, massifSteepFraction);
            measureRegimeGrid(aridCanyonFields, 1'400.0, 500.0, 14, canyonMinimumMeters, canyonMaximumMeters,
                              canyonStandardDeviationMeters, canyonCalmFraction, canyonSteepFraction);
            measureRegimeGrid(playaFields, 320.0, 900.0, 6, playaMinimumMeters, playaMaximumMeters,
                              playaStandardDeviationMeters, playaCalmFraction, playaSteepFraction);
            std::printf("[multiscale-landform-k3] plain=[%.1f, %.1f]m std=%.2f calm=%.0f%% | "
                        "massif=[%.1f, %.1f]m std=%.1f calm=%.0f%% steep=%.0f%% | "
                        "aridCanyon=[%.1f, %.1f]m calmMesa=%.0f%% | playa=[%.3f, %.3f]m\n",
                        plainMinimumMeters, plainMaximumMeters, plainStandardDeviationMeters, plainCalmFraction * 100.0,
                        massifMinimumMeters, massifMaximumMeters, massifStandardDeviationMeters,
                        massifCalmFraction * 100.0, massifSteepFraction * 100.0, canyonMinimumMeters,
                        canyonMaximumMeters, canyonCalmFraction * 100.0, playaMinimumMeters, playaMaximumMeters);
            if (!(std::max(std::abs(plainMinimumMeters), std::abs(plainMaximumMeters)) < 14.0) ||
                !(plainStandardDeviationMeters < 6.0) || !(plainCalmFraction > 0.99) ||
                !(massifStandardDeviationMeters > 140.0) || !(massifCalmFraction >= 0.20) ||
                !(massifSteepFraction >= 0.15) || !(canyonMinimumMeters < -90.0) || !(canyonCalmFraction >= 0.50) ||
                !(std::max(std::abs(playaMinimumMeters), std::abs(playaMaximumMeters)) < 0.5)) {
                std::fprintf(stderr, "[FAIL] MultiscaleLandformIntegrationTests: Krok 3 4-regime contrast failed\n");
                return false;
            }

            // Desert erg + bedrock burial check: moderate sand potential (0.60) buries residual T3A shield swells on
            // flat reg corridors (<= 4 m) while localized 14 km dune ergs show clear wind-sculpted relief & sand
            // weight.
            surfaceExplorer::SurfaceProcessReliefFields desertErgFields = flatPlainFields;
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
                }
            }
            const double buriedRegFraction =
                static_cast<double>(buriedRegSamples) / static_cast<double>(desertGridTotal);
            const double activeErgFraction =
                static_cast<double>(activeErgSamples) / static_cast<double>(desertGridTotal);
            std::printf("[multiscale-landform-k3] desertErg buriedReg=%.1f%% (maxRegRelief=%.2f m) activeErg=%.1f%%\n",
                        buriedRegFraction * 100.0, maximumBuriedRegReliefMeters, activeErgFraction * 100.0);
            if (!(buriedRegFraction >= 0.20) || !(activeErgFraction >= 0.15) || !(maximumBuriedRegReliefMeters < 4.5)) {
                std::fprintf(stderr,
                             "[FAIL] MultiscaleLandformIntegrationTests: desert erg / bedrock burial check failed "
                             "(reg=%.2f maxReg=%.2f m erg=%.2f)\n",
                             buriedRegFraction, maximumBuriedRegReliefMeters, activeErgFraction);
                return false;
            }

            // Verify exact product-rule valley-floor aggradation slope parity across T3A -> T3B coupling.
            glm::dvec3 aggradationProbeDirection = cratonOrigin;
            double aggradationProbeSlopeMagnitude = 0.0;
            bool foundAggradationTransition = false;
            for (int stepIndex = -40; stepIndex <= 40 && !foundAggradationTransition; ++stepIndex) {
                const glm::dvec3 candidateDirection = glm::normalize(surfaceExplorer::surfaceDirectionToWorld(
                    cratonExplorer, {static_cast<double>(stepIndex) * 200.0 / radiusMeters, 1.0, 0.0}));
                double elevation = 2'800.0;
                const auto evaluation = surfaceExplorer::applyMultiscaleLandformRelief(
                    surfaceExplorer::MultiscaleLandformReliefInputs{
                        .processFields = &humidAggradationFields,
                        .cellPlasticDamages = zeroDamage,
                        .cellLiquidMassFractions = zeroLiquid,
                        .hydrosphere = nullptr,
                        .hasAuthoritativeSurfaceWater = false,
                        .vertexCellIndices = {0U, 1U, 2U},
                        .barycentricWeights = {0.34, 0.33, 0.33},
                        .surfaceDirectionUnit = candidateDirection,
                        .planetRadiusMeters = radiusMeters,
                        .planetSeed = 42U,
                        .surfaceTemperatureKelvin = 288.0,
                    },
                    elevation);
                if (evaluation.alluvialFloorWeight > 0.15f && evaluation.alluvialFloorWeight < 0.85f &&
                    evaluation.combinedSlopeMagnitude > 0.02) {
                    aggradationProbeDirection = candidateDirection;
                    aggradationProbeSlopeMagnitude = evaluation.combinedSlopeMagnitude;
                    foundAggradationTransition = true;
                }
            }
            if (!foundAggradationTransition) {
                std::fprintf(stderr,
                             "[FAIL] MultiscaleLandformIntegrationTests: failed to locate valley-floor aggradation "
                             "transition probe\n");
                return false;
            }
            const auto aggradationFrame =
                surfaceExplorer::detail::buildSharedSphericalTangentFrame(aggradationProbeDirection, radiusMeters);
            const auto sampleFullChainElevation = [&](double eastMeters, double northMeters) -> double {
                const glm::dvec3 shiftedDirection = glm::normalize(
                    aggradationFrame.normalUnit + (eastMeters / radiusMeters) * aggradationFrame.eastUnit +
                    (northMeters / radiusMeters) * aggradationFrame.northUnit);
                double elevation = 2'800.0 + 0.006 * eastMeters;
                static_cast<void>(surfaceExplorer::applyMultiscaleLandformRelief(
                    surfaceExplorer::MultiscaleLandformReliefInputs{
                        .processFields = &humidAggradationFields,
                        .cellPlasticDamages = zeroDamage,
                        .cellLiquidMassFractions = zeroLiquid,
                        .hydrosphere = nullptr,
                        .hasAuthoritativeSurfaceWater = false,
                        .vertexCellIndices = {0U, 1U, 2U},
                        .barycentricWeights = {0.34, 0.33, 0.33},
                        .surfaceDirectionUnit = shiftedDirection,
                        .planetRadiusMeters = radiusMeters,
                        .planetSeed = 42U,
                        .surfaceTemperatureKelvin = 288.0,
                    },
                    elevation));
                return elevation;
            };
            constexpr double gradientStepMeters = 0.05;
            const double finiteSlopeMagnitude = std::hypot((sampleFullChainElevation(gradientStepMeters, 0.0) -
                                                            sampleFullChainElevation(-gradientStepMeters, 0.0)) /
                                                               (2.0 * gradientStepMeters),
                                                           (sampleFullChainElevation(0.0, gradientStepMeters) -
                                                            sampleFullChainElevation(0.0, -gradientStepMeters)) /
                                                               (2.0 * gradientStepMeters));
            const double aggradationSlopeRelativeError =
                std::abs(aggradationProbeSlopeMagnitude - finiteSlopeMagnitude) /
                std::max(finiteSlopeMagnitude, 1.0e-3);
            std::printf("[multiscale-landform-k3] valleyFloorAggradation analyticalSlope=%.5f finiteSlope=%.5f "
                        "error=%.5f%%\n",
                        aggradationProbeSlopeMagnitude, finiteSlopeMagnitude, aggradationSlopeRelativeError * 100.0);
            if (!std::isfinite(aggradationSlopeRelativeError) || !(aggradationSlopeRelativeError < 2.0e-4)) {
                std::fprintf(stderr,
                             "[FAIL] MultiscaleLandformIntegrationTests: valley-floor aggradation gradient parity "
                             "failed (err=%.5f%%)\n",
                             aggradationSlopeRelativeError * 100.0);
                return false;
            }

            // 8a. Coastal humid foothill base-level safety (hasNearbyWater=true, water=0 m, macro=65 m, tectonic>=+150m
            //     and direct +200 m, regionalSlope=0.006, humid=1.0, Q=5,000 m^3/s) + <0.02% gradient parity.
            {
                const auto coastalFrame =
                    surfaceExplorer::detail::buildSharedSphericalTangentFrame(cratonOrigin, radiusMeters);
                surfaceExplorer::FluvialCanyonQuery directCoastalQuery{};
                directCoastalQuery.planetRadiusMeters = radiusMeters;
                directCoastalQuery.planetSeed = 42U;
                directCoastalQuery.preFluvialElevationMeters = 265.0;
                directCoastalQuery.waterSurfaceElevationMeters = 0.0;
                directCoastalQuery.hasNearbyWaterBaseLevel = true;
                directCoastalQuery.preFluvialGradientEastNorth = {0.126, -0.05};
                directCoastalQuery.downhillFlowEastNorth = {1.0, 0.0};
                directCoastalQuery.surfaceTemperatureKelvin = 288.0;
                directCoastalQuery.hasSurfaceHydrosphere = true;
                directCoastalQuery.aggradableLocalTectonicMeters = 200.0;
                directCoastalQuery.aggradableLocalTectonicGradientEastNorth = {0.12, -0.05};
                directCoastalQuery.processSample.macroSlopeMagnitude = 0.006f;
                directCoastalQuery.processSample.drainageAreaRatio = 5.0f;
                directCoastalQuery.processSample.runoffDischargeCubicMetersPerSecond = 5'000.0f;
                directCoastalQuery.processSample.grossPrecipitationMetersPerSecond = 3.0e-8f;
                directCoastalQuery.processSample.budykoAridityIndex = 0.45f;
                directCoastalQuery.processSample.felsicSilicateFraction = 0.78f;
                directCoastalQuery.processSample.brittleDamage = 0.25f;
                double directMinimumFinalElevation = 1.0e9;
                double directMaximumAggradationWeight = 0.0;
                surfaceExplorer::FluvialCanyonQuery directTransitionProbe{};
                bool foundDirectTransition = false;
                for (int row = -12; row <= 12; ++row) {
                    for (int column = -12; column <= 12; ++column) {
                        directCoastalQuery.unitDirection = glm::normalize(
                            coastalFrame.normalUnit +
                            (static_cast<double>(column) * 350.0 / radiusMeters) * coastalFrame.eastUnit +
                            (static_cast<double>(row) * 350.0 / radiusMeters) * coastalFrame.northUnit);
                        const auto sample = surfaceExplorer::evaluateFluvialCanyonAndTalusRelief(directCoastalQuery);
                        const double finalElevation = 265.0 + sample.elevationDeltaMeters;
                        directMinimumFinalElevation = std::min(directMinimumFinalElevation, finalElevation);
                        directMaximumAggradationWeight =
                            std::max(directMaximumAggradationWeight, sample.appliedAggradationWeight);
                        if (!foundDirectTransition && sample.appliedAggradationWeight > 0.15 &&
                            sample.appliedAggradationWeight < 0.65 &&
                            glm::length(sample.analyticalGradientEastNorth) > 0.02) {
                            directTransitionProbe = directCoastalQuery;
                            foundDirectTransition = true;
                        }
                    }
                }
                if (!(directMinimumFinalElevation >= 0.25) || !(directMaximumAggradationWeight > 0.50) ||
                    !foundDirectTransition) {
                    std::fprintf(stderr,
                                 "[FAIL] MultiscaleLandformIntegrationTests: direct coastal humid foothill base-level "
                                 "check failed (minElev=%.3f m maxAggrad=%.3f found=%d)\n",
                                 directMinimumFinalElevation, directMaximumAggradationWeight,
                                 static_cast<int>(foundDirectTransition));
                    return false;
                }
                const auto directCenter = surfaceExplorer::evaluateFluvialCanyonAndTalusRelief(directTransitionProbe);
                const auto directFrame = surfaceExplorer::detail::buildSharedSphericalTangentFrame(
                    directTransitionProbe.unitDirection, radiusMeters);
                const auto sampleDirectShifted = [&](double eastMeters, double northMeters) -> double {
                    auto shifted = directTransitionProbe;
                    shifted.unitDirection =
                        glm::normalize(directFrame.normalUnit + (eastMeters / radiusMeters) * directFrame.eastUnit +
                                       (northMeters / radiusMeters) * directFrame.northUnit);
                    shifted.preFluvialElevationMeters +=
                        eastMeters * directTransitionProbe.preFluvialGradientEastNorth.x +
                        northMeters * directTransitionProbe.preFluvialGradientEastNorth.y;
                    shifted.aggradableLocalTectonicMeters +=
                        eastMeters * directTransitionProbe.aggradableLocalTectonicGradientEastNorth.x +
                        northMeters * directTransitionProbe.aggradableLocalTectonicGradientEastNorth.y;
                    return surfaceExplorer::evaluateFluvialCanyonAndTalusRelief(shifted).elevationDeltaMeters;
                };
                const glm::dvec2 directFiniteGradient{
                    (sampleDirectShifted(0.05, 0.0) - sampleDirectShifted(-0.05, 0.0)) / 0.10,
                    (sampleDirectShifted(0.0, 0.05) - sampleDirectShifted(0.0, -0.05)) / 0.10};
                const double directGradientError =
                    glm::length(directCenter.analyticalGradientEastNorth - directFiniteGradient) /
                    std::max(glm::length(directFiniteGradient), 1.0e-3);

                // Full-chain coastal foothill (real T3A rift+fault >= +150 m on +65 m coastal macro, Q=5000).
                surfaceExplorer::SurfaceProcessReliefFields coastalFoothillFields = flatPlainFields;
                coastalFoothillFields.deformation.crustalThicknessMeters = {22'000.0f, 22'000.0f, 22'000.0f};
                coastalFoothillFields.deformation.signedConvergencePerSecond = {-2.0e-15f, -2.0e-15f, -2.0e-15f};
                coastalFoothillFields.deformation.maximumIncidentEdgeDamage = {0.85f, 0.85f, 0.85f};
                coastalFoothillFields.deformation.deviatoricShearRatePerSecond = {1.8e-15f, 1.8e-15f, 1.8e-15f};
                coastalFoothillFields.deformation.topographicGradientEast = {0.006f, 0.006f, 0.006f};
                coastalFoothillFields.drainage.runoffDischargeCubicMetersPerSecond = {5'000.0f, 5'000.0f, 5'000.0f};
                coastalFoothillFields.drainage.grossPrecipitationMetersPerSecond = {3.0e-8f, 3.0e-8f, 3.0e-8f};
                coastalFoothillFields.drainage.budykoAridityIndex = {0.45f, 0.45f, 0.45f};
                coastalFoothillFields.drainage.downhillFlowEast = {1.0f, 1.0f, 1.0f};
                coastalFoothillFields.cellDrainageAreaRatio = {5.0f, 5.0f, 5.0f};
                surfaceExplorer::SurfaceHydrosphereReliefFields calmCoastalHydrosphere{};
                calmCoastalHydrosphere.cellWaterDepthMeters = {20.0f, 0.0f, 0.0f};
                calmCoastalHydrosphere.cellWaterSurfaceElevationMeters = {0.0, 0.0, 0.0};
                calmCoastalHydrosphere.cellOceanSignificantWaveHeightMeters = {0.25f, 0.0f, 0.0f};
                const std::array<float, 3U> foothillDamage{0.85f, 0.85f, 0.85f};
                double postFluvialMinimumElevationMeters = 1.0e9;
                double highFlankMinimumElevationMeters = 1.0e9;
                int highFlankAlluvialCount = 0;
                glm::dvec3 chainProbeDirection = cratonOrigin;
                double chainProbeSlope = 0.0;
                bool foundChainProbe = false;
                for (int row = -20; row <= 20; ++row) {
                    for (int column = -20; column <= 20; ++column) {
                        const glm::dvec3 direction = glm::normalize(surfaceExplorer::surfaceDirectionToWorld(
                            cratonExplorer, {static_cast<double>(column) * 400.0 / radiusMeters, 1.0,
                                             static_cast<double>(row) * 400.0 / radiusMeters}));
                        surfaceExplorer::SurfaceProcessPointSample resolvedProcess{};
                        double elevation = 65.0;
                        const auto evaluation = surfaceExplorer::applyMultiscaleLandformRelief(
                            surfaceExplorer::MultiscaleLandformReliefInputs{
                                .processFields = &coastalFoothillFields,
                                .cellPlasticDamages = foothillDamage,
                                .cellLiquidMassFractions = zeroLiquid,
                                .hydrosphere = &calmCoastalHydrosphere,
                                .hasAuthoritativeSurfaceWater = true,
                                .vertexCellIndices = {0U, 1U, 2U},
                                .barycentricWeights = {0.34, 0.33, 0.33},
                                .surfaceDirectionUnit = direction,
                                .planetRadiusMeters = radiusMeters,
                                .planetSeed = 42U,
                                .surfaceTemperatureKelvin = 288.0,
                            },
                            elevation, &resolvedProcess);
                        const auto tectonic =
                            surfaceExplorer::evaluateTectonicMountainRelief(surfaceExplorer::TectonicLandformQuery{
                                .unitDirection = direction,
                                .planetRadiusMeters = radiusMeters,
                                .planetSeed = 42U,
                                .macroElevationMeters = 65.0,
                                .elevationAboveWaterMeters = 65.0,
                                .surfaceTemperatureKelvin = 288.0,
                                .processSample = resolvedProcess,
                                .crustalThicknessMeters = 22'000.0,
                                .deviatoricShearRatePerSecond = 1.8e-15,
                                .principalStrikeEast = 1.0,
                                .principalStrikeNorth = 0.0,
                                .topographicGradientEast = 0.006,
                                .topographicGradientNorth = 0.0,
                            });
                        const double preFluvialElevation = 65.0 + tectonic.elevationDeltaMeters;
                        const double localRelief = tectonic.elevationDeltaMeters - tectonic.basinFloorOffsetMeters;
                        const auto fluvial =
                            surfaceExplorer::evaluateFluvialCanyonAndTalusRelief(surfaceExplorer::FluvialCanyonQuery{
                                .unitDirection = direction,
                                .planetRadiusMeters = radiusMeters,
                                .planetSeed = 42U,
                                .preFluvialElevationMeters = preFluvialElevation,
                                .waterSurfaceElevationMeters = 0.0,
                                .hasNearbyWaterBaseLevel = true,
                                .preFluvialGradientEastNorth =
                                    glm::dvec2{0.006, 0.0} + tectonic.analyticalGradientEastNorth,
                                .downhillFlowEastNorth = {1.0, 0.0},
                                .surfaceTemperatureKelvin = 288.0,
                                .processSample = resolvedProcess,
                                .hasSurfaceHydrosphere = true,
                                .aggradableLocalTectonicMeters = localRelief,
                                .aggradableLocalTectonicGradientEastNorth = tectonic.analyticalGradientEastNorth,
                            });
                        if (preFluvialElevation >= 0.25) {
                            postFluvialMinimumElevationMeters = std::min(
                                postFluvialMinimumElevationMeters, preFluvialElevation + fluvial.elevationDeltaMeters);
                        }
                        if (tectonic.elevationDeltaMeters >= 150.0) {
                            highFlankMinimumElevationMeters = std::min(highFlankMinimumElevationMeters, elevation);
                            if (evaluation.alluvialFloorWeight > 0.30f) {
                                ++highFlankAlluvialCount;
                            }
                        }
                        if (!foundChainProbe && tectonic.elevationDeltaMeters >= 150.0 &&
                            evaluation.alluvialFloorWeight > 0.15f && evaluation.alluvialFloorWeight < 0.80f &&
                            evaluation.combinedSlopeMagnitude > 0.02 && evaluation.combinedSlopeMagnitude < 0.32) {
                            chainProbeDirection = direction;
                            chainProbeSlope = evaluation.combinedSlopeMagnitude;
                            foundChainProbe = true;
                        }
                    }
                }
                if (!(postFluvialMinimumElevationMeters >= 0.25) || !(highFlankMinimumElevationMeters >= 0.25) ||
                    highFlankAlluvialCount == 0 || !foundChainProbe || !(directGradientError < 2.0e-4)) {
                    std::fprintf(stderr,
                                 "[FAIL] MultiscaleLandformIntegrationTests: coastal foothill base-level safety failed "
                                 "(postFluvialMin=%.3f m highFlankMin=%.3f m highFlankAlluv=%d foundProbe=%d "
                                 "directGradErr=%.5f%%)\n",
                                 postFluvialMinimumElevationMeters, highFlankMinimumElevationMeters,
                                 highFlankAlluvialCount, static_cast<int>(foundChainProbe),
                                 directGradientError * 100.0);
                    return false;
                }
                const auto chainFrame =
                    surfaceExplorer::detail::buildSharedSphericalTangentFrame(chainProbeDirection, radiusMeters);
                const auto sampleCoastalChain = [&](double eastMeters, double northMeters) -> double {
                    double elevation = 65.0 + 0.006 * eastMeters;
                    static_cast<void>(surfaceExplorer::applyMultiscaleLandformRelief(
                        surfaceExplorer::MultiscaleLandformReliefInputs{
                            .processFields = &coastalFoothillFields,
                            .cellPlasticDamages = foothillDamage,
                            .cellLiquidMassFractions = zeroLiquid,
                            .hydrosphere = &calmCoastalHydrosphere,
                            .hasAuthoritativeSurfaceWater = true,
                            .vertexCellIndices = {0U, 1U, 2U},
                            .barycentricWeights = {0.34, 0.33, 0.33},
                            .surfaceDirectionUnit = glm::normalize(chainFrame.normalUnit +
                                                                   (eastMeters / radiusMeters) * chainFrame.eastUnit +
                                                                   (northMeters / radiusMeters) * chainFrame.northUnit),
                            .planetRadiusMeters = radiusMeters,
                            .planetSeed = 42U,
                            .surfaceTemperatureKelvin = 288.0,
                        },
                        elevation));
                    return elevation;
                };
                const double chainFiniteSlope =
                    std::hypot((sampleCoastalChain(0.05, 0.0) - sampleCoastalChain(-0.05, 0.0)) / 0.10,
                               (sampleCoastalChain(0.0, 0.05) - sampleCoastalChain(0.0, -0.05)) / 0.10);
                const double chainSlopeError =
                    std::abs(chainProbeSlope - chainFiniteSlope) / std::max(chainFiniteSlope, 1.0e-3);
                std::printf("[multiscale-landform-k3-fix] coastalFoothill directMin=%.2f m postFluvialMin=%.2f m "
                            "highFlankMin=%.2f m highFlankAlluv=%d directGradErr=%.5f%% chainGradErr=%.5f%%\n",
                            directMinimumFinalElevation, postFluvialMinimumElevationMeters,
                            highFlankMinimumElevationMeters, highFlankAlluvialCount, directGradientError * 100.0,
                            chainSlopeError * 100.0);
                if (!std::isfinite(chainSlopeError) || !(chainSlopeError < 2.0e-4)) {
                    std::fprintf(stderr,
                                 "[FAIL] MultiscaleLandformIntegrationTests: coastal foothill chain gradient parity "
                                 "failed (err=%.5f%%)\n",
                                 chainSlopeError * 100.0);
                    return false;
                }
            }

            // 8b. Intermontane basin river anti-viaduct check: inside a pure orogen's calm intermontane basin
            //     (massifEnvelope == 0), a humid river must incise strictly <= surrounding flat basin floor.
            {
                surfaceExplorer::SurfaceProcessReliefFields basinRiverFields = humidAggradationFields;
                basinRiverFields.deformation.topographicGradientEast = {0.005f, 0.005f, 0.005f};
                basinRiverFields.drainage.budykoAridityIndex = {0.45f, 0.45f, 0.45f};
                basinRiverFields.drainage.runoffDischargeCubicMetersPerSecond = {350.0f, 350.0f, 350.0f};
                int calmBasinFloorCount = 0;
                int calmBasinRiverCount = 0;
                double maximumOffsetAboveBasinFloorMeters = -1.0e9;
                double minimumRiverOffsetBelowBasinFloorMeters = 1.0e9;
                for (int row = -20; row <= 20; ++row) {
                    for (int column = -20; column <= 20; ++column) {
                        const glm::dvec3 direction = glm::normalize(surfaceExplorer::surfaceDirectionToWorld(
                            cratonExplorer, {static_cast<double>(column) * 3'000.0 / radiusMeters, 1.0,
                                             static_cast<double>(row) * 3'000.0 / radiusMeters}));
                        surfaceExplorer::SurfaceProcessPointSample resolvedProcess{};
                        double elevation = 2'800.0;
                        const auto evaluation = surfaceExplorer::applyMultiscaleLandformRelief(
                            surfaceExplorer::MultiscaleLandformReliefInputs{
                                .processFields = &basinRiverFields,
                                .cellPlasticDamages = zeroDamage,
                                .cellLiquidMassFractions = zeroLiquid,
                                .hydrosphere = nullptr,
                                .hasAuthoritativeSurfaceWater = false,
                                .vertexCellIndices = {0U, 1U, 2U},
                                .barycentricWeights = {0.34, 0.33, 0.33},
                                .surfaceDirectionUnit = direction,
                                .planetRadiusMeters = radiusMeters,
                                .planetSeed = 42U,
                                .surfaceTemperatureKelvin = 288.0,
                            },
                            elevation, &resolvedProcess);
                        const auto tectonic =
                            surfaceExplorer::evaluateTectonicMountainRelief(surfaceExplorer::TectonicLandformQuery{
                                .unitDirection = direction,
                                .planetRadiusMeters = radiusMeters,
                                .planetSeed = 42U,
                                .macroElevationMeters = 2'800.0,
                                .elevationAboveWaterMeters = 1.0e6,
                                .surfaceTemperatureKelvin = 288.0,
                                .processSample = resolvedProcess,
                                .crustalThicknessMeters = 40'000.0,
                                .principalStrikeEast = 1.0,
                                .principalStrikeNorth = 0.0,
                                .topographicGradientEast = 0.005,
                                .topographicGradientNorth = 0.0,
                            });
                        if (tectonic.basinFloorOffsetMeters < -200.0 &&
                            std::abs(tectonic.elevationDeltaMeters - tectonic.basinFloorOffsetMeters) < 1.0e-9) {
                            const double basinFloorMeters = 2'800.0 + tectonic.basinFloorOffsetMeters;
                            const double offsetFromBasinFloor = elevation - basinFloorMeters;
                            maximumOffsetAboveBasinFloorMeters =
                                std::max(maximumOffsetAboveBasinFloorMeters, offsetFromBasinFloor);
                            if (evaluation.alluvialFloorWeight == 0.0f) {
                                ++calmBasinFloorCount;
                            } else if (evaluation.alluvialFloorWeight > 0.50f) {
                                ++calmBasinRiverCount;
                                minimumRiverOffsetBelowBasinFloorMeters =
                                    std::min(minimumRiverOffsetBelowBasinFloorMeters, offsetFromBasinFloor);
                            }
                        }
                    }
                }
                std::printf("[multiscale-landform-k3-fix] intermontaneBasin floor=%d river=%d maxAboveFloor=%.6f m "
                            "minRiverBelowFloor=%.2f m\n",
                            calmBasinFloorCount, calmBasinRiverCount, maximumOffsetAboveBasinFloorMeters,
                            minimumRiverOffsetBelowBasinFloorMeters);
                if (calmBasinFloorCount < 20 || calmBasinRiverCount < 5 ||
                    !(maximumOffsetAboveBasinFloorMeters <= 1.0e-9) ||
                    !(minimumRiverOffsetBelowBasinFloorMeters < -1.0)) {
                    std::fprintf(stderr,
                                 "[FAIL] MultiscaleLandformIntegrationTests: intermontane basin anti-viaduct check "
                                 "failed (floor=%d river=%d maxAbove=%.3f m minBelow=%.3f m)\n",
                                 calmBasinFloorCount, calmBasinRiverCount, maximumOffsetAboveBasinFloorMeters,
                                 minimumRiverOffsetBelowBasinFloorMeters);
                    return false;
                }

                // 8b-ii. Negative local-tectonic anti-viaduct regression across rift+fault graben, flat faulted
                //        footwall plain, and calm humid shield swale, plus C1 gradient parity across T ≈ 0 scarp.
                const auto verifyNegativeLocalTectonicAntiViaduct =
                    [&](const char* regimeLabel, const surfaceExplorer::SurfaceProcessReliefFields& regimeFields,
                        const std::array<float, 3U>& regimeDamage, double macroElevationMeters,
                        double regionalSlopeEast, double crustalThicknessMeters, double gridSpacingMeters,
                        double negativeThresholdMeters, bool verifyZeroCrossingGradient) -> bool {
                    int negativeFloorSamples = 0;
                    int negativeRiverSamples = 0;
                    double maximumLiftAbovePreFluvialMeters = -1.0e9;
                    double minimumRiverDropBelowFloorMeters = 1.0e9;
                    bool foundZeroCrossingProbe = false;
                    glm::dvec3 zeroCrossingDirection = cratonOrigin;
                    double zeroCrossingAnalyticalSlope = 0.0;
                    for (int row = -18; row <= 18; ++row) {
                        for (int column = -18; column <= 18; ++column) {
                            const glm::dvec3 direction = glm::normalize(surfaceExplorer::surfaceDirectionToWorld(
                                cratonExplorer, {static_cast<double>(column) * gridSpacingMeters / radiusMeters, 1.0,
                                                 static_cast<double>(row) * gridSpacingMeters / radiusMeters}));
                            surfaceExplorer::SurfaceProcessPointSample resolvedProcess{};
                            double elevation = macroElevationMeters;
                            const auto evaluation = surfaceExplorer::applyMultiscaleLandformRelief(
                                surfaceExplorer::MultiscaleLandformReliefInputs{
                                    .processFields = &regimeFields,
                                    .cellPlasticDamages = regimeDamage,
                                    .cellLiquidMassFractions = zeroLiquid,
                                    .hydrosphere = nullptr,
                                    .hasAuthoritativeSurfaceWater = false,
                                    .vertexCellIndices = {0U, 1U, 2U},
                                    .barycentricWeights = {0.34, 0.33, 0.33},
                                    .surfaceDirectionUnit = direction,
                                    .planetRadiusMeters = radiusMeters,
                                    .planetSeed = 42U,
                                    .surfaceTemperatureKelvin = 288.0,
                                },
                                elevation, &resolvedProcess);
                            const auto tectonic =
                                surfaceExplorer::evaluateTectonicMountainRelief(surfaceExplorer::TectonicLandformQuery{
                                    .unitDirection = direction,
                                    .planetRadiusMeters = radiusMeters,
                                    .planetSeed = 42U,
                                    .macroElevationMeters = macroElevationMeters,
                                    .elevationAboveWaterMeters = 1.0e6,
                                    .surfaceTemperatureKelvin = 288.0,
                                    .processSample = resolvedProcess,
                                    .crustalThicknessMeters = crustalThicknessMeters,
                                    .deviatoricShearRatePerSecond =
                                        static_cast<double>(regimeFields.deformation.deviatoricShearRatePerSecond[0U]),
                                    .principalStrikeEast = 1.0,
                                    .principalStrikeNorth = 0.0,
                                    .topographicGradientEast = regionalSlopeEast,
                                    .topographicGradientNorth = 0.0,
                                });
                            const double localTectonic =
                                tectonic.elevationDeltaMeters - tectonic.basinFloorOffsetMeters;
                            const double preFluvialElevation = macroElevationMeters + tectonic.elevationDeltaMeters;
                            const bool isFlatNegativeFloor =
                                localTectonic < negativeThresholdMeters &&
                                (glm::length(tectonic.analyticalGradientEastNorth) < 0.25 ||
                                 evaluation.alluvialFloorWeight > 0.0f);
                            if (isFlatNegativeFloor) {
                                ++negativeFloorSamples;
                                const double deltaFromPreFluvial = elevation - preFluvialElevation;
                                maximumLiftAbovePreFluvialMeters =
                                    std::max(maximumLiftAbovePreFluvialMeters, deltaFromPreFluvial);
                                if (evaluation.alluvialFloorWeight > 0.40f) {
                                    ++negativeRiverSamples;
                                    minimumRiverDropBelowFloorMeters =
                                        std::min(minimumRiverDropBelowFloorMeters, deltaFromPreFluvial);
                                }
                            }
                            if (verifyZeroCrossingGradient && !foundZeroCrossingProbe && localTectonic > 1.0 &&
                                localTectonic < 18.0 && evaluation.alluvialFloorWeight > 0.20f &&
                                evaluation.combinedSlopeMagnitude > 0.015) {
                                foundZeroCrossingProbe = true;
                                zeroCrossingDirection = direction;
                                zeroCrossingAnalyticalSlope = evaluation.combinedSlopeMagnitude;
                            }
                        }
                    }
                    double zeroCrossingError = 0.0;
                    if (verifyZeroCrossingGradient) {
                        if (!foundZeroCrossingProbe) {
                            std::fprintf(stderr,
                                         "[FAIL] MultiscaleLandformIntegrationTests: %s zero-crossing probe not "
                                         "found\n",
                                         regimeLabel);
                            return false;
                        }
                        const auto probeFrame = surfaceExplorer::detail::buildSharedSphericalTangentFrame(
                            zeroCrossingDirection, radiusMeters);
                        const auto sampleProbe = [&](double eastMeters, double northMeters) -> double {
                            double elevation = macroElevationMeters + regionalSlopeEast * eastMeters;
                            static_cast<void>(surfaceExplorer::applyMultiscaleLandformRelief(
                                surfaceExplorer::MultiscaleLandformReliefInputs{
                                    .processFields = &regimeFields,
                                    .cellPlasticDamages = regimeDamage,
                                    .cellLiquidMassFractions = zeroLiquid,
                                    .hydrosphere = nullptr,
                                    .hasAuthoritativeSurfaceWater = false,
                                    .vertexCellIndices = {0U, 1U, 2U},
                                    .barycentricWeights = {0.34, 0.33, 0.33},
                                    .surfaceDirectionUnit = glm::normalize(
                                        probeFrame.normalUnit + (eastMeters / radiusMeters) * probeFrame.eastUnit +
                                        (northMeters / radiusMeters) * probeFrame.northUnit),
                                    .planetRadiusMeters = radiusMeters,
                                    .planetSeed = 42U,
                                    .surfaceTemperatureKelvin = 288.0,
                                },
                                elevation));
                            return elevation;
                        };
                        const double finiteSlope =
                            std::hypot((sampleProbe(0.05, 0.0) - sampleProbe(-0.05, 0.0)) / 0.10,
                                       (sampleProbe(0.0, 0.05) - sampleProbe(0.0, -0.05)) / 0.10);
                        zeroCrossingError =
                            std::abs(zeroCrossingAnalyticalSlope - finiteSlope) / std::max(finiteSlope, 1.0e-3);
                    }
                    std::printf("[multiscale-landform-k3-fix] negativeTectonic(%s) neg=%d river=%d maxLift=%.6f m "
                                "minRiverDrop=%.2f m zeroCrossGradErr=%.5f%%\n",
                                regimeLabel, negativeFloorSamples, negativeRiverSamples,
                                maximumLiftAbovePreFluvialMeters, minimumRiverDropBelowFloorMeters,
                                zeroCrossingError * 100.0);
                    if (negativeFloorSamples < 20 || negativeRiverSamples < 5 ||
                        !(maximumLiftAbovePreFluvialMeters <= 1.0e-9) || !(minimumRiverDropBelowFloorMeters < -1.0) ||
                        (verifyZeroCrossingGradient &&
                         (!std::isfinite(zeroCrossingError) || !(zeroCrossingError < 2.0e-4)))) {
                        std::fprintf(stderr,
                                     "[FAIL] MultiscaleLandformIntegrationTests: negative local-tectonic anti-viaduct "
                                     "failed for %s (neg=%d river=%d maxLift=%.6f m minDrop=%.3f m err=%.5f%%)\n",
                                     regimeLabel, negativeFloorSamples, negativeRiverSamples,
                                     maximumLiftAbovePreFluvialMeters, minimumRiverDropBelowFloorMeters,
                                     zeroCrossingError * 100.0);
                        return false;
                    }
                    return true;
                };

                const std::array<float, 3U> riftDamage{0.85f, 0.85f, 0.85f};
                surfaceExplorer::SurfaceProcessReliefFields riftGrabenFields = flatPlainFields;
                riftGrabenFields.deformation.crustalThicknessMeters = {26'000.0f, 26'000.0f, 26'000.0f};
                riftGrabenFields.deformation.signedConvergencePerSecond = {-2.0e-15f, -2.0e-15f, -2.0e-15f};
                riftGrabenFields.deformation.maximumIncidentEdgeDamage = {0.85f, 0.85f, 0.85f};
                riftGrabenFields.deformation.topographicGradientEast = {0.002f, 0.002f, 0.002f};
                riftGrabenFields.drainage.budykoAridityIndex = {0.45f, 0.45f, 0.45f};
                riftGrabenFields.drainage.runoffDischargeCubicMetersPerSecond = {350.0f, 350.0f, 350.0f};
                riftGrabenFields.drainage.downhillFlowEast = {1.0f, 1.0f, 1.0f};
                riftGrabenFields.cellDrainageAreaRatio = {5.0f, 5.0f, 5.0f};

                const std::array<float, 3U> footwallDamage{0.90f, 0.90f, 0.90f};
                surfaceExplorer::SurfaceProcessReliefFields faultFootwallFields = riftGrabenFields;
                faultFootwallFields.deformation.signedConvergencePerSecond = {0.0f, 0.0f, 0.0f};
                faultFootwallFields.deformation.maximumIncidentEdgeDamage = {0.90f, 0.90f, 0.90f};
                faultFootwallFields.deformation.deviatoricShearRatePerSecond = {1.8e-15f, 1.8e-15f, 1.8e-15f};
                faultFootwallFields.deformation.topographicGradientEast = {0.001f, 0.001f, 0.001f};

                surfaceExplorer::SurfaceProcessReliefFields shieldSwaleFields = flatPlainFields;
                shieldSwaleFields.deformation.topographicGradientEast = {0.0005f, 0.0005f, 0.0005f};
                shieldSwaleFields.drainage.budykoAridityIndex = {0.45f, 0.45f, 0.45f};
                shieldSwaleFields.drainage.runoffDischargeCubicMetersPerSecond = {300.0f, 300.0f, 300.0f};
                shieldSwaleFields.drainage.downhillFlowEast = {1.0f, 1.0f, 1.0f};
                shieldSwaleFields.cellDrainageAreaRatio = {5.0f, 5.0f, 5.0f};

                if (!verifyNegativeLocalTectonicAntiViaduct("rift-graben", riftGrabenFields, riftDamage, 800.0, 0.002,
                                                            26'000.0, 800.0, -40.0, true) ||
                    !verifyNegativeLocalTectonicAntiViaduct("fault-footwall", faultFootwallFields, footwallDamage,
                                                            500.0, 0.001, 26'000.0, 600.0, -30.0, false)) {
                    return false;
                }

                // Calm humid craton plain: isotropic shield Perlin is purged (exact 0.0 m tectonic relief) and rivers
                // never produce an upward viaduct lift above the macro elevation.
                double maximumShieldTectonicMeters = 0.0;
                double maximumShieldLiftAboveMacroMeters = -1.0e9;
                for (int row = -8; row <= 8; ++row) {
                    for (int column = -8; column <= 8; ++column) {
                        const glm::dvec3 direction = glm::normalize(surfaceExplorer::surfaceDirectionToWorld(
                            cratonExplorer, {static_cast<double>(column) * 1'000.0 / radiusMeters, 1.0,
                                             static_cast<double>(row) * 1'000.0 / radiusMeters}));
                        double elevation = 150.0;
                        const auto evaluation = surfaceExplorer::applyMultiscaleLandformRelief(
                            surfaceExplorer::MultiscaleLandformReliefInputs{
                                .processFields = &shieldSwaleFields,
                                .cellPlasticDamages = zeroDamage,
                                .cellLiquidMassFractions = zeroLiquid,
                                .hydrosphere = nullptr,
                                .hasAuthoritativeSurfaceWater = false,
                                .vertexCellIndices = {0U, 1U, 2U},
                                .barycentricWeights = {0.34, 0.33, 0.33},
                                .surfaceDirectionUnit = direction,
                                .planetRadiusMeters = radiusMeters,
                                .planetSeed = 42U,
                                .surfaceTemperatureKelvin = 288.0,
                            },
                            elevation);
                        maximumShieldTectonicMeters =
                            std::max(maximumShieldTectonicMeters, std::abs(evaluation.tectonicElevationDeltaMeters));
                        maximumShieldLiftAboveMacroMeters =
                            std::max(maximumShieldLiftAboveMacroMeters, elevation - 150.0);
                    }
                }
                if (maximumShieldTectonicMeters != 0.0 || !(maximumShieldLiftAboveMacroMeters <= 1.0e-9)) {
                    std::fprintf(stderr,
                                 "[FAIL] MultiscaleLandformIntegrationTests: calm craton leaked tectonic Perlin or "
                                 "river viaduct lift (tectonic=%.6f m lift=%.6f m)\n",
                                 maximumShieldTectonicMeters, maximumShieldLiftAboveMacroMeters);
                    return false;
                }
            }

            // 8c. Optical attenuation under (a) sand burial (burialScale=0.15) and (b) humid valley-floor aggradation
            //     cutting a steep tectonic flank (alluvialFloorWeight > 0.5, tectonic bedrock attenuated by 1-w).
            {
                surfaceExplorer::SurfaceProcessReliefFields faultedPlainFields = flatPlainFields;
                faultedPlainFields.hasSurfaceHydrosphere = false;
                faultedPlainFields.deformation.crustalThicknessMeters = {26'000.0f, 26'000.0f, 26'000.0f};
                faultedPlainFields.deformation.maximumIncidentEdgeDamage = {0.90f, 0.90f, 0.90f};
                faultedPlainFields.deformation.deviatoricShearRatePerSecond = {1.8e-15f, 1.8e-15f, 1.8e-15f};
                faultedPlainFields.deformation.topographicGradientEast = {0.001f, 0.001f, 0.001f};
                faultedPlainFields.surfaceWind.windEastMetersPerSecond = {0.0f, 0.0f, 0.0f};
                faultedPlainFields.surfaceWind.windNorthMetersPerSecond = {0.0f, 0.0f, 0.0f};
                const std::array<float, 3U> faultDamage{0.90f, 0.90f, 0.90f};
                glm::dvec3 faultScarpDirection = cratonOrigin;
                surfaceExplorer::MultiscaleLandformEvaluation bestUnburied{};
                for (int row = -12; row <= 12; ++row) {
                    for (int column = -12; column <= 12; ++column) {
                        const glm::dvec3 direction = glm::normalize(surfaceExplorer::surfaceDirectionToWorld(
                            cratonExplorer, {static_cast<double>(column) * 250.0 / radiusMeters, 1.0,
                                             static_cast<double>(row) * 250.0 / radiusMeters}));
                        double elevation = 500.0;
                        const auto candidate = surfaceExplorer::applyMultiscaleLandformRelief(
                            surfaceExplorer::MultiscaleLandformReliefInputs{
                                .processFields = &faultedPlainFields,
                                .cellPlasticDamages = faultDamage,
                                .cellLiquidMassFractions = zeroLiquid,
                                .hydrosphere = nullptr,
                                .hasAuthoritativeSurfaceWater = false,
                                .vertexCellIndices = {0U, 1U, 2U},
                                .barycentricWeights = {0.34, 0.33, 0.33},
                                .surfaceDirectionUnit = direction,
                                .planetRadiusMeters = radiusMeters,
                                .planetSeed = 42U,
                                .surfaceTemperatureKelvin = 294.0,
                            },
                            elevation);
                        if (candidate.exposedBedrockBoost + candidate.fractureBrecciaWeight >
                            bestUnburied.exposedBedrockBoost + bestUnburied.fractureBrecciaWeight) {
                            bestUnburied = candidate;
                            faultScarpDirection = direction;
                        }
                    }
                }
                surfaceExplorer::SurfaceProcessReliefFields sandBuriedFaultFields = faultedPlainFields;
                sandBuriedFaultFields.aeolian.sandAccumulationPotential = {0.80f, 0.80f, 0.80f};
                double buriedElevation = 500.0;
                const auto buriedEvaluation = surfaceExplorer::applyMultiscaleLandformRelief(
                    surfaceExplorer::MultiscaleLandformReliefInputs{
                        .processFields = &sandBuriedFaultFields,
                        .cellPlasticDamages = faultDamage,
                        .cellLiquidMassFractions = zeroLiquid,
                        .hydrosphere = nullptr,
                        .hasAuthoritativeSurfaceWater = false,
                        .vertexCellIndices = {0U, 1U, 2U},
                        .barycentricWeights = {0.34, 0.33, 0.33},
                        .surfaceDirectionUnit = faultScarpDirection,
                        .planetRadiusMeters = radiusMeters,
                        .planetSeed = 42U,
                        .surfaceTemperatureKelvin = 294.0,
                    },
                    buriedElevation);

                surfaceExplorer::SurfaceProcessReliefFields aggradedFlankFields = faultedPlainFields;
                aggradedFlankFields.hasSurfaceHydrosphere = true;
                aggradedFlankFields.deformation.topographicGradientEast = {0.005f, 0.005f, 0.005f};
                aggradedFlankFields.drainage.budykoAridityIndex = {0.45f, 0.45f, 0.45f};
                aggradedFlankFields.drainage.runoffDischargeCubicMetersPerSecond = {350.0f, 350.0f, 350.0f};
                aggradedFlankFields.drainage.grossPrecipitationMetersPerSecond = {3.0e-8f, 3.0e-8f, 3.0e-8f};
                aggradedFlankFields.drainage.downhillFlowEast = {1.0f, 1.0f, 1.0f};
                aggradedFlankFields.cellDrainageAreaRatio = {5.0f, 5.0f, 5.0f};
                bool verifiedAggradedFlankOptics = false;
                float observedAlluvialFloor = 0.0f;
                float observedRiparianWetness = 0.0f;
                float observedAggradedBedrock = 1.0f;
                float observedTectonicBedrock = 0.0f;
                double observedAggradationWeight = 0.0;
                for (int row = -20; row <= 20 && !verifiedAggradedFlankOptics; ++row) {
                    for (int column = -20; column <= 20 && !verifiedAggradedFlankOptics; ++column) {
                        const glm::dvec3 direction = glm::normalize(surfaceExplorer::surfaceDirectionToWorld(
                            cratonExplorer, {static_cast<double>(column) * 300.0 / radiusMeters, 1.0,
                                             static_cast<double>(row) * 300.0 / radiusMeters}));
                        surfaceExplorer::SurfaceProcessPointSample resolvedProcess{};
                        double elevation = 1'600.0;
                        const auto evaluation = surfaceExplorer::applyMultiscaleLandformRelief(
                            surfaceExplorer::MultiscaleLandformReliefInputs{
                                .processFields = &aggradedFlankFields,
                                .cellPlasticDamages = faultDamage,
                                .cellLiquidMassFractions = zeroLiquid,
                                .hydrosphere = nullptr,
                                .hasAuthoritativeSurfaceWater = false,
                                .vertexCellIndices = {0U, 1U, 2U},
                                .barycentricWeights = {0.34, 0.33, 0.33},
                                .surfaceDirectionUnit = direction,
                                .planetRadiusMeters = radiusMeters,
                                .planetSeed = 42U,
                                .surfaceTemperatureKelvin = 288.0,
                            },
                            elevation, &resolvedProcess);
                        const auto tectonic =
                            surfaceExplorer::evaluateTectonicMountainRelief(surfaceExplorer::TectonicLandformQuery{
                                .unitDirection = direction,
                                .planetRadiusMeters = radiusMeters,
                                .planetSeed = 42U,
                                .macroElevationMeters = 1'600.0,
                                .elevationAboveWaterMeters = 1.0e6,
                                .surfaceTemperatureKelvin = 288.0,
                                .processSample = resolvedProcess,
                                .crustalThicknessMeters = 26'000.0,
                                .deviatoricShearRatePerSecond = 1.8e-15,
                                .principalStrikeEast = 1.0,
                                .principalStrikeNorth = 0.0,
                                .topographicGradientEast = 0.005,
                                .topographicGradientNorth = 0.0,
                            });
                        const double localRelief = tectonic.elevationDeltaMeters - tectonic.basinFloorOffsetMeters;
                        const auto fluvial =
                            surfaceExplorer::evaluateFluvialCanyonAndTalusRelief(surfaceExplorer::FluvialCanyonQuery{
                                .unitDirection = direction,
                                .planetRadiusMeters = radiusMeters,
                                .planetSeed = 42U,
                                .preFluvialElevationMeters = 1'600.0 + tectonic.elevationDeltaMeters,
                                .waterSurfaceElevationMeters = 0.0,
                                .hasNearbyWaterBaseLevel = false,
                                .preFluvialGradientEastNorth =
                                    glm::dvec2{0.005, 0.0} + tectonic.analyticalGradientEastNorth,
                                .downhillFlowEastNorth = {1.0, 0.0},
                                .surfaceTemperatureKelvin = 288.0,
                                .processSample = resolvedProcess,
                                .hasSurfaceHydrosphere = true,
                                .aggradableLocalTectonicMeters = localRelief,
                                .aggradableLocalTectonicGradientEastNorth = tectonic.analyticalGradientEastNorth,
                            });
                        if (glm::length(tectonic.analyticalGradientEastNorth) > 0.30 &&
                            tectonic.exposedBedrockBoost > 0.50f && tectonic.fractureBrecciaWeight > 0.50f &&
                            fluvial.appliedAggradationWeight > 0.50 && evaluation.canyonWallExposure == 0.0f) {
                            observedAlluvialFloor = evaluation.alluvialFloorWeight;
                            observedRiparianWetness = evaluation.riparianWetnessBoost;
                            observedAggradedBedrock = evaluation.exposedBedrockBoost;
                            observedTectonicBedrock = tectonic.exposedBedrockBoost;
                            observedAggradationWeight = fluvial.appliedAggradationWeight;
                            const float expectedFactor = static_cast<float>(1.0 - fluvial.appliedAggradationWeight);
                            verifiedAggradedFlankOptics = evaluation.alluvialFloorWeight > 0.50f &&
                                                          evaluation.riparianWetnessBoost > 0.50f &&
                                                          evaluation.exposedBedrockBoost <=
                                                              tectonic.exposedBedrockBoost * expectedFactor + 1.0e-5f &&
                                                          evaluation.fractureBrecciaWeight <=
                                                              tectonic.fractureBrecciaWeight * expectedFactor + 1.0e-5f;
                        }
                    }
                }
                std::printf(
                    "[multiscale-landform-k3-fix] opticalAttenuation burialBedrock=%.3f->%.3f "
                    "burialBreccia=%.3f->%.3f | aggradedFlank alluv=%.3f rip=%.3f bedrock=%.3f->%.3f (w=%.2f)\n",
                    static_cast<double>(bestUnburied.exposedBedrockBoost),
                    static_cast<double>(buriedEvaluation.exposedBedrockBoost),
                    static_cast<double>(bestUnburied.fractureBrecciaWeight),
                    static_cast<double>(buriedEvaluation.fractureBrecciaWeight),
                    static_cast<double>(observedAlluvialFloor), static_cast<double>(observedRiparianWetness),
                    static_cast<double>(observedTectonicBedrock), static_cast<double>(observedAggradedBedrock),
                    observedAggradationWeight);
                if (!(bestUnburied.exposedBedrockBoost > 0.60f) || !(bestUnburied.fractureBrecciaWeight > 0.60f) ||
                    !(buriedEvaluation.exposedBedrockBoost <= 0.15f * bestUnburied.exposedBedrockBoost + 1.0e-5f) ||
                    !(buriedEvaluation.fractureBrecciaWeight <= 0.15f * bestUnburied.fractureBrecciaWeight + 1.0e-5f) ||
                    !verifiedAggradedFlankOptics) {
                    std::fprintf(stderr,
                                 "[FAIL] MultiscaleLandformIntegrationTests: optical attenuation under burial or "
                                 "aggradation failed (verifiedAggraded=%d)\n",
                                 static_cast<int>(verifiedAggradedFlankOptics));
                    return false;
                }
            }

            // 8d. Curved T3A -> T3B Tier-3 gully gradient parity (localWallSlope in (0.16, 0.26), regionalSlope=0.004,
            //     strictly inside an active 320 m gully crease) AND nonzero Tier-3 320 m gully incision on a flat arid
            //     plateau canyon wall (regionalSlope=0.001, aridClimate=1.0).
            {
                const auto sampleGullyCreaseDistance = [&](const glm::dvec3& direction, std::uint64_t seed,
                                                           glm::dvec2 downhillFlow) noexcept -> double {
                    const auto tangentFrame =
                        surfaceExplorer::detail::fluvial::buildSphericalTangentFrame(direction, radiusMeters);
                    const glm::dvec3 worldMeters = tangentFrame.normalUnit * radiusMeters;
                    const surfaceExplorer::detail::fluvial::WarpedSpatialPoint worldPoint{
                        worldMeters, tangentFrame.eastUnit, tangentFrame.northUnit};
                    const auto warpBasis = surfaceExplorer::detail::fluvial::buildQuinticLatticeBasis(
                        worldMeters, surfaceExplorer::fluvialCanyon::inverseDomainWarpWavelength,
                        seed ^ surfaceExplorer::fluvialCanyon::warpSeedSalt);
                    const auto dipNoise =
                        surfaceExplorer::detail::fluvial::evaluateQuinticChannel(warpBasis, 0U, worldPoint);
                    const auto meander = surfaceExplorer::detail::fluvial::buildFluvialFlowMeanderFrame(
                        tangentFrame, worldPoint, warpBasis, dipNoise, downhillFlow);
                    const auto gullyNoise = surfaceExplorer::detail::fluvial::sampleQuinticNoise(
                        meander.warpedPoint, surfaceExplorer::fluvialCanyon::inverseGullyWavelength,
                        seed ^ surfaceExplorer::fluvialCanyon::gullySeedSalt);
                    return surfaceExplorer::detail::fluvial::evaluateCrease(
                               gullyNoise, surfaceExplorer::fluvialCanyon::gullyCreaseFloor,
                               surfaceExplorer::fluvialCanyon::inverseGullyHalfWidth)
                        .value;
                };

                surfaceExplorer::SurfaceProcessReliefFields curvedGullyFields = massifFields;
                curvedGullyFields.deformation.topographicGradientEast = {0.004f, 0.004f, 0.004f};
                curvedGullyFields.drainage.budykoAridityIndex = {2.8f, 2.8f, 2.8f};
                curvedGullyFields.drainage.equilibriumGlacierFraction = {0.0f, 0.0f, 0.0f};
                curvedGullyFields.drainage.runoffDischargeCubicMetersPerSecond = {500.0f, 500.0f, 500.0f};
                curvedGullyFields.drainage.grossPrecipitationMetersPerSecond = {2.0e-8f, 2.0e-8f, 2.0e-8f};
                glm::dvec3 curvedGullyProbeDirection = cratonOrigin;
                double curvedGullyProbeSlope = 0.0;
                double curvedGullyWallSlope = 0.0;
                double curvedGullyCreaseDistance = 10.0;
                bool foundCurvedGullyProbe = false;
                for (int row = -30; row <= 30 && !foundCurvedGullyProbe; ++row) {
                    for (int column = -30; column <= 30 && !foundCurvedGullyProbe; ++column) {
                        const glm::dvec3 direction = glm::normalize(surfaceExplorer::surfaceDirectionToWorld(
                            cratonExplorer, {static_cast<double>(column) * 200.0 / radiusMeters, 1.0,
                                             static_cast<double>(row) * 200.0 / radiusMeters}));
                        surfaceExplorer::SurfaceProcessPointSample resolvedProcess{};
                        double elevation = 2'000.0;
                        const auto evaluation = surfaceExplorer::applyMultiscaleLandformRelief(
                            surfaceExplorer::MultiscaleLandformReliefInputs{
                                .processFields = &curvedGullyFields,
                                .cellPlasticDamages = zeroDamage,
                                .cellLiquidMassFractions = zeroLiquid,
                                .hydrosphere = nullptr,
                                .hasAuthoritativeSurfaceWater = false,
                                .vertexCellIndices = {0U, 1U, 2U},
                                .barycentricWeights = {0.34, 0.33, 0.33},
                                .surfaceDirectionUnit = direction,
                                .planetRadiusMeters = radiusMeters,
                                .planetSeed = 42U,
                                .surfaceTemperatureKelvin = 294.0,
                            },
                            elevation, &resolvedProcess);
                        const auto tectonic =
                            surfaceExplorer::evaluateTectonicMountainRelief(surfaceExplorer::TectonicLandformQuery{
                                .unitDirection = direction,
                                .planetRadiusMeters = radiusMeters,
                                .planetSeed = 42U,
                                .macroElevationMeters = 2'000.0,
                                .elevationAboveWaterMeters = 1.0e6,
                                .surfaceTemperatureKelvin = 294.0,
                                .processSample = resolvedProcess,
                                .crustalThicknessMeters = 40'000.0,
                                .principalStrikeEast = 1.0,
                                .principalStrikeNorth = 0.0,
                                .topographicGradientEast = 0.004,
                                .topographicGradientNorth = 0.0,
                            });
                        const double wallSlope =
                            glm::length(glm::dvec2{0.004, 0.0} + tectonic.analyticalGradientEastNorth);
                        if (wallSlope > 0.16 && wallSlope < 0.26 && evaluation.canyonWallExposure > 0.25f) {
                            const double gullyDistance = sampleGullyCreaseDistance(direction, 42U, {1.0, 0.0});
                            if (gullyDistance < 0.65) {
                                curvedGullyProbeDirection = direction;
                                curvedGullyProbeSlope = evaluation.combinedSlopeMagnitude;
                                curvedGullyWallSlope = wallSlope;
                                curvedGullyCreaseDistance = gullyDistance;
                                foundCurvedGullyProbe = true;
                            }
                        }
                    }
                }
                if (!foundCurvedGullyProbe) {
                    std::fprintf(stderr,
                                 "[FAIL] MultiscaleLandformIntegrationTests: failed to find active curved T3A->T3B "
                                 "gully flank probe\n");
                    return false;
                }
                const auto curvedFrame =
                    surfaceExplorer::detail::buildSharedSphericalTangentFrame(curvedGullyProbeDirection, radiusMeters);
                const auto sampleCurvedGully = [&](double eastMeters, double northMeters) -> double {
                    double elevation = 2'000.0 + 0.004 * eastMeters;
                    static_cast<void>(surfaceExplorer::applyMultiscaleLandformRelief(
                        surfaceExplorer::MultiscaleLandformReliefInputs{
                            .processFields = &curvedGullyFields,
                            .cellPlasticDamages = zeroDamage,
                            .cellLiquidMassFractions = zeroLiquid,
                            .hydrosphere = nullptr,
                            .hasAuthoritativeSurfaceWater = false,
                            .vertexCellIndices = {0U, 1U, 2U},
                            .barycentricWeights = {0.34, 0.33, 0.33},
                            .surfaceDirectionUnit = glm::normalize(
                                curvedFrame.normalUnit + (eastMeters / radiusMeters) * curvedFrame.eastUnit +
                                (northMeters / radiusMeters) * curvedFrame.northUnit),
                            .planetRadiusMeters = radiusMeters,
                            .planetSeed = 42U,
                            .surfaceTemperatureKelvin = 294.0,
                        },
                        elevation));
                    return elevation;
                };
                const double curvedFiniteSlope =
                    std::hypot((sampleCurvedGully(0.05, 0.0) - sampleCurvedGully(-0.05, 0.0)) / 0.10,
                               (sampleCurvedGully(0.0, 0.05) - sampleCurvedGully(0.0, -0.05)) / 0.10);
                const double curvedGullySlopeError =
                    std::abs(curvedGullyProbeSlope - curvedFiniteSlope) / std::max(curvedFiniteSlope, 1.0e-3);

                // Flat arid plateau canyon wall (regionalSlope = 0.001, aridClimate = 1.0): verify active 320 m gully
                // incisions along the canyon wall contour (+/- 35 m notch) AND < 0.02% gradient parity.
                surfaceExplorer::FluvialCanyonQuery aridWallGullyQuery{};
                aridWallGullyQuery.planetRadiusMeters = radiusMeters;
                aridWallGullyQuery.planetSeed = 1337U;
                aridWallGullyQuery.preFluvialElevationMeters = 1'400.0;
                aridWallGullyQuery.waterSurfaceElevationMeters = 0.0;
                aridWallGullyQuery.hasNearbyWaterBaseLevel = false;
                aridWallGullyQuery.preFluvialGradientEastNorth = {0.001, 0.0};
                aridWallGullyQuery.downhillFlowEastNorth = {1.0, 0.0};
                aridWallGullyQuery.surfaceTemperatureKelvin = 296.0;
                aridWallGullyQuery.hasSurfaceHydrosphere = true;
                aridWallGullyQuery.processSample.macroSlopeMagnitude = 0.001f;
                aridWallGullyQuery.processSample.drainageAreaRatio = 5.0f;
                aridWallGullyQuery.processSample.budykoAridityIndex = 2.8f;
                aridWallGullyQuery.processSample.runoffDischargeCubicMetersPerSecond = 500.0f;
                aridWallGullyQuery.processSample.grossPrecipitationMetersPerSecond = 2.0e-8f;
                aridWallGullyQuery.processSample.felsicSilicateFraction = 0.78f;
                aridWallGullyQuery.processSample.brittleDamage = 0.25f;
                const auto plateauFrame =
                    surfaceExplorer::detail::buildSharedSphericalTangentFrame(cratonOrigin, radiusMeters);
                double maximumAlongWallGullyNotchMeters = 0.0;
                double bestGullyWallCreaseDistance = 10.0;
                surfaceExplorer::FluvialCanyonQuery bestGullyWallProbe{};
                for (int row = -24; row <= 24; ++row) {
                    for (int column = -24; column <= 24; ++column) {
                        aridWallGullyQuery.unitDirection = glm::normalize(
                            plateauFrame.normalUnit +
                            (static_cast<double>(column) * 160.0 / radiusMeters) * plateauFrame.eastUnit +
                            (static_cast<double>(row) * 160.0 / radiusMeters) * plateauFrame.northUnit);
                        const auto center = surfaceExplorer::evaluateFluvialCanyonAndTalusRelief(aridWallGullyQuery);
                        const double gradientNorm = glm::length(center.analyticalGradientEastNorth);
                        if (center.canyonWallExposure > 0.35f && gradientNorm > 0.35) {
                            const double gullyDistance =
                                sampleGullyCreaseDistance(aridWallGullyQuery.unitDirection, 1337U, {1.0, 0.0});
                            if (gullyDistance >= 0.45) {
                                continue;
                            }
                            const glm::dvec2 contourUnit = glm::dvec2{-center.analyticalGradientEastNorth.y,
                                                                      center.analyticalGradientEastNorth.x} /
                                                           gradientNorm;
                            const auto localFrame = surfaceExplorer::detail::buildSharedSphericalTangentFrame(
                                aridWallGullyQuery.unitDirection, radiusMeters);
                            const glm::dvec3 contourAxis =
                                contourUnit.x * localFrame.eastUnit + contourUnit.y * localFrame.northUnit;
                            auto plusQuery = aridWallGullyQuery;
                            auto minusQuery = aridWallGullyQuery;
                            plusQuery.unitDirection =
                                glm::normalize(localFrame.normalUnit + (35.0 / radiusMeters) * contourAxis);
                            minusQuery.unitDirection =
                                glm::normalize(localFrame.normalUnit - (35.0 / radiusMeters) * contourAxis);
                            const double neighborMean =
                                0.5 *
                                (surfaceExplorer::evaluateFluvialCanyonAndTalusRelief(plusQuery).elevationDeltaMeters +
                                 surfaceExplorer::evaluateFluvialCanyonAndTalusRelief(minusQuery).elevationDeltaMeters);
                            const double notchMeters = neighborMean - center.elevationDeltaMeters;
                            if (notchMeters > maximumAlongWallGullyNotchMeters) {
                                maximumAlongWallGullyNotchMeters = notchMeters;
                                bestGullyWallCreaseDistance = gullyDistance;
                                bestGullyWallProbe = aridWallGullyQuery;
                            }
                        }
                    }
                }
                const auto gullyWallCenter = surfaceExplorer::evaluateFluvialCanyonAndTalusRelief(bestGullyWallProbe);
                const auto gullyWallFrame = surfaceExplorer::detail::buildSharedSphericalTangentFrame(
                    bestGullyWallProbe.unitDirection, radiusMeters);
                const auto sampleGullyWall = [&](double eastMeters, double northMeters) -> double {
                    auto shifted = bestGullyWallProbe;
                    shifted.unitDirection = glm::normalize(gullyWallFrame.normalUnit +
                                                           (eastMeters / radiusMeters) * gullyWallFrame.eastUnit +
                                                           (northMeters / radiusMeters) * gullyWallFrame.northUnit);
                    shifted.preFluvialElevationMeters += 0.001 * eastMeters;
                    return surfaceExplorer::evaluateFluvialCanyonAndTalusRelief(shifted).elevationDeltaMeters;
                };
                const glm::dvec2 gullyWallFiniteGradient{
                    (sampleGullyWall(0.05, 0.0) - sampleGullyWall(-0.05, 0.0)) / 0.10,
                    (sampleGullyWall(0.0, 0.05) - sampleGullyWall(0.0, -0.05)) / 0.10};
                const double gullyWallGradientError =
                    glm::length(gullyWallCenter.analyticalGradientEastNorth - gullyWallFiniteGradient) /
                    std::max(glm::length(gullyWallFiniteGradient), 1.0e-3);
                std::printf("[multiscale-landform-k3-fix] curvedT3AGully wallSlope=%.3f gullyDist=%.3f "
                            "gradErr=%.5f%% | aridPlateauWallGully gullyDist=%.3f notch35m=%.2f m gradErr=%.5f%%\n",
                            curvedGullyWallSlope, curvedGullyCreaseDistance, curvedGullySlopeError * 100.0,
                            bestGullyWallCreaseDistance, maximumAlongWallGullyNotchMeters,
                            gullyWallGradientError * 100.0);
                if (!std::isfinite(curvedGullySlopeError) || !(curvedGullySlopeError < 2.0e-4) ||
                    !(bestGullyWallCreaseDistance < 0.45) || !(maximumAlongWallGullyNotchMeters > 1.0) ||
                    !std::isfinite(gullyWallGradientError) || !(gullyWallGradientError < 2.0e-4)) {
                    std::fprintf(
                        stderr,
                        "[FAIL] MultiscaleLandformIntegrationTests: Tier-3 gully gradient parity or arid "
                        "plateau canyon wall activation failed (curvedErr=%.5f%% notch35m=%.2f m wallErr=%.5f%%)\n",
                        curvedGullySlopeError * 100.0, maximumAlongWallGullyNotchMeters,
                        gullyWallGradientError * 100.0);
                    return false;
                }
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

        // Verify full applyMultiscaleLandformRelief exports preBenchSlopeMagnitude cleanly distinct from
        // combinedSlopeMagnitude on an active 55 m stratigraphic caprock bench riser.
        surfaceExplorer::SurfaceProcessReliefFields benchWallFields{};
        benchWallFields.valid = true;
        benchWallFields.hasAtmosphere = true;
        benchWallFields.hasSurfaceHydrosphere = false;
        benchWallFields.referenceBaseElevationMeters = 0.0;
        benchWallFields.deformation.felsicSilicateFraction = {0.85f, 0.85f, 0.85f};
        benchWallFields.deformation.crustalThicknessMeters = {35'000.0f, 35'000.0f, 35'000.0f};
        benchWallFields.deformation.signedConvergencePerSecond = {0.0f, 0.0f, 0.0f};
        benchWallFields.deformation.maximumIncidentEdgeDamage = {0.0f, 0.0f, 0.0f};
        benchWallFields.deformation.deviatoricShearRatePerSecond = {0.0f, 0.0f, 0.0f};
        benchWallFields.deformation.topographicGradientEast = {0.62f, 0.62f, 0.62f};
        benchWallFields.deformation.topographicGradientNorth = {0.0f, 0.0f, 0.0f};
        benchWallFields.deformation.principalStrikeEast = {1.0f, 1.0f, 1.0f};
        benchWallFields.deformation.principalStrikeNorth = {0.0f, 0.0f, 0.0f};
        benchWallFields.deformation.scarpPolarityCrossStrike = {0.0f, 0.0f, 0.0f};
        const std::array<float, 3U> benchWallZeroField{0.0f, 0.0f, 0.0f};
        double maximumRiserSlopeSpread = 0.0;
        for (int step = 0; step <= 55; ++step) {
            double benchWallElevationMeters = 2'000.0 + static_cast<double>(step);
            const auto benchWallEvaluation = surfaceExplorer::applyMultiscaleLandformRelief(
                surfaceExplorer::MultiscaleLandformReliefInputs{
                    .processFields = &benchWallFields,
                    .cellPlasticDamages = benchWallZeroField,
                    .cellLiquidMassFractions = benchWallZeroField,
                    .hydrosphere = nullptr,
                    .hasAuthoritativeSurfaceWater = false,
                    .vertexCellIndices = {0U, 1U, 2U},
                    .barycentricWeights = {0.34, 0.33, 0.33},
                    .surfaceDirectionUnit = alpineSite,
                    .planetRadiusMeters = radiusMeters,
                    .planetSeed = 42U,
                    .surfaceTemperatureKelvin = 260.0,
                },
                benchWallElevationMeters);
            if (benchWallEvaluation.applied && benchWallEvaluation.preBenchSlopeMagnitude >= 0.0) {
                maximumRiserSlopeSpread =
                    std::max(maximumRiserSlopeSpread,
                             benchWallEvaluation.combinedSlopeMagnitude - benchWallEvaluation.preBenchSlopeMagnitude);
            }
        }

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
        for (int step = 0; step <= 55; ++step) {
            const double wallElevationMeters = 2'000.0 + static_cast<double>(step);
            const surfaceExplorer::detail::fluvial::DualScalar benchDelta =
                surfaceExplorer::detail::fluvial::evaluateStratigraphicCaprockBenchDelta(
                    {1.0, {0.0, 0.0}}, {wallElevationMeters, {0.48, 0.0}}, {0.0, {0.0, 0.0}}, 0.0, false);
            const double combinedBenchSlope = glm::length(glm::dvec2{0.48, 0.0} + benchDelta.gradientEastNorth);
            maximumBenchSlope = std::max(maximumBenchSlope, combinedBenchSlope);

            auto fineQuery = benchSnowQuery;
            fineQuery.localElevationMeters = wallElevationMeters + benchDelta.value;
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
        std::printf("[multiscale-landform-m1f3] benchSnowAA elevGradInvariant=%d riserSpread=%.3f peakSlope=%.3f "
                    "fineSnow=[%.3f..%.3f](span=%.3f) coarseSnow=[%.3f..%.3f](span=%.4f) "
                    "steepCliffSnow=(%.3f,%.3f)\n",
                    elevationAndGradientInvariant ? 1 : 0, maximumRiserSlopeSpread, maximumBenchSlope,
                    static_cast<double>(minimumFineBenchSnow), static_cast<double>(maximumFineBenchSnow),
                    static_cast<double>(fineBenchSnowSpan), static_cast<double>(minimumCoarseBenchSnow),
                    static_cast<double>(maximumCoarseBenchSnow), static_cast<double>(coarseBenchSnowSpan),
                    static_cast<double>(steepCliffFineSample.opticalProperties.snowIceCover),
                    static_cast<double>(steepCliffCoarseSample.opticalProperties.snowIceCover));
        if (!elevationAndGradientInvariant || !(maximumRiserSlopeSpread > 0.10) || !(maximumBenchSlope > 0.74) ||
            !(fineBenchSnowSpan > 0.02f) || !(coarseBenchSnowSpan < 1.0e-5f) || !(minimumCoarseBenchSnow > 0.60f) ||
            steepCliffFineSample.opticalProperties.snowIceCover != 0.0f ||
            steepCliffCoarseSample.opticalProperties.snowIceCover != 0.0f) {
            std::fprintf(stderr,
                         "[FAIL] MultiscaleLandformIntegrationTests: Nyquist bench snow-shedding AA check failed "
                         "(invariant=%d riserSpread=%.3f peakSlope=%.3f fineSpan=%.3f coarseSpan=%.5f coarseMin=%.3f "
                         "steepCliff=(%.3f,%.3f))\n",
                         elevationAndGradientInvariant ? 1 : 0, maximumRiserSlopeSpread, maximumBenchSlope,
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
