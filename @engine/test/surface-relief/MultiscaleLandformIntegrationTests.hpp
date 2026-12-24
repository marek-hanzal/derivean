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

    // 3. Exact 4-sampler parity (< 1e-9 m) across alpine mountain, arid canyon, rocky sea cliff, sandy beach, and
    //    desert dune sites on committed earthSnapshot + verified Jolt collision mesh generation without craters/basalt.
    {
        const auto verifyFullSnapshotParity = [&](const char* label, const planetRun::Snapshot& snapshot,
                                                  const surfaceExplorer::PlanetarySurfaceRelief& planetary,
                                                  const surfaceExplorer::UnifiedAuthoritativeElevationSampler& unified,
                                                  const glm::dvec3& direction) -> bool {
            std::uint32_t hintPlanetary = surfaceExplorer::invalidDelaunayTriangleHint;
            std::uint32_t hintDual = surfaceExplorer::invalidDelaunayTriangleHint;
            std::uint32_t hintUnified = surfaceExplorer::invalidDelaunayTriangleHint;
            double planetaryElevation = 0.0;
            const auto planetarySample = surfaceExplorer::samplePlanetarySurfaceWithHint(
                planetary, direction, hintPlanetary, &planetaryElevation, nullptr, nullptr, false, nullptr, 0.25);
            const auto dualSample = surfaceExplorer::samplePlanetarySurfaceDualStageWithHint(
                planetary, direction, hintDual, surfaceExplorer::PlanetaryCascadeEvaluationMode::BaseOnly, true,
                nullptr, nullptr, false, nullptr, 0.25);
            glm::vec3 unifiedAlbedo{0.0f};
            const double unifiedElevation =
                unified.sampleElevationMeters(direction, hintUnified, nullptr, &unifiedAlbedo);
            const auto datum = surfaceExplorer::sampleAuthoritativeSurfaceDatum(
                snapshot, core::Vector3Double{direction.x, direction.y, direction.z});
            if (std::abs(planetaryElevation - dualSample.primaryElevationMeters) > 1.0e-12 ||
                std::abs(planetaryElevation - unifiedElevation) > 1.0e-9 ||
                std::abs(planetaryElevation - datum.elevationMeters) > 1.0e-9 ||
                glm::length(planetarySample.matteAlbedoRgb - unifiedAlbedo) > 1.0e-5f) {
                std::fprintf(stderr,
                             "[FAIL] MultiscaleLandformIntegrationTests: %s 4-sampler parity mismatch "
                             "(planetary=%.6f dual=%.6f unified=%.6f datum=%.6f albedoDiff=%.6f)\n",
                             label, planetaryElevation, dualSample.primaryElevationMeters, unifiedElevation,
                             datum.elevationMeters,
                             static_cast<double>(glm::length(planetarySample.matteAlbedoRgb - unifiedAlbedo)));
                return false;
            }
            return true;
        };

        // Locate representative alpine, inland/canyon, coastal, and deep-ocean probe directions on earthSnapshot.
        glm::dvec3 alpineProbe = glm::normalize(glm::dvec3{0.28, 0.72, 0.63});
        glm::dvec3 canyonProbe = glm::normalize(glm::dvec3{0.85, 0.05, 0.52});
        glm::dvec3 coastProbe = glm::normalize(glm::dvec3{0.0, 0.35, 0.93});
        glm::dvec3 beachProbe = glm::normalize(glm::dvec3{0.0, -0.25, 0.96});
        glm::dvec3 duneProbe = glm::normalize(glm::dvec3{0.92, -0.15, -0.36});
        if (!verifyFullSnapshotParity("alpine-mountain", earthSnapshot, *earthRelief->planetaryCells, unifiedSampler,
                                      alpineProbe) ||
            !verifyFullSnapshotParity("inland-canyon", earthSnapshot, *earthRelief->planetaryCells, unifiedSampler,
                                      canyonProbe) ||
            !verifyFullSnapshotParity("sea-cliff-coast", earthSnapshot, *earthRelief->planetaryCells, unifiedSampler,
                                      coastProbe) ||
            !verifyFullSnapshotParity("sandy-beach-coast", earthSnapshot, *earthRelief->planetaryCells, unifiedSampler,
                                      beachProbe) ||
            !verifyFullSnapshotParity("desert-dune", earthSnapshot, *earthRelief->planetaryCells, unifiedSampler,
                                      duneProbe)) {
            return false;
        }

        // Jolt collision on crater-free, basalt-free felsic alpine terrain must NOT collapse to uniform flat column.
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

    // 4. Steep cold alpine snow shedding (slope > 1.2 bare dark granite vs flat cold ledge white snow), coupled
    //    optics channels (riparian wetness, talus grain, lithology-matched felsic vs mafic sand), and slope check.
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

        // Direct landform-coupled geological optics verification: talus grain, riparian wetness, felsic vs mafic sand.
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

        if (!(talusSample.opticalProperties.mineralGrainScale > 0.85f) ||
            !(riparianSample.opticalProperties.wetness > 0.55f) ||
            !(riparianSample.opticalProperties.roughness < 0.50f) || !(felsicDuneSample.matteAlbedoRgb.r > 0.35f) ||
            !(maficDuneSample.matteAlbedoRgb.r < 0.15f) ||
            !(felsicDuneSample.opticalProperties.mineralGrainScale < 0.15f) ||
            !(maficDuneSample.opticalProperties.mineralGrainScale < 0.15f)) {
            std::fprintf(stderr,
                         "[FAIL] MultiscaleLandformIntegrationTests: landform optics feedback invalid "
                         "(talusGrain=%.2f ripWet=%.2f ripRough=%.2f felsicSandR=%.2f maficSandR=%.2f)\n",
                         talusSample.opticalProperties.mineralGrainScale, riparianSample.opticalProperties.wetness,
                         riparianSample.opticalProperties.roughness, felsicDuneSample.matteAlbedoRgb.r,
                         maficDuneSample.matteAlbedoRgb.r);
            return false;
        }
    }

    // 5. Exact 0.0 m guards on molten, deep abyssal ocean (> 510 m), and synthetic !processFields.valid controls +
    //    verified < 15 ns/sample deep abyssal early-out speed benchmark!
    {
        const auto& planetary = *earthRelief->planetaryCells;
        const std::array<double, 3U> weights{0.40, 0.35, 0.25};

        // Find an all-deep-abyssal triangle (all 3 corners depth = 2200 m).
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
        };
        const auto abyssalEval = surfaceExplorer::applyMultiscaleLandformRelief(abyssalInputs, abyssalElevation);

        auto moltenInputs = abyssalInputs;
        moltenInputs.hasAuthoritativeSurfaceWater = false;
        moltenInputs.surfaceTemperatureKelvin = 1'350.0;
        double moltenElevation = 1'500.0;
        const auto moltenEval = surfaceExplorer::applyMultiscaleLandformRelief(moltenInputs, moltenElevation);

        surfaceExplorer::SurfaceProcessReliefFields invalidProcessFields{};
        invalidProcessFields.valid = false;
        auto syntheticInputs = moltenInputs;
        syntheticInputs.processFields = &invalidProcessFields;
        syntheticInputs.surfaceTemperatureKelvin = 285.0;
        double syntheticElevation = 1'500.0;
        const auto syntheticEval = surfaceExplorer::applyMultiscaleLandformRelief(syntheticInputs, syntheticElevation);

        if (abyssalEval.applied || abyssalEval.elevationDeltaMeters != 0.0 || abyssalElevation != -2'200.0 ||
            moltenEval.applied || moltenEval.elevationDeltaMeters != 0.0 || moltenElevation != 1'500.0 ||
            syntheticEval.applied || syntheticEval.elevationDeltaMeters != 0.0 || syntheticElevation != 1'500.0) {
            std::fprintf(stderr, "[FAIL] MultiscaleLandformIntegrationTests: exact 0.0 m early-out guard failed\n");
            return false;
        }

        // Benchmark deep abyssal seabed early-out (< 15 ns/sample over 200,000 samples).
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
        if (!(nanosecondsPerSample < 15.0)) {
            std::fprintf(stderr,
                         "[FAIL] MultiscaleLandformIntegrationTests: deep abyssal early-out exceeded 15 ns (%.2f ns)\n",
                         nanosecondsPerSample);
            return false;
        }
    }

    return true;
}

} // namespace derivean::engine::test
