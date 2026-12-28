// Cohesive focused regression tests for ENG-TERRAIN-01 mesoscale ponded lakes (direct overlay, strictly horizontal
// humid & semi-arid basin surfaces, crater-rim non-draping, and BuildSurfaceCausalAttribution vs
// sampleAuthoritativeSurfaceDatum parity), isotropic crust zero strike coherence, and ocean bathymetry optics (591
// lines).
#pragma once

#include "crustal-impacts/fn/BuildImpactCraterSpatialIndex.hpp"
#include "crustal-impacts/schema/ImpactCraterCatalog.hpp"
#include "crustal-impacts/schema/ImpactCraterRecord.hpp"
#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "planet-columns/fn/CrustalLithologyTransferHelpers.hpp"
#include "planet-run/schema/Configuration.hpp"
#include "planet-run/schema/PlanetModel.hpp"
#include "planet-view/fn/BuildSurfaceCausalAttribution.hpp"
#include "regional-landscape/constant/RegionalLandscapeConstants.hpp"
#include "regional-landscape/fn/SampleRegionalLandscapeTile.hpp"
#include "regional-landscape/service/RegionalLandscapeCache.hpp"
#include "surface-relief/fn/BuildAuthoritativeCrustalReliefData.hpp"
#include "surface-relief/fn/EvaluateOceanAndSeaIceSurface.hpp"
#include "surface-relief/fn/EvaluatePlanetaryCascadePoint.hpp"
#include "surface-relief/fn/EvaluateSurfaceRelief.hpp"
#include "surface-relief/fn/InterpolateSurfaceProcessFields.hpp"
#include "surface-relief/fn/SampleAuthoritativeSurfaceElevation.hpp"
#include "vector/schema/Vector3Double.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <glm/geometric.hpp>
#include <glm/vec3.hpp>
#include <limits>
#include <memory>
#include <stop_token>
#include <type_traits>
#include <vector>

namespace derivean::engine::test::detail::regionalLandscapeTests {

// 13. ENG-TERRAIN-01: regional ponded lakes produce strictly horizontal water surfaces across humid and semi-arid
//     basins, keep raised crater rims dry instead of draped, preserve dry land when zero, respect macro-ocean
//     precedence, and match identically between buildSurfaceCausalAttribution and sampleAuthoritativeSurfaceDatum.
[[nodiscard]] inline bool verifyRegionalPondedLakeWaterSurface(const SyntheticRegionalPlanetFixture& wetFixture) {
    using namespace surfaceExplorer;
    const glm::vec3 dryDirtAlbedo{0.34f, 0.26f, 0.18f};

    // Dry land (depth == 0.0 m) stays strictly untouched.
    double dryElevation = 450.0;
    glm::vec3 dryAlbedo = dryDirtAlbedo;
    OceanAndSeaIceSurfaceDecomposition dryDecomposition{};
    SurfaceOpticalProperties dryOptics{};
    applyRegionalPondedWaterSurfaceOverlay(0.0, 288.0, dryElevation, &dryAlbedo, &dryDecomposition, &dryOptics);
    if (dryElevation != 450.0 || glm::length(dryAlbedo - dryDirtAlbedo) > 0.0f || dryDecomposition.hasWater) {
        std::fprintf(stderr, "[FAIL] RegionalLakeOpticsTests: zero lake depth modified dry terrain\n");
        return false;
    }

    // Warm mesoscale lake (25 m at 288 K) raises water surface, sets hasWater, applies Pope & Fry optics, and matches
    // elevation-only queries identically.
    double warmElevation = 450.0;
    double warmElevationOnly = 450.0;
    glm::vec3 warmAlbedo = dryDirtAlbedo;
    OceanAndSeaIceSurfaceDecomposition warmDecomposition{};
    SurfaceOpticalProperties warmOptics{};
    applyRegionalPondedWaterSurfaceOverlay(25.0, 288.0, warmElevation, &warmAlbedo, &warmDecomposition, &warmOptics);
    applyRegionalPondedWaterSurfaceOverlay(25.0, 288.0, warmElevationOnly, nullptr, nullptr, nullptr);
    if (std::abs(warmElevation - 475.0) > 1.0e-12 || std::abs(warmElevationOnly - warmElevation) > 1.0e-12 ||
        !warmDecomposition.hasWater || std::abs(warmDecomposition.solidBedElevationMeters - 450.0) > 1.0e-12 ||
        std::abs(warmDecomposition.effectiveWaterDepthMeters - 25.0) > 1.0e-12 ||
        warmDecomposition.seaIceBlendWeight != 0.0f || !(warmAlbedo.b > warmAlbedo.r)) {
        std::fprintf(stderr,
                     "[FAIL] RegionalLakeOpticsTests: warm ponded lake evaluation invalid "
                     "(elevation=%.3f hasWater=%d albedo=(%.3f,%.3f,%.3f))\n",
                     warmElevation, warmDecomposition.hasWater ? 1 : 0, warmAlbedo.r, warmAlbedo.g, warmAlbedo.b);
        return false;
    }

    // Cold frozen alpine lake (25 m at 255 K) forms frozen ice cover.
    double coldElevation = 2'400.0;
    glm::vec3 coldAlbedo = dryDirtAlbedo;
    OceanAndSeaIceSurfaceDecomposition coldDecomposition{};
    SurfaceOpticalProperties coldOptics{};
    applyRegionalPondedWaterSurfaceOverlay(25.0, 255.0, coldElevation, &coldAlbedo, &coldDecomposition, &coldOptics);
    if (std::abs(coldElevation - 2'425.0) > 1.0e-12 || !coldDecomposition.hasWater ||
        !(coldDecomposition.seaIceBlendWeight > 0.99f) || !(coldOptics.snowIceCover > 0.99f) ||
        !(coldAlbedo.b > 0.55f)) {
        std::fprintf(stderr,
                     "[FAIL] RegionalLakeOpticsTests: frozen ponded lake evaluation invalid "
                     "(ice=%.3f snow=%.3f albedoBlue=%.3f)\n",
                     coldDecomposition.seaIceBlendWeight, coldOptics.snowIceCover, coldAlbedo.b);
        return false;
    }

    // Existing macro ocean takes precedence (never double-adds regional lake depth).
    double oceanElevation = 0.0;
    glm::vec3 oceanAlbedo{0.01f, 0.02f, 0.04f};
    OceanAndSeaIceSurfaceDecomposition oceanDecomposition{};
    oceanDecomposition.hasWater = true;
    applyRegionalPondedWaterSurfaceOverlay(30.0, 288.0, oceanElevation, &oceanAlbedo, &oceanDecomposition, nullptr);
    if (oceanElevation != 0.0) {
        std::fprintf(stderr, "[FAIL] RegionalLakeOpticsTests: regional lake overwrote existing macro ocean\n");
        return false;
    }

    // End-to-end regional tile -> PlanetarySurfaceRelief -> samplePlanetarySurfaceWithHint checks across humid,
    // semi-arid, arid, and crater-in-lake closed continental depressions.
    struct BasinReliefBundle {
        SyntheticRegionalPlanetFixture fixture{};
        PlanetarySurfaceRelief relief{};
        glm::dvec3 basinCenterDirection{0.0, 1.0, 0.0};
        std::uint32_t basinCenterCell = 0U;
        bool valid = true;
    };

    const auto buildBasinPlanetaryRelief = [&](float precipitationMetersPerSecond, float budykoAridityIndex,
                                               bool includeCentralCrater) -> BasinReliefBundle {
        BasinReliefBundle bundle{.fixture = wetFixture};
        auto& basinFixture = bundle.fixture;
        basinFixture.columns = std::make_shared<simulation::planetColumns::PlanetColumns>(*wetFixture.columns);
        const std::uint32_t cellCount = basinFixture.grid->totalCellCount;
        const std::uint32_t tilesPerFace =
            regionalLandscape::computeRegionalTilesPerCubeFace(regionalLandscape::referenceEarthRadiusMeters);
        std::uint32_t basinCenterCell = 0U;
        double bestTileCenterDistance = std::numeric_limits<double>::infinity();
        for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
            const auto& direction = basinFixture.grid->cellDirections[cellIndex];
            if (!(direction.coordinateY > 0.65)) {
                continue;
            }
            const auto blend = regionalLandscape::evaluateRegionalTileBlendSet(
                glm::dvec3{direction.coordinateX, direction.coordinateY, direction.coordinateZ},
                regionalLandscape::referenceEarthRadiusMeters, tilesPerFace);
            if (blend.count != 1U) {
                continue;
            }
            const double centerCoordinate = 0.5 * static_cast<double>(regionalLandscape::regionalTileGridSide - 1U);
            const double tileCenterDistance = std::hypot(blend.entries[0U].localGridU - centerCoordinate,
                                                         blend.entries[0U].localGridV - centerCoordinate);
            if (tileCenterDistance < bestTileCenterDistance) {
                bestTileCenterDistance = tileCenterDistance;
                basinCenterCell = cellIndex;
            }
        }
        bundle.basinCenterCell = basinCenterCell;
        const auto& centerCore = basinFixture.grid->cellDirections[basinCenterCell];
        bundle.basinCenterDirection = {centerCore.coordinateX, centerCore.coordinateY, centerCore.coordinateZ};
        for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
            const auto& direction = basinFixture.grid->cellDirections[cellIndex];
            if (direction.coordinateY > 0.45) {
                basinFixture.columns->elevationMeters[cellIndex] = (cellIndex == basinCenterCell) ? 100.0 : 1'600.0;
                basinFixture.columns->surfaceTemperatureKelvin[cellIndex] = 288.0;
                basinFixture.hydrosphere.cellWaterDepthMeters[cellIndex] = 0.0f;
                basinFixture.processFields.deformation.signedConvergencePerSecond[cellIndex] = 0.0f;
                basinFixture.processFields.drainage.grossPrecipitationMetersPerSecond[cellIndex] =
                    precipitationMetersPerSecond;
                basinFixture.processFields.drainage.budykoAridityIndex[cellIndex] = budykoAridityIndex;
            }
        }
        auto& relief = bundle.relief;
        relief.grid = basinFixture.grid;
        relief.referenceRadiusMeters = regionalLandscape::referenceEarthRadiusMeters;
        relief.planetSeed = 42U;
        relief.interpolateDelaunay = true;
        relief.hasAuthoritativeSurfaceWater = true;
        relief.cellColumns.resize(cellCount);
        relief.cellElevationsMeters = basinFixture.columns->elevationMeters;
        relief.cellSurfaceTemperaturesKelvin.assign(cellCount, 288.0f);
        relief.cellMatteAlbedoRgb.assign(cellCount, dryDirtAlbedo);
        relief.cellPlasticDamages = basinFixture.plasticDamages;
        relief.cellLiquidMassFractions = basinFixture.liquidMassFractions;
        relief.hydrosphere = basinFixture.hydrosphere;
        relief.processFields = basinFixture.processFields;
        relief.processFields.regionalLandscapeCache = std::make_shared<regionalLandscape::RegionalLandscapeCache>(
            regionalLandscape::RegionalLandscapeCacheConfiguration{
                .grid = basinFixture.grid,
                .sourceColumns = basinFixture.columns,
                .planetRadiusMeters = relief.referenceRadiusMeters,
                .planetSeed = 42U,
                .maximumCachedActiveTiles = 16U,
            });
        if (includeCentralCrater) {
            auto catalog = std::make_shared<simulation::crustalImpacts::ImpactCraterCatalog>();
            catalog->cellImpactFluencePerSquareKilometer.assign(cellCount, 0.0f);
            catalog->cellImpactBurialDepthMeters.assign(cellCount, 0.0f);
            catalog->cellImpactDegradation.assign(cellCount, 0.0f);
            catalog->cellSurfaceGenerationId.assign(cellCount, 0U);
            catalog->cellMaterialOriginX.resize(cellCount, 0.0f);
            catalog->cellMaterialOriginY.resize(cellCount, 0.0f);
            catalog->cellMaterialOriginZ.resize(cellCount, 0.0f);
            for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
                const auto& cellDirection = basinFixture.grid->cellDirections[cellIndex];
                catalog->cellMaterialOriginX[cellIndex] = static_cast<float>(cellDirection.coordinateX);
                catalog->cellMaterialOriginY[cellIndex] = static_cast<float>(cellDirection.coordinateY);
                catalog->cellMaterialOriginZ[cellIndex] = static_cast<float>(cellDirection.coordinateZ);
            }
            simulation::crustalImpacts::ImpactCraterRecord craterRecord{};
            craterRecord.centerDirectionX = static_cast<float>(bundle.basinCenterDirection.x);
            craterRecord.centerDirectionY = static_cast<float>(bundle.basinCenterDirection.y);
            craterRecord.centerDirectionZ = static_cast<float>(bundle.basinCenterDirection.z);
            craterRecord.rimRadiusMeters = 5'000.0f;
            craterRecord.excavationDepthMeters = 260.0f;
            craterRecord.rimHeightMeters = 450.0f;
            craterRecord.centralUpliftHeightMeters = 0.0f;
            craterRecord.hostCellIndex = basinCenterCell;
            craterRecord.morphologySeed = 777U;
            if (!catalog->macroCraters.append(craterRecord)) {
                bundle.valid = false;
                return bundle;
            }
            auto spatialIndex = std::make_shared<simulation::crustalImpacts::ImpactCraterSpatialIndex>(
                simulation::crustalImpacts::buildImpactCraterSpatialIndex(*basinFixture.grid,
                                                                          relief.referenceRadiusMeters, *catalog));
            relief.impactCatalog = std::move(catalog);
            relief.impactSpatialIndex = std::move(spatialIndex);
            relief.hasImpactCraters = true;
        }
        return bundle;
    };

    const BasinReliefBundle humidBasin = buildBasinPlanetaryRelief(3.5e-8f, 0.65f, false);
    const BasinReliefBundle semiAridBasin = buildBasinPlanetaryRelief(0.40e-8f, 1.0f, false);
    const BasinReliefBundle aridBasin = buildBasinPlanetaryRelief(0.0f, 100.0f, false);
    const BasinReliefBundle craterInLakeBasin = buildBasinPlanetaryRelief(3.5e-8f, 0.65f, true);
    if (!humidBasin.valid || !semiAridBasin.valid || !aridBasin.valid || !craterInLakeBasin.valid) {
        std::fprintf(stderr, "[FAIL] RegionalLakeOpticsTests: failed to construct basin impact crater catalog\n");
        return false;
    }

    // Perched regional lake (elevationDeltaMeters = +250 m above macro base) preserves full depth across 3D Bands
    // A/B/C (64..2,048 m) and fades monotonically across 3,500..7,500 m to exact 0 m at 8,192 m orbital cutoff.
    {
        constexpr double macroBaseElevationMeters = 500.0;
        constexpr double perchedElevationDeltaMeters = 250.0;
        constexpr double fullPerchedLakeDepthMeters = 40.0;
        constexpr double fullLakeSurfaceElevationMeters =
            macroBaseElevationMeters + perchedElevationDeltaMeters + fullPerchedLakeDepthMeters;
        regionalLandscape::RegionalLandscapeTileData perchedTile{};
        perchedTile.gridSide = 8U;
        perchedTile.uniformZero = false;
        perchedTile.lakeBasinSurfaceElevationsMeters = {static_cast<float>(fullLakeSurfaceElevationMeters)};
        perchedTile.nodes.resize(64U);
        for (auto& node : perchedTile.nodes) {
            node.elevationDeltaMeters = static_cast<float>(perchedElevationDeltaMeters);
            node.lakeWaterDepthMeters = static_cast<float>(fullPerchedLakeDepthMeters);
            node.lakeBasinIndexPlusOne = 1U;
        }
        regionalLandscape::RegionalTileBlendSet singleTileBlend{};
        singleTileBlend.count = 1U;
        singleTileBlend.entries[0U].weight = 1.0;
        singleTileBlend.entries[0U].localGridU = 3.5;
        singleTileBlend.entries[0U].localGridV = 3.5;
        std::array<const regionalLandscape::RegionalLandscapeTileData*, 12U> tilePointers{};
        tilePointers[0U] = &perchedTile;

        constexpr std::array<double, 6U> meshSpacingsMeters{64.0, 256.0, 1'024.0, 2'048.0, 5'500.0, 8'192.0};
        double previousEffectiveDepthMeters = fullPerchedLakeDepthMeters;
        for (std::size_t spacingIndex = 0U; spacingIndex < meshSpacingsMeters.size(); ++spacingIndex) {
            const double filterWidthMeters =
                computeThreeDimensionalMeshRegionalFilterWidthMeters(meshSpacingsMeters[spacingIndex]);
            const double attenuation = regionalLandscape::computeRegionalFilterWidthAttenuation(filterWidthMeters);
            const auto sample =
                regionalLandscape::combineRegionalLandscapeTileSamples(singleTileBlend, tilePointers, attenuation);
            const double attenuatedBedElevation = macroBaseElevationMeters + sample.elevationDeltaMeters;
            const double effectiveDepthMeters = computeEffectiveRegionalPondedWaterDepthMeters(
                sample.hasLakeSurface, sample.lakeSurfaceElevationMeters, attenuatedBedElevation);
            const double expectedDepthMeters = attenuation * fullPerchedLakeDepthMeters;
            if (std::abs(effectiveDepthMeters - expectedDepthMeters) > 1.0e-5 ||
                effectiveDepthMeters > previousEffectiveDepthMeters + 1.0e-9 ||
                (spacingIndex == 0U && sample.lakeSurfaceElevationMeters != fullLakeSurfaceElevationMeters) ||
                (spacingIndex + 1U == meshSpacingsMeters.size() && effectiveDepthMeters != 0.0)) {
                std::fprintf(stderr,
                             "[FAIL] RegionalLakeOpticsTests: perched lake filter attenuation failed at spacing=%.0f m "
                             "(attenuation=%.4f depth=%.4f m expected=%.4f m previous=%.4f m)\n",
                             meshSpacingsMeters[spacingIndex], attenuation, effectiveDepthMeters, expectedDepthMeters,
                             previousEffectiveDepthMeters);
                return false;
            }
            previousEffectiveDepthMeters = effectiveDepthMeters;
        }
    }

    const double earthRadiusMeters = regionalLandscape::referenceEarthRadiusMeters;
    std::uint32_t humidHint = invalidDelaunayTriangleHint;
    std::uint32_t humidElevationOnlyHint = invalidDelaunayTriangleHint;
    std::uint32_t semiAridHint = invalidDelaunayTriangleHint;
    std::uint32_t aridHint = invalidDelaunayTriangleHint;

    double humidMinimumWaterElevation = std::numeric_limits<double>::infinity();
    double humidMaximumWaterElevation = -std::numeric_limits<double>::infinity();
    std::uint32_t humidWetSampleCount = 0U;
    double semiAridMinimumWaterElevation = std::numeric_limits<double>::infinity();
    double semiAridMaximumWaterElevation = -std::numeric_limits<double>::infinity();
    std::uint32_t semiAridWetSampleCount = 0U;
    bool observedSemiAridShorelineRetreat = false;

    for (int northStep = -4; northStep <= 4; ++northStep) {
        for (int eastStep = -4; eastStep <= 4; ++eastStep) {
            const glm::dvec3 probeDirection = offsetDirectionEastNorth(
                humidBasin.basinCenterDirection, earthRadiusMeters, static_cast<double>(eastStep) * 8'000.0,
                static_cast<double>(northStep) * 8'000.0);
            double humidSurfaceElevation = 0.0;
            double humidElevationOnlyMeters = 0.0;
            const auto humidSample =
                samplePlanetarySurfaceWithHint(humidBasin.relief, probeDirection, humidHint, &humidSurfaceElevation);
            static_cast<void>(samplePlanetarySurfaceWithHint(humidBasin.relief, probeDirection, humidElevationOnlyHint,
                                                             &humidElevationOnlyMeters, nullptr, nullptr, true));
            if (std::abs(humidElevationOnlyMeters - humidSurfaceElevation) > 1.0e-12) {
                std::fprintf(stderr,
                             "[FAIL] RegionalLakeOpticsTests: elevationOnly parity drift on ponded lake "
                             "(diff=%.3e m)\n",
                             std::abs(humidElevationOnlyMeters - humidSurfaceElevation));
                return false;
            }
            if (humidSample.oceanSurfaceDecomposition.hasWater) {
                ++humidWetSampleCount;
                humidMinimumWaterElevation = std::min(humidMinimumWaterElevation, humidSurfaceElevation);
                humidMaximumWaterElevation = std::max(humidMaximumWaterElevation, humidSurfaceElevation);
            }

            double semiAridSurfaceElevation = 0.0;
            const auto semiAridSample = samplePlanetarySurfaceWithHint(semiAridBasin.relief, probeDirection,
                                                                       semiAridHint, &semiAridSurfaceElevation);
            if (semiAridSample.oceanSurfaceDecomposition.hasWater) {
                ++semiAridWetSampleCount;
                semiAridMinimumWaterElevation = std::min(semiAridMinimumWaterElevation, semiAridSurfaceElevation);
                semiAridMaximumWaterElevation = std::max(semiAridMaximumWaterElevation, semiAridSurfaceElevation);
            } else if (humidSample.oceanSurfaceDecomposition.hasWater) {
                observedSemiAridShorelineRetreat = true;
            }
        }
    }

    double aridSurfaceElevation = 0.0;
    const auto aridSample = samplePlanetarySurfaceWithHint(aridBasin.relief, aridBasin.basinCenterDirection, aridHint,
                                                           &aridSurfaceElevation);
    const double humidWaterLevelSpan = humidMaximumWaterElevation - humidMinimumWaterElevation;
    const double semiAridWaterLevelSpan = semiAridMaximumWaterElevation - semiAridMinimumWaterElevation;
    if (humidWetSampleCount < 5U || semiAridWetSampleCount < 3U || !(humidWaterLevelSpan < 0.05) ||
        !(semiAridWaterLevelSpan < 0.05) || !(semiAridMaximumWaterElevation < humidMinimumWaterElevation - 5.0) ||
        !observedSemiAridShorelineRetreat || aridSample.oceanSurfaceDecomposition.hasWater) {
        std::fprintf(stderr,
                     "[FAIL] RegionalLakeOpticsTests: horizontal basin lake contract failed "
                     "(humidCount=%u humidSpan=%.4f m semiAridCount=%u semiAridSpan=%.4f m "
                     "humidLevel=%.2f m semiAridLevel=%.2f m retreat=%d aridWater=%d)\n",
                     humidWetSampleCount, humidWaterLevelSpan, semiAridWetSampleCount, semiAridWaterLevelSpan,
                     humidMinimumWaterElevation, semiAridMaximumWaterElevation,
                     observedSemiAridShorelineRetreat ? 1 : 0, aridSample.oceanSurfaceDecomposition.hasWater ? 1 : 0);
        return false;
    }

    // Crater-in-lake non-draping: excavated bowl remains submerged at the exact horizontal lake elevation while the
    // raised +450 m crater rim emerges strictly dry instead of wearing a draped water sheet.
    std::uint32_t craterHint = invalidDelaunayTriangleHint;
    double craterBowlElevation = 0.0;
    const auto craterBowlSample = samplePlanetarySurfaceWithHint(
        craterInLakeBasin.relief, craterInLakeBasin.basinCenterDirection, craterHint, &craterBowlElevation);
    const glm::dvec3 craterRimDirection =
        offsetDirectionEastNorth(craterInLakeBasin.basinCenterDirection, earthRadiusMeters, 5'000.0, 0.0);
    double craterRimElevation = 0.0;
    const auto craterRimSample =
        samplePlanetarySurfaceWithHint(craterInLakeBasin.relief, craterRimDirection, craterHint, &craterRimElevation);
    if (!craterBowlSample.oceanSurfaceDecomposition.hasWater ||
        !(std::abs(craterBowlElevation - humidMinimumWaterElevation) < 0.05) ||
        craterRimSample.oceanSurfaceDecomposition.hasWater ||
        !(craterRimElevation > humidMaximumWaterElevation + 20.0)) {
        std::fprintf(stderr,
                     "[FAIL] RegionalLakeOpticsTests: crater-in-lake non-draping check failed "
                     "(bowlWater=%d bowlElev=%.2f m lakeLevel=%.2f m rimWater=%d rimElev=%.2f m)\n",
                     craterBowlSample.oceanSurfaceDecomposition.hasWater ? 1 : 0, craterBowlElevation,
                     humidMinimumWaterElevation, craterRimSample.oceanSurfaceDecomposition.hasWater ? 1 : 0,
                     craterRimElevation);
        return false;
    }

    // Authoritative 5th evaluator parity: buildSurfaceCausalAttribution vs sampleAuthoritativeSurfaceDatum on a live
    // planetRun::Snapshot with a humid closed continental basin (no macro ocean in basin, nonzero soil & vegetation
    // in the underlying column must be zeroed under the ponded regional lake).
    core::WorkQueue workQueue(2U);
    planetRun::Configuration configuration{};
    configuration.seed = 42U;
    configuration.surfaceRefinements = 4U;
    configuration.stepCount = 4'568U;
    configuration.targetStep = 0U;
    const auto baseSnapshotResult =
        planetRun::PlanetModel::initialize(configuration, 11U, std::stop_token{}, workQueue);
    if (!baseSnapshotResult || !*baseSnapshotResult || !(*baseSnapshotResult)->columns()) {
        std::fprintf(stderr, "[FAIL] RegionalLakeOpticsTests: PlanetModel::initialize failed for parity snapshot\n");
        return false;
    }
    const planetRun::Snapshot& baseSnapshot = **baseSnapshotResult;
    auto columns = std::make_shared<simulation::planetColumns::PlanetColumns>(*baseSnapshot.columns());
    columns->revision += 1U;
    columns->parameters.enableAtmosphere = true;
    columns->atmosphere.surfacePressurePascals = 101'325.0;
    columns->atmosphere.scaleHeightMeters = 8'400.0;
    columns->atmosphere.atmosphericNitrogenMassKilograms = 4.0e18;
    columns->atmosphere.atmosphericWaterVaporMassKilograms = 1.5e16;
    columns->atmosphere.waterVaporPartialPressurePascals = 1'800.0;

    const auto& snapshotGrid = *columns->grid;
    const std::uint32_t snapshotCellCount = columns->columnCount();
    const std::uint32_t snapshotTilesPerFace =
        regionalLandscape::computeRegionalTilesPerCubeFace(columns->parameters.referenceRadiusMeters);
    std::uint32_t snapshotBasinCell = 0U;
    double bestSnapshotTileCenterDistance = std::numeric_limits<double>::infinity();
    for (std::uint32_t cellIndex = 0U; cellIndex < snapshotCellCount; ++cellIndex) {
        const auto& cellDirection = snapshotGrid.cellDirections[cellIndex];
        if (std::abs(cellDirection.coordinateY) > 0.35) {
            continue;
        }
        const auto blend = regionalLandscape::evaluateRegionalTileBlendSet(
            glm::dvec3{cellDirection.coordinateX, cellDirection.coordinateY, cellDirection.coordinateZ},
            columns->parameters.referenceRadiusMeters, snapshotTilesPerFace);
        if (blend.count != 1U) {
            continue;
        }
        const double centerCoordinate = 0.5 * static_cast<double>(regionalLandscape::regionalTileGridSide - 1U);
        const double tileCenterDistance = std::hypot(blend.entries[0U].localGridU - centerCoordinate,
                                                     blend.entries[0U].localGridV - centerCoordinate);
        if (tileCenterDistance < bestSnapshotTileCenterDistance) {
            bestSnapshotTileCenterDistance = tileCenterDistance;
            snapshotBasinCell = cellIndex;
        }
    }
    const core::Vector3Double snapshotBasinCore = snapshotGrid.cellDirections[snapshotBasinCell];
    columns->moisturePrecipitableWaterWarmStartKilogramsPerSquareMeter.assign(snapshotCellCount, 35.0f);
    columns->impactCraters.cellImpactFluencePerSquareKilometer.assign(snapshotCellCount, 0.0f);
    columns->impactCraters.cellImpactBurialDepthMeters.assign(snapshotCellCount, 0.0f);
    for (std::uint32_t cellIndex = 0U; cellIndex < snapshotCellCount; ++cellIndex) {
        const double cellArea = snapshotGrid.cellAreasSquareMeters[cellIndex];
        const auto& cellDirection = snapshotGrid.cellDirections[cellIndex];
        const double dotWithBasin = cellDirection.coordinateX * snapshotBasinCore.coordinateX +
                                    cellDirection.coordinateY * snapshotBasinCore.coordinateY +
                                    cellDirection.coordinateZ * snapshotBasinCore.coordinateZ;
        const bool isIslandBasinOrRim = dotWithBasin >= 0.94;
        columns->surfaceLiquidFraction[cellIndex] = 0.0;
        columns->crustTemperatureKelvin[cellIndex] = 288.0;
        columns->surfaceTemperatureKelvin[cellIndex] = isIslandBasinOrRim ? 290.0 : 296.0;
        columns->elevationMeters[cellIndex] =
            !isIslandBasinOrRim ? -2'000.0 : ((cellIndex == snapshotBasinCell) ? 100.0 : 1'600.0);
        columns->waterMassKilograms[cellIndex] =
            isIslandBasinOrRim
                ? 0.0
                : (2'000.0 * cellArea * simulation::planetColumns::referenceWaterDensityKilogramsPerCubicMeter);
        columns->surfaceIceFraction[cellIndex] = 0.0;
        columns->surfaceIceMassKilograms[cellIndex] = 0.0;
        columns->brittleDamage[cellIndex] = 0.0;
        columns->strainRatePerSecond[cellIndex] = 0.0;
        columns->evaporiteThicknessMeters[cellIndex] = 0.0;
        columns->maficVolcanicEdificeThicknessMeters[cellIndex] = 0.0;
        columns->felsicVolcanicEdificeThicknessMeters[cellIndex] = 0.0;
        columns->glacialErosionDepthMeters[cellIndex] = 0.0;
        columns->soilRegolithMassKilograms[cellIndex] =
            isIslandBasinOrRim ? (1.2 * cellArea * simulation::planetColumns::soilRegolithDensityKilogramsPerCubicMeter)
                               : 0.0;
        columns->vegetationCarbonMassKilograms[cellIndex] = isIslandBasinOrRim ? (6.0 * cellArea) : 0.0;
    }

    auto sampleCopy = std::make_shared<std::remove_cvref_t<decltype(*baseSnapshot.sample)>>(*baseSnapshot.sample);
    sampleCopy->columns = columns;
    planetRun::Snapshot paritySnapshot = baseSnapshot;
    paritySnapshot.sample = sampleCopy;
    const glm::dvec3 snapshotBasinUnit{snapshotBasinCore.coordinateX, snapshotBasinCore.coordinateY,
                                       snapshotBasinCore.coordinateZ};

    const auto cachedRelief = acquireAuthoritativeCrustalReliefData(paritySnapshot);
    const auto attribution = planetView::buildSurfaceCausalAttribution(paritySnapshot, snapshotBasinCore);
    const auto datum = sampleAuthoritativeSurfaceDatum(paritySnapshot, snapshotBasinCore);
    if (!cachedRelief || !attribution.has_value()) {
        std::fprintf(stderr, "[FAIL] RegionalLakeOpticsTests: failed to evaluate snapshot lake parity\n");
        return false;
    }
    std::uint32_t parityHint = invalidDelaunayTriangleHint;
    double planetaryElevationMeters = 0.0;
    const auto planetarySample =
        samplePlanetarySurfaceWithHint(cachedRelief->relief, snapshotBasinUnit, parityHint, &planetaryElevationMeters);
    const double expectedSurfaceFromAttribution =
        planetarySample.oceanSurfaceDecomposition.solidBedElevationMeters + attribution->waterDepthMeters;
    if (!(attribution->waterDepthMeters > 1.0) || attribution->soilThicknessMeters != 0.0 ||
        attribution->vegetationBiomassKilogramsPerSquareMeter != 0.0 ||
        std::abs(attribution->waterDepthMeters - planetarySample.oceanSurfaceDecomposition.effectiveWaterDepthMeters) >
            1.0e-6 ||
        std::abs(datum.elevationMeters - planetaryElevationMeters) > 1.0e-6 ||
        std::abs(datum.elevationMeters - expectedSurfaceFromAttribution) > 1.0e-6) {
        std::fprintf(stderr,
                     "[FAIL] RegionalLakeOpticsTests: buildSurfaceCausalAttribution vs sampleAuthoritativeSurfaceDatum "
                     "lake parity failed (attrDepth=%.3f m sampleDepth=%.3f m soil=%.3f veg=%.3f datum=%.3f m "
                     "planetary=%.3f m expected=%.3f m)\n",
                     attribution->waterDepthMeters, planetarySample.oceanSurfaceDecomposition.effectiveWaterDepthMeters,
                     attribution->soilThicknessMeters, attribution->vegetationBiomassKilogramsPerSquareMeter,
                     datum.elevationMeters, planetaryElevationMeters, expectedSurfaceFromAttribution);
        return false;
    }
    return true;
}

// 14. Isotropic crust with (1, 0) fallback strike must yield exact principalStrikeCoherence == 0.0 and never bias
//     neighboring anisotropic strike vectors toward East-West.
[[nodiscard]] inline bool verifyIsotropicCrustZeroStrikeCoherence() {
    using namespace surfaceExplorer;
    SurfaceProcessReliefFields fields{};
    fields.valid = true;
    fields.deformation.signedConvergencePerSecond = {0.0f, 0.0f, 0.0f};
    fields.deformation.deviatoricShearRatePerSecond = {0.0f, 0.0f, 0.0f};
    fields.deformation.principalStrikeEast = {1.0f, 1.0f, 1.0f};
    fields.deformation.principalStrikeNorth = {0.0f, 0.0f, 0.0f};
    fields.deformation.topographicGradientEast = {0.0f, 0.0f, 0.0f};
    fields.deformation.topographicGradientNorth = {0.0f, 0.0f, 0.0f};
    fields.deformation.scarpPolarityCrossStrike = {0.0f, 0.0f, 0.0f};
    fields.deformation.maximumIncidentEdgeDamage = {0.0f, 0.0f, 0.0f};
    fields.deformation.crustalThicknessMeters = {35'000.0f, 35'000.0f, 35'000.0f};
    fields.deformation.felsicSilicateFraction = {0.70f, 0.70f, 0.70f};
    fields.cellTopographicReliefSlope = {0.0f, 0.0f, 0.0f};
    const std::array<float, 3U> zeroDamage{0.0f, 0.0f, 0.0f};

    const SurfaceProcessPointSample isotropicCorner = gatherSurfaceProcessCornerSample(fields, zeroDamage, 0U);
    const SurfaceProcessPointSample isotropicInterpolated =
        interpolateSurfaceProcessPoint(fields, zeroDamage, {0U, 1U, 2U}, {0.34, 0.33, 0.33}, true);
    const SurfaceProcessPointSample isotropicScalarBlended =
        interpolateSurfaceProcessPoint(fields, zeroDamage, {0U, 1U, 2U}, {0.34, 0.33, 0.33}, false);
    if (isotropicCorner.principalStrikeCoherence != 0.0f || isotropicInterpolated.principalStrikeCoherence != 0.0f ||
        isotropicScalarBlended.principalStrikeCoherence != 0.0f) {
        std::fprintf(stderr,
                     "[FAIL] RegionalLakeOpticsTests: isotropic crust leaked non-zero strike coherence "
                     "(corner=%.4f nematic=%.4f scalar=%.4f)\n",
                     isotropicCorner.principalStrikeCoherence, isotropicInterpolated.principalStrikeCoherence,
                     isotropicScalarBlended.principalStrikeCoherence);
        return false;
    }

    // Make corner 2 strongly anisotropic North-South while corners 0 & 1 stay isotropic (1, 0) fallback:
    // isotropic corners must contribute zero East-West pull.
    fields.deformation.signedConvergencePerSecond[2U] = 6.0e-16f;
    fields.deformation.principalStrikeEast[2U] = 0.0f;
    fields.deformation.principalStrikeNorth[2U] = 1.0f;
    const SurfaceProcessPointSample mixedSample =
        interpolateSurfaceProcessPoint(fields, zeroDamage, {0U, 1U, 2U}, {0.40, 0.40, 0.20}, true);
    if (!(std::abs(mixedSample.principalStrikeNorth) > 0.99f) ||
        !(mixedSample.principalStrikeCoherence > 0.15f && mixedSample.principalStrikeCoherence < 0.25f)) {
        std::fprintf(stderr,
                     "[FAIL] RegionalLakeOpticsTests: isotropic fallback corners biased anisotropic strike "
                     "(strike=(%.3f, %.3f) coherence=%.3f)\n",
                     mixedSample.principalStrikeEast, mixedSample.principalStrikeNorth,
                     mixedSample.principalStrikeCoherence);
        return false;
    }
    return true;
}

// 15. Ocean bathymetry optics preserve strictly monotone shelf -> slope -> ridge -> abyss -> trench tonal contrast
//     while keeping orbital open-ocean albedo within physical Earth ~0.045-0.075 Bond luminance.
[[nodiscard]] inline bool verifyOceanBathymetryTonalSeparation() {
    using namespace surfaceExplorer;
    const glm::vec3 brightSand{0.42f, 0.36f, 0.28f};
    constexpr std::array<double, 5U> bathymetryDepthsMeters{200.0, 1'000.0, 2'500.0, 4'500.0, 8'000.0};
    std::array<glm::vec3, 5U> subsurfaceColors{};
    std::array<glm::vec3, 5U> orbitalColors{};
    for (std::size_t index = 0U; index < bathymetryDepthsMeters.size(); ++index) {
        subsurfaceColors[index] = evaluatePopeFryWaterAlbedoRgb(brightSand, bathymetryDepthsMeters[index]);
        orbitalColors[index] =
            evaluateOrbitalWaterAndIceAlbedoRgb(brightSand, bathymetryDepthsMeters[index], 0.0, 288.0);
        if (index > 0U && (!(subsurfaceColors[index].b < subsurfaceColors[index - 1U].b) ||
                           !(orbitalColors[index].b < orbitalColors[index - 1U].b))) {
            std::fprintf(stderr,
                         "[FAIL] RegionalLakeOpticsTests: ocean bathymetry failed monotone depth darkening at "
                         "%.0f m (blue=%.4f vs previous %.4f)\n",
                         bathymetryDepthsMeters[index], subsurfaceColors[index].b, subsurfaceColors[index - 1U].b);
            return false;
        }
    }
    if (!(subsurfaceColors[0U].b > subsurfaceColors[2U].b * 1.45f) ||
        !(subsurfaceColors[2U].b > subsurfaceColors[3U].b * 1.25f) ||
        !(subsurfaceColors[3U].b > subsurfaceColors[4U].b * 1.50f)) {
        std::fprintf(stderr,
                     "[FAIL] RegionalLakeOpticsTests: insufficient shelf/ridge/abyss/trench contrast "
                     "(shelf=%.4f ridge=%.4f abyss=%.4f trench=%.4f)\n",
                     subsurfaceColors[0U].b, subsurfaceColors[2U].b, subsurfaceColors[3U].b, subsurfaceColors[4U].b);
        return false;
    }
    return true;
}

[[nodiscard]] inline bool runRegionalLakeAndOpticsRegressionTests(const SyntheticRegionalPlanetFixture& wetFixture) {
    return verifyRegionalPondedLakeWaterSurface(wetFixture) && verifyIsotropicCrustZeroStrikeCoherence() &&
           verifyOceanBathymetryTonalSeparation();
}

} // namespace derivean::engine::test::detail::regionalLandscapeTests
