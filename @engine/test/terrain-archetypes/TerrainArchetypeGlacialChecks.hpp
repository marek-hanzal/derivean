#pragma once

#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "surface-volumetric-terrain/constant/VolumetricTerrainConstants.hpp"
#include "terrain-archetypes/TerrainArchetypeTestHelpers.hpp"
#include "terrain-archetypes/fn/BuildPlanetArchetypeCatalog.hpp"
#include "terrain-archetypes/fn/EvaluateArchetypeThreeDimensionalDetail.hpp"
#include "terrain-archetypes/fn/EvaluateLocalFeatureArchetype.hpp"
#include "terrain-archetypes/fn/EvaluateRegionalArchetype.hpp"
#include "terrain-archetypes/fn/InternalGlacialCryosphereField.hpp"
#include "terrain-archetypes/fn/InternalGlacialCryosphereMatter.hpp"
#include "vector/fn/SphericalGeometry.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <limits>
#include <memory>

namespace derivean::engine::test::detail {

[[nodiscard]] inline bool verifyGlacialCryosphereTroughArchetype(
    const simulation::planetColumns::PlanetColumns& baseColumns, core::WorkQueue& fourThreadQueue) {
    using namespace terrainArchetypes;

    // 1. Classification: cold glaciated land -> GlacialCryosphereTrough; temperate snow-dusted mountains ->
    //    OrogenicFoldBelt; warm dry lowland -> Fallback; polar ocean -> LiquidWaterOcean.
    WorldArchetypeContext glacialContext{};
    glacialContext.unitDirection = core::normalizeVector(core::Vector3Double{0.60, 0.48, 0.64});
    glacialContext.planetRadiusMeters = defaultPlanetRadiusMeters;
    glacialContext.elevationMeters = 450.0;
    glacialContext.solidSeabedElevationMeters = 450.0;
    glacialContext.worldPositionMeters = makeRadialQueryPosition(glacialContext, 0.0);
    glacialContext.crustalTotalThicknessMeters = 36'000.0;
    glacialContext.brittleDamage = 0.22;
    glacialContext.localSlopeGradient = 0.06;
    glacialContext.surfaceTemperatureKelvin = 258.0;
    glacialContext.surfaceIceFraction = 0.92;
    glacialContext.snowMassKilogramsPerSquareMeter = 45'000.0;
    glacialContext.glacialErosionDepthMeters = 280.0;
    glacialContext.felsicFraction = 0.62;
    glacialContext.basaltFraction = 0.34;
    glacialContext.carbonateFraction = 0.04;
    glacialContext.planetSeed = 202604U;
    glacialContext.columnIndex = 53U;

    const RegionalArchetypeWeights glacialWeights = evaluateRegionalArchetype(glacialContext);

    WorldArchetypeContext polarMountainContext = glacialContext;
    polarMountainContext.elevationMeters = 2'100.0;
    polarMountainContext.crustalTotalThicknessMeters = 46'000.0;
    polarMountainContext.brittleDamage = 0.45;
    const RegionalArchetypeWeights polarMountainWeights = evaluateRegionalArchetype(polarMountainContext);

    WorldArchetypeContext temperateMountainContext = polarMountainContext;
    temperateMountainContext.surfaceTemperatureKelvin = 276.0;
    temperateMountainContext.surfaceIceFraction = 0.0;
    temperateMountainContext.snowMassKilogramsPerSquareMeter = 120.0;
    temperateMountainContext.glacialErosionDepthMeters = 0.0;
    const RegionalArchetypeWeights temperateMountainWeights = evaluateRegionalArchetype(temperateMountainContext);

    WorldArchetypeContext coldOceanContext = glacialContext;
    coldOceanContext.waterDepthMeters = 1'200.0;
    coldOceanContext.hasWater = true;
    const RegionalArchetypeWeights coldOceanWeights = evaluateRegionalArchetype(coldOceanContext);

    if (glacialWeights.primaryIdentifier != ArchetypeIdentifier::GlacialCryosphereTrough || glacialWeights.isFallback ||
        polarMountainWeights.primaryIdentifier != ArchetypeIdentifier::GlacialCryosphereTrough ||
        temperateMountainWeights.primaryIdentifier != ArchetypeIdentifier::OrogenicFoldBelt ||
        coldOceanWeights.primaryIdentifier != ArchetypeIdentifier::LiquidWaterOcean) {
        std::fprintf(stderr,
                     "[FAIL] TerrainArchetypeTests: GlacialCryosphereTrough regional classification failed\n");
        return false;
    }

    // 2. Macro U-trough + neve + nunatak relief span (> 480 m), lowest floor anchored >= 0 m above baseElevation,
    //    bareBedrockExposure == 0, bypassed flat snow overwrite, and bitwise determinism on repeat evaluation.
    core::Vector3Double eastTangent{};
    core::Vector3Double northTangent{};
    core::computeLocalEastNorthTangents(glacialContext.unitDirection, eastTangent, northTangent);
    double minimumReliefMeters = std::numeric_limits<double>::infinity();
    double maximumReliefMeters = -std::numeric_limits<double>::infinity();
    bool sawCrevasseBlueIce = false;
    bool sawMedialMoraine = false;
    bool sawDarkNunatakRock = false;
    bool sawWhiteSnowpack = false;
    for (int offsetNorth = -4'800; offsetNorth <= 4'800; offsetNorth += 400) {
        for (int offsetEast = -4'800; offsetEast <= 4'800; offsetEast += 400) {
            const core::Vector3Double shiftedDirection = core::normalizeVector(core::addVectors(
                glacialContext.unitDirection,
                core::addVectors(
                    core::scaleVector(eastTangent,
                                      static_cast<double>(offsetEast) / glacialContext.planetRadiusMeters),
                    core::scaleVector(northTangent,
                                      static_cast<double>(offsetNorth) / glacialContext.planetRadiusMeters))));
            const core::Vector3Double queryPoint = core::scaleVector(
                shiftedDirection, glacialContext.planetRadiusMeters + glacialContext.elevationMeters);
            const LocalFeatureArchetypeResult firstSample = evaluateLocalFeatureArchetype(
                queryPoint, glacialContext, glacialWeights,
                ArchetypeDetailBudget{.detailBudget = 1.0, .horizontalFilterWidthMeters = 2.0});
            const LocalFeatureArchetypeResult secondSample = evaluateLocalFeatureArchetype(
                queryPoint, glacialContext, glacialWeights,
                ArchetypeDetailBudget{.detailBudget = 1.0, .horizontalFilterWidthMeters = 2.0});
            if (firstSample != secondSample || firstSample.volume.bareBedrockExposure != 0.0f ||
                firstSample.volume.snowCapThicknessMeters != 0.0f) {
                std::fprintf(stderr,
                             "[FAIL] TerrainArchetypeTests: GlacialCryosphereTrough determinism or invariants failed\n");
                return false;
            }
            const double reliefDeltaMeters = -firstSample.volume.signedDistanceMeters;
            minimumReliefMeters = std::min(minimumReliefMeters, reliefDeltaMeters);
            maximumReliefMeters = std::max(maximumReliefMeters, reliefDeltaMeters);
            if (firstSample.volume.primaryMatterClass == surfaceVolumetricTerrain::volumetricMatterSnowFirn &&
                firstSample.volume.linearAlbedoRgb.r > 0.72f) {
                sawWhiteSnowpack = true;
            }
            if (firstSample.volume.primaryMatterClass == surfaceVolumetricTerrain::volumetricMatterGlacialBlueIce &&
                firstSample.volume.linearAlbedoRgb.b > firstSample.volume.linearAlbedoRgb.r * 1.45f) {
                sawCrevasseBlueIce = true;
            }
            if (firstSample.volume.primaryMatterClass == surfaceVolumetricTerrain::volumetricMatterTalusScree &&
                firstSample.volume.linearAlbedoRgb.r < 0.22f && firstSample.volume.roughness > 0.80f) {
                sawMedialMoraine = true;
            }
            if ((firstSample.volume.primaryMatterClass == surfaceVolumetricTerrain::volumetricMatterIgneousGranite ||
                 firstSample.volume.primaryMatterClass == surfaceVolumetricTerrain::volumetricMatterMaficCrystalline) &&
                firstSample.volume.linearAlbedoRgb.r < 0.16f && firstSample.volume.snowIceCoverFraction < 0.15f) {
                sawDarkNunatakRock = true;
            }
        }
    }
    if (!(minimumReliefMeters >= 0.0 && maximumReliefMeters > 550.0 &&
          (maximumReliefMeters - minimumReliefMeters) > 500.0 && sawWhiteSnowpack && sawCrevasseBlueIce &&
          sawMedialMoraine && sawDarkNunatakRock)) {
        std::fprintf(stderr,
                     "[FAIL] TerrainArchetypeTests: GlacialCryosphereTrough relief/optics span failed "
                     "(relief=[%.1f, %.1f] m snow=%d blue=%d moraine=%d nunatak=%d)\n",
                     minimumReliefMeters, maximumReliefMeters, sawWhiteSnowpack ? 1 : 0, sawCrevasseBlueIce ? 1 : 0,
                     sawMedialMoraine ? 1 : 0, sawDarkNunatakRock ? 1 : 0);
        return false;
    }

    // 3. Direct three-tone surface matter contract across snowpack, deep crevasse sapphire blue ice, dark moraine
    //    rubble, and stark dark steep nunatak spire rock (Band A / Band B shared evaluator).
    const core::Vector3Double probePosition = makeRadialQueryPosition(glacialContext, 80.0);
    const terrainArchetypes::detail::GlacialCryospherePointSample snowPoint{.combinedWallCoordinate = 0.25};
    const terrainArchetypes::detail::GlacialCryospherePointSample crevassePoint{
        .combinedWallCoordinate = 0.25, .crevasseDepthFraction = 0.85, .crevasseRimWeight = 0.45};
    const terrainArchetypes::detail::GlacialCryospherePointSample morainePoint{
        .combinedWallCoordinate = 0.10, .medialMoraineWeight = 0.92};
    const terrainArchetypes::detail::GlacialCryospherePointSample nunatakPoint{
        .combinedWallCoordinate = 1.20, .nunatakExposure = 0.95};
    const auto snowMatter = terrainArchetypes::detail::evaluateGlacialCryosphereSurfaceMatter(
        probePosition, glacialContext.elevationMeters + 70.0, 0.98, snowPoint, glacialContext);
    const auto crevasseMatter = terrainArchetypes::detail::evaluateGlacialCryosphereSurfaceMatter(
        probePosition, glacialContext.elevationMeters + 60.0, 0.55, crevassePoint, glacialContext);
    const auto moraineMatter = terrainArchetypes::detail::evaluateGlacialCryosphereSurfaceMatter(
        probePosition, glacialContext.elevationMeters + 78.0, 0.90, morainePoint, glacialContext);
    const auto nunatakMatter = terrainArchetypes::detail::evaluateGlacialCryosphereSurfaceMatter(
        probePosition, glacialContext.elevationMeters + 680.0, 0.48, nunatakPoint, glacialContext);
    const bool opticalThreeToneValid =
        snowMatter.linearAlbedoRgb.r > 0.75f &&
        snowMatter.primaryMatterClass == surfaceVolumetricTerrain::volumetricMatterSnowFirn &&
        crevasseMatter.linearAlbedoRgb.b > crevasseMatter.linearAlbedoRgb.r * 2.2f &&
        crevasseMatter.roughness < 0.34f &&
        crevasseMatter.primaryMatterClass == surfaceVolumetricTerrain::volumetricMatterGlacialBlueIce &&
        moraineMatter.linearAlbedoRgb.r < 0.18f && moraineMatter.roughness > 0.82f &&
        moraineMatter.primaryMatterClass == surfaceVolumetricTerrain::volumetricMatterTalusScree &&
        nunatakMatter.linearAlbedoRgb.r < 0.15f && nunatakMatter.snowIceCoverFraction < 0.05f &&
        nunatakMatter.bareBedrockExposure == 0.0f;
    if (!opticalThreeToneValid) {
        std::fprintf(stderr,
                     "[FAIL] TerrainArchetypeTests: GlacialCryosphereTrough three-tone optics check failed "
                     "(snowR=%.3f blue=(%.3f,%.3f,%.3f) moraineR=%.3f nunatakR=%.3f)\n",
                     snowMatter.linearAlbedoRgb.r, crevasseMatter.linearAlbedoRgb.r, crevasseMatter.linearAlbedoRgb.g,
                     crevasseMatter.linearAlbedoRgb.b, moraineMatter.linearAlbedoRgb.r, nunatakMatter.linearAlbedoRgb.r);
        return false;
    }

    // 4. Band A 3D detail bounded smoothly (<= 2.5 m) and cleanly Nyquist-zeroed at coarse Band B filter width.
    const double coarseDelta = evaluateArchetypeThreeDimensionalSignedDistanceDelta(
        probePosition, glacialContext.elevationMeters + 80.0, glacialContext.elevationMeters + 80.0, glacialContext,
        glacialWeights, 12.0);
    const ArchetypeThreeDimensionalDetailSample threeDimensionalMatter =
        evaluateArchetypeThreeDimensionalSurfaceMatter(probePosition, glacialContext.elevationMeters + 80.0,
                                                       glacialContext.elevationMeters + 80.0,
                                                       glacialContext.unitDirection, 0.95, glacialContext,
                                                       glacialWeights, 0.5);
    if (!(std::abs(coarseDelta) < 1.0e-6 && threeDimensionalMatter.hasMaterialOverride)) {
        std::fprintf(stderr, "[FAIL] TerrainArchetypeTests: GlacialCryosphereTrough Band A 3D detail contract failed\n");
        return false;
    }

    // 5. Planet catalog pin selection lands GlacialCryosphereTrough pins on coldest deeply glaciated polar icefields
    //    with bitwise 1T == NT equality.
    auto glacialColumns = std::make_shared<simulation::planetColumns::PlanetColumns>(baseColumns);
    glacialColumns->revision = baseColumns.revision + 45U;
    const std::uint32_t totalColumns = glacialColumns->columnCount();
    std::uint32_t expectedBestColumn = 0U;
    double highestGlacialErosionMeters = -1.0;
    for (std::uint32_t columnIndex = 0U; columnIndex < totalColumns; ++columnIndex) {
        const double areaSquareMeters = std::max(glacialColumns->grid->cellAreasSquareMeters[columnIndex], 1.0);
        const double coordinateY = glacialColumns->grid->cellDirections[columnIndex].coordinateY;
        const double coordinateX = glacialColumns->grid->cellDirections[columnIndex].coordinateX;
        const bool isPolarCap = coordinateY > 0.45;
        glacialColumns->surfaceLiquidFraction[columnIndex] = 0.0;
        glacialColumns->waterMassKilograms[columnIndex] = 0.0;
        glacialColumns->crustalTotalThicknessMeters[columnIndex] = 35'000.0;
        glacialColumns->brittleDamage[columnIndex] = 0.08;
        glacialColumns->elevationMeters[columnIndex] = isPolarCap ? 650.0 : 120.0;
        glacialColumns->surfaceTemperatureKelvin[columnIndex] = isPolarCap ? 252.0 : 292.0;
        glacialColumns->surfaceIceFraction[columnIndex] = isPolarCap ? 0.92 : 0.0;
        glacialColumns->surfaceIceMassKilograms[columnIndex] = isPolarCap ? (areaSquareMeters * 40'000.0) : 0.0;
        const double erosionMeters = isPolarCap ? (120.0 + 180.0 * coordinateY + 60.0 * std::max(0.0, coordinateX)) : 0.0;
        glacialColumns->glacialErosionDepthMeters[columnIndex] = erosionMeters;
        if (isPolarCap && erosionMeters > highestGlacialErosionMeters) {
            highestGlacialErosionMeters = erosionMeters;
            expectedBestColumn = columnIndex;
        }
    }
    const PlanetArchetypeCatalog catalogSingle =
        buildPlanetArchetypeCatalog(*glacialColumns, LiveArchetypeEvents{}, ArchetypeDebugSettings{}, nullptr);
    const PlanetArchetypeCatalog catalogFour =
        buildPlanetArchetypeCatalog(*glacialColumns, LiveArchetypeEvents{}, ArchetypeDebugSettings{}, &fourThreadQueue);
    const auto& glacialSummary =
        catalogSingle.summaries[archetypeIdentifierIndex(ArchetypeIdentifier::GlacialCryosphereTrough)];
    bool sawTopGlacialPin = false;
    for (const PlanetArchetypePin& pin : catalogSingle.pins) {
        if (pin.identifier == ArchetypeIdentifier::GlacialCryosphereTrough && pin.columnIndex == expectedBestColumn) {
            sawTopGlacialPin = true;
        }
    }
    if (!(catalogSingle == catalogFour && glacialSummary.columnCount > 0U && glacialSummary.pinCount >= 1U &&
          sawTopGlacialPin)) {
        std::fprintf(stderr,
                     "[FAIL] TerrainArchetypeTests: GlacialCryosphereTrough catalog pin selection failed\n");
        return false;
    }
    return true;
}

} // namespace derivean::engine::test::detail
