#pragma once

#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "planet-run/schema/PlanetSample.hpp"
#include "planet-run/schema/Snapshot.hpp"
#include "surface-relief/fn/BuildAuthoritativeCrustalReliefData.hpp"
#include "surface-relief/fn/BuildPlanetarySurfaceRelief.hpp"
#include "terrain-archetypes/fn/BuildPlanetArchetypeCatalog.hpp"
#include "terrain-archetypes/fn/BuildWorldArchetypeContext.hpp"
#include "terrain-archetypes/fn/InternalSeaLevelReference.hpp"
#include "terrain-archetypes/fn/SampleWorldArchetypeContext.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <bit>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <limits>
#include <memory>

namespace derivean::engine::test::detail {

// Verifies 0-ULP datum parity between PlanetColumns catalog and PlanetarySurfaceRelief direct sampling (both
// processFields.valid == true and false, with and without triangleCache, and with thread-local snapshot caching) when
// perched shallow upland lakes (+4,200 m, depth 12 m) coexist with a deep ocean (+2,500 m, depth 500 m).
[[nodiscard]] inline bool verifyPerchedUplandLakeZeroUlpDatumParity(
    const simulation::planetColumns::PlanetColumns& dryBaseColumns, core::WorkQueue& fourThreadQueue) {
    using namespace terrainArchetypes;

    constexpr double oceanSurfaceMeters = 2'500.0;
    constexpr double oceanDepthMeters = 500.0;
    constexpr double perchedLakeSurfaceMeters = 4'200.0;
    constexpr double perchedLakeDepthMeters = 12.0;
    constexpr double waterDensity = simulation::planetColumns::referenceWaterDensityKilogramsPerCubicMeter;

    auto columns = std::make_shared<simulation::planetColumns::PlanetColumns>(dryBaseColumns);
    columns->revision = 77U;
    const std::size_t columnCount = columns->columnCount();
    columns->surfaceTemperatureKelvin.assign(columnCount, 290.0);
    columns->waterMassKilograms.assign(columnCount, 0.0);
    columns->elevationMeters.assign(columnCount, oceanSurfaceMeters + 350.0);
    for (std::size_t index = 0U; index < columnCount; ++index) {
        const double cellArea = columns->grid->cellAreasSquareMeters[index];
        if (index % 3U != 0U) {
            columns->elevationMeters[index] = oceanSurfaceMeters - oceanDepthMeters;
            columns->waterMassKilograms[index] = cellArea * waterDensity * oceanDepthMeters;
        } else if (index % 9U == 0U) {
            columns->elevationMeters[index] = perchedLakeSurfaceMeters - perchedLakeDepthMeters;
            columns->waterMassKilograms[index] = cellArea * waterDensity * perchedLakeDepthMeters;
        }
    }

    const double catalogDatum =
        terrainArchetypes::detail::computePlanetColumnsSeaLevelReferenceMeters(*columns, &fourThreadQueue);
    const PlanetArchetypeCatalog catalog = buildPlanetArchetypeCatalog(*columns, {}, {}, &fourThreadQueue);
    auto sample = std::make_shared<planetRun::PlanetSample>();
    sample->columns = columns;
    planetRun::Snapshot snapshot{};
    snapshot.runIdentity = 909U;
    snapshot.sample = sample;
    snapshot.planetSeed = columns->parameters.seed;

    const auto reliefData =
        surfaceExplorer::buildAuthoritativeCrustalReliefData(snapshot, &fourThreadQueue, true, true);
    auto noProcessRelief = reliefData.relief;
    noProcessRelief.processFields.valid = false;
    auto syntheticRelief = noProcessRelief;
    syntheticRelief.sourceRunIdentity = 0U;
    syntheticRelief.sourceMatterRevision = 0U;

    const core::Vector3Double direction = columns->grid->cellDirections.front();
    std::uint32_t hintValid = std::numeric_limits<std::uint32_t>::max();
    std::uint32_t hintValidCached = std::numeric_limits<std::uint32_t>::max();
    std::uint32_t hintNoProcess = std::numeric_limits<std::uint32_t>::max();
    std::uint32_t hintSynthetic = std::numeric_limits<std::uint32_t>::max();
    DirectColumnTriangleCache triangleCache{};

    const WorldArchetypeContext validFirst = sampleWorldArchetypeContextFromPlanetaryReliefDirect(
        reliefData.relief, direction, reliefData.relief.referenceRadiusMeters, hintValid);
    const WorldArchetypeContext validSecond = sampleWorldArchetypeContextFromPlanetaryReliefDirect(
        reliefData.relief, direction, reliefData.relief.referenceRadiusMeters, hintValidCached);
    const WorldArchetypeContext noProcessContext = sampleWorldArchetypeContextFromPlanetaryReliefDirect(
        noProcessRelief, direction, noProcessRelief.referenceRadiusMeters, hintNoProcess);
    const WorldArchetypeContext syntheticContext = sampleWorldArchetypeContextFromPlanetaryReliefDirect(
        syntheticRelief, direction, syntheticRelief.referenceRadiusMeters, hintSynthetic, nullptr, nullptr, nullptr, {},
        &triangleCache);

    const std::uint64_t expectedBits = std::bit_cast<std::uint64_t>(catalogDatum);
    const bool zeroUlpParity =
        std::abs(catalogDatum - oceanSurfaceMeters) < 1.0e-9 &&
        reliefData.relief.processFields.referenceBaseElevationMeters > oceanSurfaceMeters + 100.0 &&
        std::bit_cast<std::uint64_t>(validFirst.seaLevelReferenceMeters) == expectedBits &&
        std::bit_cast<std::uint64_t>(validSecond.seaLevelReferenceMeters) == expectedBits &&
        std::bit_cast<std::uint64_t>(noProcessContext.seaLevelReferenceMeters) == expectedBits &&
        std::bit_cast<std::uint64_t>(syntheticContext.seaLevelReferenceMeters) == expectedBits && !catalog.pins.empty();
    if (!zeroUlpParity) {
        std::fprintf(stderr,
                     "[FAIL] SeaLevelParityChecks: perched upland lake 0-ULP datum parity failed (catalog=%.9f "
                     "valid=%.9f noProcess=%.9f synthetic=%.9f processRef=%.3f)\n",
                     catalogDatum, validFirst.seaLevelReferenceMeters, noProcessContext.seaLevelReferenceMeters,
                     syntheticContext.seaLevelReferenceMeters,
                     reliefData.relief.processFields.referenceBaseElevationMeters);
        return false;
    }
    return true;
}

// Verifies global sea-level datum override on SurfaceMaterialSample for dry inland and perched upland lake columns.
[[nodiscard]] inline bool verifyShiftedSurfaceMaterialSampleBuilders(
    const surfaceExplorer::SurfaceMaterialSample& baseWaterSample, const core::Vector3Double& direction) {
    using namespace terrainArchetypes;

    constexpr double shiftedDatumMeters = 2'524.0;
    surfaceExplorer::SurfaceMaterialSample inlandSample{};
    inlandSample.column = surfaceExplorer::makeSurfaceVoxelColumn(shiftedDatumMeters + 300.0);
    inlandSample.surfaceTemperatureKelvin = 290.0f;
    const WorldArchetypeContext inlandContext = buildWorldArchetypeContextFromSurfaceMaterialSample(
        inlandSample, direction, defaultPlanetRadiusMeters, {}, shiftedDatumMeters);

    surfaceExplorer::SurfaceMaterialSample perchedLakeSample = baseWaterSample;
    perchedLakeSample.oceanSurfaceDecomposition.solidBedElevationMeters = 4'188.0;
    perchedLakeSample.oceanSurfaceDecomposition.effectiveWaterDepthMeters = 12.0;
    perchedLakeSample.oceanSurfaceDecomposition.waterSurfaceReferenceElevationMeters = 4'200.0;
    const WorldArchetypeContext perchedLakeContext = buildWorldArchetypeContextFromSurfaceMaterialSample(
        perchedLakeSample, direction, defaultPlanetRadiusMeters, {}, shiftedDatumMeters);

    if (std::abs(inlandContext.seaLevelReferenceMeters - shiftedDatumMeters) >= 1.0e-9 ||
        std::abs((inlandContext.elevationMeters - inlandContext.seaLevelReferenceMeters) - 300.0) >= 1.0 ||
        std::abs(perchedLakeContext.waterSurfaceReferenceElevationMeters - 4'200.0) >= 1.0e-9 ||
        std::abs(perchedLakeContext.seaLevelReferenceMeters - shiftedDatumMeters) >= 1.0e-9) {
        std::fprintf(stderr, "[FAIL] SeaLevelParityChecks: shifted SurfaceMaterialSample datum override failed\n");
        return false;
    }
    return true;
}

} // namespace derivean::engine::test::detail
