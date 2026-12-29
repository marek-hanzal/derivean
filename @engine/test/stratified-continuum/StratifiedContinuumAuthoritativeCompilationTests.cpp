#include "stratified-continuum/StratifiedContinuumTests.hpp"
#include "stratified-continuum/StratifiedSpanBitwiseCompare.hpp"

#include "column-stratigraphy/fn/ColumnStratigraphyAccess.hpp"
#include "planet-columns/fn/SyncPlanetColumnStratigraphy.hpp"
#include "planet-run/schema/PlanetModel.hpp"
#include "stratified-continuum/constant/StratifiedContinuumConstants.hpp"
#include "stratified-continuum/fn/BuildDefaultStratifiedCatalog.hpp"
#include "stratified-continuum/fn/CompileRegionalStratifiedMatterVolume.hpp"
#include "stratified-continuum/fn/EvaluateStratifiedMatterVolumeTile.hpp"
#include "stratified-continuum/fn/StratifiedVolumeOperations.hpp"
#include "surface-relief/fn/PrepareSurfaceRelief.hpp"
#include "surface-relief/fn/SampleStratifiedContinuumColumnInput.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <glm/geometric.hpp>
#include <limits>
#include <memory>
#include <stop_token>
#include <type_traits>

namespace derivean::engine::test {
namespace {

using namespace derivean::engine::stratifiedContinuum;
using namespace derivean::engine::surfaceExplorer;

[[nodiscard]] planetRun::Snapshot buildFiveHorizonAuthoritativeSnapshot(core::WorkQueue& workQueue) {
    using namespace derivean::simulation::columnStratigraphy;
    using namespace derivean::simulation::planetColumns;
    planetRun::Configuration configuration{};
    configuration.seed = 2031U;
    configuration.surfaceRefinements = 2U;
    configuration.stepCount = 4'568U;
    configuration.targetStep = 0U;
    const auto baseResult = planetRun::PlanetModel::initialize(configuration, 586U, std::stop_token{}, workQueue);
    if (!baseResult || !*baseResult || !(*baseResult)->columns()) {
        return {};
    }
    const planetRun::Snapshot& baseSnapshot = **baseResult;
    auto columns = std::make_shared<PlanetColumns>(*baseSnapshot.columns());
    const std::uint32_t cellCount = columns->columnCount();
    initializeColumnStratigraphyState(columns->stratigraphy, cellCount, 5U);
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        columns->surfaceTemperatureKelvin[cellIndex] = 290.0;
        columns->crustTemperatureKelvin[cellIndex] = 330.0;
        columns->surfaceLiquidFraction[cellIndex] = 0.0;
        columns->soilRegolithMassKilograms[cellIndex] = 0.0;
        columns->brittleDamage[cellIndex] = 0.45;
        columns->strainRatePerSecond[cellIndex] = 1.0e-15;
        columns->lithosphereFabric[cellIndex] = 0.70;
        columns->stratigraphy.activeUnitCount[cellIndex] = 5U;
        writeStratigraphicHorizonUnit(columns->stratigraphy, cellIndex, 0U,
                                      StratigraphicHorizonUnit{
                                          .maficSilicateMassPerAreaKilogramsPerSquareMeter = 1.8e5,
                                          .felsicSilicateMassPerAreaKilogramsPerSquareMeter = 1.2e5,
                                          .porosityFraction = 0.04F,
                                          .cementationFraction = 0.92F,
                                      });
        writeStratigraphicHorizonUnit(columns->stratigraphy, cellIndex, 1U,
                                      StratigraphicHorizonUnit{
                                          .felsicSilicateMassPerAreaKilogramsPerSquareMeter = 2.6e4,
                                          .fineClasticMassPerAreaKilogramsPerSquareMeter = 2.6e4,
                                          .porosityFraction = 0.14F,
                                          .cementationFraction = 0.78F,
                                      });
        writeStratigraphicHorizonUnit(columns->stratigraphy, cellIndex, 2U,
                                      StratigraphicHorizonUnit{
                                          .felsicSilicateMassPerAreaKilogramsPerSquareMeter = 3.2e4,
                                          .coarseClasticMassPerAreaKilogramsPerSquareMeter = 3.2e4,
                                          .poreFluidMassPerAreaKilogramsPerSquareMeter = 3.6e3,
                                          .dissolvedCarbonateSoluteFraction = 0.004F,
                                          .dissolvedSilicaAndIronSoluteFraction = 0.002F,
                                          .dissolvedHaliteSaltsSoluteFraction = 0.006F,
                                          .porosityFraction = 0.28F,
                                          .cementationFraction = 0.35F,
                                      });
        writeStratigraphicHorizonUnit(columns->stratigraphy, cellIndex, 3U,
                                      StratigraphicHorizonUnit{
                                          .carbonateCarbonDioxideMassPerAreaKilogramsPerSquareMeter = 8.0e3,
                                          .evaporiteMassPerAreaKilogramsPerSquareMeter = 4.0e3,
                                          .poreFluidMassPerAreaKilogramsPerSquareMeter = 9.0e2,
                                          .dissolvedCarbonateSoluteFraction = 0.008F,
                                          .porosityFraction = 0.18F,
                                          .cementationFraction = 0.68F,
                                      });
        writeStratigraphicHorizonUnit(columns->stratigraphy, cellIndex, 4U,
                                      StratigraphicHorizonUnit{
                                          .felsicSilicateMassPerAreaKilogramsPerSquareMeter = 1.2e4,
                                          .coarseClasticMassPerAreaKilogramsPerSquareMeter = 1.2e4,
                                          .surfaceIronMassPerAreaKilogramsPerSquareMeter = 8.0e3,
                                          .porosityFraction = 0.12F,
                                          .cementationFraction = 0.88F,
                                      });
    }
    refreshAllDerivedColumnAggregatesFromStratigraphy(*columns, &workQueue);
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        columns->elevationMeters[cellIndex] = 420.0;
        columns->soilRegolithMassKilograms[cellIndex] = 0.0;
    }
    columns->revision += 5U;
    auto sampleCopy = std::make_shared<std::remove_cvref_t<decltype(*baseSnapshot.sample)>>(*baseSnapshot.sample);
    sampleCopy->columns = columns;
    planetRun::Snapshot snapshot = baseSnapshot;
    snapshot.sample = sampleCopy;
    return snapshot;
}

bool verifyAuthoritativeMultiHorizonCompilationMassParity() {
    core::WorkQueue singleQueue{1U};
    core::WorkQueue quadQueue{4U};
    const planetRun::Snapshot snapshot = buildFiveHorizonAuthoritativeSnapshot(quadQueue);
    const auto relief = prepareSurfaceRelief(snapshot);
    if (!relief || !relief->planetaryCells) {
        return false;
    }
    const double radiusMeters = snapshot.columns()->parameters.referenceRadiusMeters;
    const StratifiedTileCompilationParameters singleParameters{
        .columnCountEast = 16U,
        .columnCountNorth = 16U,
        .columnSpacingMeters = 1.0,
        .edgeBlendMarginMeters = 2.0,
        .columnDepthBelowLowestSurfaceMeters = 48.0,
        .initialEvolutionStepCount = 0U,
        .requireActiveOutcropFeature = false,
        .workQueue = &singleQueue,
    };
    StratifiedTileCompilationParameters quadParameters = singleParameters;
    quadParameters.workQueue = &quadQueue;

    const double pitchMeters = computeStratifiedTileNominalPitchMeters(16.0, 2.0);
    const StratifiedMatterVolumeTileKey tileKey =
        locateStratifiedContinuumTileKey({1.0, 0.0, 0.0}, radiusMeters, pitchMeters);
    const auto singleTile =
        compileRegionalStratifiedMatterVolumeTile(*relief->planetaryCells, tileKey, radiusMeters, singleParameters);
    const auto quadTile =
        compileRegionalStratifiedMatterVolumeTile(*relief->planetaryCells, tileKey, radiusMeters, quadParameters);
    if (!singleTile || !quadTile || !singleTile->active || singleTile->hasMultiSpanAirGaps ||
        !areStratifiedVolumeSpansBitwiseIdentical(singleTile->volume, quadTile->volume) ||
        singleTile->volume.cumulativeBoundaryFluxes.weatheredExportSolidMassKilograms != 0.0 ||
        singleTile->volume.cumulativeBoundaryFluxes.seepageOutflowCarrierFluidMassKilograms != 0.0) {
        std::printf("stratifiedContinuum FAIL: P1-1 t=0 compilation invariants (active=%d gaps=%d 1T4T=%d)\n",
                    static_cast<int>(singleTile && singleTile->active),
                    static_cast<int>(singleTile && singleTile->hasMultiSpanAirGaps),
                    static_cast<int>(singleTile && quadTile &&
                                     areStratifiedVolumeSpansBitwiseIdentical(singleTile->volume, quadTile->volume)));
        return false;
    }

    const StratifiedContinuumMaterialCatalog catalog = buildDefaultStratifiedContinuumCatalog();
    std::uint32_t hint = std::numeric_limits<std::uint32_t>::max();
    double maximumRelativeError = 0.0;
    std::size_t minimumSpanCount = 100U;
    for (std::uint32_t northIndex = 2U; northIndex < 14U; northIndex += 4U) {
        for (std::uint32_t eastIndex = 2U; eastIndex < 14U; eastIndex += 4U) {
            const auto spans = getColumnSpans(singleTile->volume, eastIndex, northIndex);
            minimumSpanCount = std::min(minimumSpanCount, spans.size());
            const double offsetEast = -singleTile->halfExtentEastMeters + (static_cast<double>(eastIndex) + 0.5);
            const double offsetNorth = -singleTile->halfExtentNorthMeters + (static_cast<double>(northIndex) + 0.5);
            const glm::dvec3 direction = glm::normalize(singleTile->centerDirectionUnit +
                                                        (offsetEast / radiusMeters) * singleTile->eastAxisUnit +
                                                        (offsetNorth / radiusMeters) * singleTile->northAxisUnit);
            StratifiedCompilationColumnInput reference =
                sampleStratifiedContinuumColumnInput(*relief->planetaryCells, direction, 1.0, hint, false);
            reference.surfaceElevationMeters = spans.back().topElevationMeters;
            reference.regolithCoverThicknessMeters = 0.0;
            populateAuthoritativeColumnHorizonStack(*relief->planetaryCells, nullptr, direction,
                                                    reference.surfaceElevationMeters, radiusMeters, catalog, hint,
                                                    reference);

            std::array<double, solidConstituentEndMemberCount> expectedSolid{};
            double expectedFluid = 0.0;
            std::array<double, maximumReactiveSoluteSpeciesCount> expectedSolutes{};
            const double basalMeters = singleTile->volume.basalElevationMeters;
            const double topMeters = reference.surfaceElevationMeters;
            for (std::uint32_t layerIndex = 0U; layerIndex < reference.horizonCount; ++layerIndex) {
                const auto& layer = reference.horizons[layerIndex];
                const double fullThickness = layer.topElevationMeters - layer.bottomElevationMeters;
                const double clippedBottom = std::max(layer.bottomElevationMeters, basalMeters);
                const double clippedTop = std::min(layer.topElevationMeters, topMeters);
                if (!(fullThickness > minimumSpanThicknessMeters) || !(clippedTop > clippedBottom)) {
                    continue;
                }
                const double ratio = std::clamp((clippedTop - clippedBottom) / fullThickness, 0.0, 1.0);
                for (std::size_t index = 0U; index < solidConstituentEndMemberCount; ++index) {
                    expectedSolid[index] += layer.constituentSolidMassKilogramsPerSquareMeter[index] * ratio;
                }
                expectedFluid += layer.poreFluidMassKilogramsPerSquareMeter * ratio;
                for (std::size_t species = 0U; species < maximumReactiveSoluteSpeciesCount; ++species) {
                    expectedSolutes[species] += layer.dissolvedSoluteMassKilogramsPerSquareMeter[species] * ratio;
                }
            }

            std::array<double, solidConstituentEndMemberCount> actualSolid{};
            double actualFluid = 0.0;
            std::array<double, maximumReactiveSoluteSpeciesCount> actualSolutes{};
            for (const StratifiedColumnSpan& span : spans) {
                for (std::size_t index = 0U; index < solidConstituentEndMemberCount; ++index) {
                    actualSolid[index] +=
                        span.solidMassKilogramsPerSquareMeter * span.constituentSolidMassFractions[index];
                }
                actualFluid += span.poreFluid.carrierFluidMassKilogramsPerSquareMeter;
                for (std::size_t species = 0U; species < maximumReactiveSoluteSpeciesCount; ++species) {
                    actualSolutes[species] += span.poreFluid.dissolvedSoluteMassKilogramsPerSquareMeter[species];
                }
            }
            for (std::size_t index = 0U; index < solidConstituentEndMemberCount; ++index) {
                maximumRelativeError =
                    std::max(maximumRelativeError,
                             std::abs(actualSolid[index] - expectedSolid[index]) / std::max(expectedSolid[index], 1.0));
            }
            maximumRelativeError =
                std::max(maximumRelativeError, std::abs(actualFluid - expectedFluid) / std::max(expectedFluid, 1.0));
            for (std::size_t species = 0U; species < maximumReactiveSoluteSpeciesCount; ++species) {
                maximumRelativeError =
                    std::max(maximumRelativeError, std::abs(actualSolutes[species] - expectedSolutes[species]) /
                                                       std::max(expectedSolutes[species], 1.0e-6));
            }
        }
    }
    if (!(minimumSpanCount >= 4U && maximumRelativeError < 1.0e-9)) {
        std::printf("stratifiedContinuum FAIL: P1-1 authoritative mass parity (minSpans=%zu maxRelErr=%.3e)\n",
                    minimumSpanCount, maximumRelativeError);
        return false;
    }
    return true;
}

} // namespace

bool checkStratifiedContinuumAuthoritativeCompilation() {
    return verifyAuthoritativeMultiHorizonCompilationMassParity() && checkStratifiedContinuumMixtureAndDrain();
}

} // namespace derivean::engine::test
