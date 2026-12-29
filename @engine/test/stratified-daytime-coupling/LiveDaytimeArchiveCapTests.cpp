#include "column-stratigraphy/fn/ColumnStratigraphyAccess.hpp"
#include "planet-columns/fn/SyncPlanetColumnStratigraphy.hpp"
#include "planet-run/schema/PlanetModel.hpp"
#include "stratified-continuum/constant/StratifiedContinuumConstants.hpp"
#include "stratified-continuum/fn/BuildDefaultStratifiedCatalog.hpp"
#include "stratified-continuum/fn/CompileRegionalStratifiedMatterVolume.hpp"
#include "stratified-continuum/fn/StratifiedVolumeOperations.hpp"
#include "stratified-continuum/service/StratifiedMatterVolumeTileCache.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <array>
#include <cstdint>
#include <glm/geometric.hpp>
#include <memory>
#include <stop_token>
#include <type_traits>
#include <vector>

namespace derivean::engine::test {

planetRun::Snapshot buildRouteIndependenceOutcropSnapshot(core::WorkQueue& workQueue) {
    using namespace derivean::simulation::columnStratigraphy;
    using namespace derivean::simulation::planetColumns;
    planetRun::Configuration configuration{};
    configuration.seed = 2033U;
    configuration.surfaceRefinements = 2U;
    configuration.stepCount = 4'568U;
    configuration.targetStep = 0U;
    const auto baseResult = planetRun::PlanetModel::initialize(configuration, 5861U, std::stop_token{}, workQueue);
    if (!baseResult || !*baseResult || !(*baseResult)->columns()) {
        return {};
    }
    const planetRun::Snapshot& baseSnapshot = **baseResult;
    auto columns = std::make_shared<PlanetColumns>(*baseSnapshot.columns());
    const std::uint32_t cellCount = columns->columnCount();
    initializeColumnStratigraphyState(columns->stratigraphy, cellCount, 3U);
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        columns->surfaceTemperatureKelvin[cellIndex] = 290.0;
        columns->crustTemperatureKelvin[cellIndex] = 335.0;
        columns->surfaceLiquidFraction[cellIndex] = 0.0;
        columns->soilRegolithMassKilograms[cellIndex] = 0.0;
        columns->brittleDamage[cellIndex] = 0.55;
        columns->strainRatePerSecond[cellIndex] = 1.5e-15;
        columns->lithosphereFabric[cellIndex] = 0.80;
        columns->stratigraphy.activeUnitCount[cellIndex] = 3U;
        writeStratigraphicHorizonUnit(columns->stratigraphy, cellIndex, 0U,
                                      StratigraphicHorizonUnit{
                                          .maficSilicateMassPerAreaKilogramsPerSquareMeter = 2.0e5,
                                          .porosityFraction = 0.06F,
                                          .cementationFraction = 0.90F,
                                      });
        writeStratigraphicHorizonUnit(columns->stratigraphy, cellIndex, 1U,
                                      StratigraphicHorizonUnit{
                                          .felsicSilicateMassPerAreaKilogramsPerSquareMeter = 2.4e4,
                                          .coarseClasticMassPerAreaKilogramsPerSquareMeter = 2.4e4,
                                          .poreFluidMassPerAreaKilogramsPerSquareMeter = 1.2e3,
                                          .porosityFraction = 0.28F,
                                          .cementationFraction = 0.15F,
                                      });
        writeStratigraphicHorizonUnit(columns->stratigraphy, cellIndex, 2U,
                                      StratigraphicHorizonUnit{
                                          .felsicSilicateMassPerAreaKilogramsPerSquareMeter = 1.0e4,
                                          .coarseClasticMassPerAreaKilogramsPerSquareMeter = 1.0e4,
                                          .porosityFraction = 0.30F,
                                          .cementationFraction = 0.05F,
                                      });
    }
    refreshAllDerivedColumnAggregatesFromStratigraphy(*columns, &workQueue);
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        columns->elevationMeters[cellIndex] = 600.0;
        columns->soilRegolithMassKilograms[cellIndex] = 0.0;
    }
    columns->revision += 7U;
    auto sampleCopy = std::make_shared<std::remove_cvref_t<decltype(*baseSnapshot.sample)>>(*baseSnapshot.sample);
    sampleCopy->columns = columns;
    planetRun::Snapshot snapshot = baseSnapshot;
    snapshot.sample = sampleCopy;
    return snapshot;
}

bool checkLiveDaytimeArchiveCapTest() {
    using namespace derivean::engine::stratifiedContinuum;
    constexpr double earthRadiusMeters = 6'371'000.0;
    StratifiedMatterVolumeTileCache boundedCache{2U, 128.0, 3U};
    const StratifiedContinuumMaterialCatalog catalog = buildDefaultStratifiedContinuumCatalog();
    const std::array<double, maximumReactiveSoluteSpeciesCount> zeroSolutes{};
    const glm::dvec3 baseDirection{1.0, 0.0, 0.0};
    const glm::dvec3 eastAxis{0.0, 0.0, 1.0};
    const glm::dvec3 northAxis{0.0, 1.0, 0.0};

    for (std::uint32_t tileIndex = 0U; tileIndex < 8U; ++tileIndex) {
        std::vector<std::vector<StratifiedColumnSpan>> columns(16U);
        for (auto& column : columns) {
            column.push_back(makeStratifiedColumnSpan(0.0, 4.0, coarseSiliciclasticEndMemberSolidRowIndex, 0.25, 0.5,
                                                      0.0, 293.15, aqueousCarrierFluidRowIndex, 0.1, zeroSolutes,
                                                      catalog));
        }
        const StratifiedMatterVolumeTileKey key{explicitStratifiedTileCubeFaceIndex, 800U + tileIndex, 800U};
        const glm::dvec3 centerUnit =
            glm::normalize(baseDirection + ((200.0 * static_cast<double>(tileIndex)) / earthRadiusMeters) * eastAxis);
        boundedCache.registerMutableTile(buildExplicitStratifiedMatterVolumeTile(
            key, centerUnit, eastAxis, northAxis, earthRadiusMeters, 0.0, catalog,
            buildStratifiedVolumeFromColumnSpans(4U, 4U, 1.0, -2.0, -2.0, 0.0, std::move(columns), catalog)));
        static_cast<void>(boundedCache.mutateResidentTile(key, [tileIndex](StratifiedMatterVolumeTile& tile) {
            tile.volume.spans[0U].temperatureKelvin += static_cast<float>(tileIndex + 1U);
        }));
    }
    return boundedCache.residentTileCount() == 2U && boundedCache.archivedMutatedTileCount() == 3U &&
           boundedCache.containsArchivedTileKey({explicitStratifiedTileCubeFaceIndex, 805U, 800U}) &&
           !boundedCache.containsArchivedTileKey({explicitStratifiedTileCubeFaceIndex, 800U, 800U});
}

} // namespace derivean::engine::test
