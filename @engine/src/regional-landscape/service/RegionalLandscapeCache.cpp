#include "regional-landscape/service/RegionalLandscapeCache.hpp"

#include "regional-landscape/constant/RegionalLandscapeConstants.hpp"
#include "regional-landscape/fn/EvaluateRegionalMultiscaleField.hpp"
#include "regional-landscape/fn/RegionalCubeProjection.hpp"
#include "regional-landscape/fn/RegionalTileBlendSet.hpp"
#include "regional-landscape/fn/SampleRegionalLandscapeTile.hpp"
#include "regional-landscape/fn/SolveRegionalLandscapeTile.hpp"
#include "regional-landscape/schema/RegionalLandscapeTileData.hpp"
#include "regional-landscape/service/InternalMesoscaleTileCacheStore.hpp"
#include "stratigraphic-subgrid/constant/StratigraphicSubgridConstants.hpp"
#include "stratigraphic-subgrid/fn/ComputeParentColumnNormalization.hpp"

#include <algorithm>
#include <array>
#include <atomic>
#include <cmath>
#include <deque>
#include <memory>
#include <mutex>
#include <utility>
#include <vector>

namespace derivean::engine::regionalLandscape {

struct RegionalLandscapeCache::Implementation {
    RegionalLandscapeCacheConfiguration configuration{};
    bool isValid = false;
    bool hasColumnStratigraphy = false;
    std::uint32_t tilesPerCubeFace = referenceEarthTilesPerCubeFace;
    double approximateNodeSpacingMeters = 0.0;
    detail::SingleFlightLruTileStore<RegionalLandscapeTileData> regionalStore;
    mutable std::mutex columnNormalizationMutex;
    mutable std::deque<stratigraphicSubgrid::ParentColumnNormalizationScaleTable> columnNormalizationPool;
    mutable std::vector<const stratigraphicSubgrid::ParentColumnNormalizationScaleTable*>
        columnNormalizationLookupPointers;

    explicit Implementation(RegionalLandscapeCacheConfiguration inputConfiguration)
        : configuration(std::move(inputConfiguration)),
          regionalStore(std::max<std::size_t>(configuration.maximumCachedActiveTiles, 1U),
                        RegionalLandscapeTileData{.uniformZero = true,
                                                  .gridSide = regionalTileGridSide,
                                                  .coreOffset = regionalTileApronCells,
                                                  .coreCells = regionalTileCoreCells}) {
        isValid = configuration.grid != nullptr && configuration.sourceColumns != nullptr &&
                  configuration.grid->totalCellCount > 0U &&
                  configuration.sourceColumns->columnCount() == configuration.grid->totalCellCount &&
                  std::isfinite(configuration.planetRadiusMeters) && configuration.planetRadiusMeters > 0.0;
        hasColumnStratigraphy =
            isValid && configuration.sourceColumns->stratigraphy.columnCount == configuration.grid->totalCellCount &&
            !configuration.sourceColumns->stratigraphy.layers.empty();
        if (hasColumnStratigraphy) {
            columnNormalizationLookupPointers.assign(configuration.grid->totalCellCount, nullptr);
        }
        const double radiusMeters = isValid ? configuration.planetRadiusMeters : referenceEarthRadiusMeters;
        tilesPerCubeFace = computeRegionalTilesPerCubeFace(radiusMeters);
        approximateNodeSpacingMeters = computeApproximateRegionalNodeSpacingMeters(radiusMeters, tilesPerCubeFace);
    }
};

RegionalLandscapeCache::RegionalLandscapeCache(RegionalLandscapeCacheConfiguration configuration)
    : implementation_(std::make_unique<Implementation>(std::move(configuration))) {
}

RegionalLandscapeCache::~RegionalLandscapeCache() = default;

bool RegionalLandscapeCache::isValid() const noexcept {
    const Implementation* const implementationPointer = implementation_.get();
    return implementationPointer != nullptr && implementationPointer->isValid;
}

std::uint32_t RegionalLandscapeCache::tilesPerCubeFace() const noexcept {
    const Implementation* const implementationPointer = implementation_.get();
    return implementationPointer != nullptr ? implementationPointer->tilesPerCubeFace : referenceEarthTilesPerCubeFace;
}

double RegionalLandscapeCache::approximateNodeSpacingMeters() const noexcept {
    const Implementation* const implementationPointer = implementation_.get();
    return implementationPointer != nullptr ? implementationPointer->approximateNodeSpacingMeters : 0.0;
}

RegionalLandscapeSample RegionalLandscapeCache::sample(const glm::dvec3& unitDirection,
                                                       const RegionalLandscapeQueryContext& context) const {
    if (!isValid() || context.processFields == nullptr || !context.processFields->valid) {
        return {};
    }
    const double filterAttenuation = computeRegionalFilterWidthAttenuation(context.filterWidthMeters);
    if (!(filterAttenuation > 0.0)) {
        return {};
    }
    const RegionalTileBlendSet blendSet = evaluateRegionalTileBlendSet(
        unitDirection, implementation_->configuration.planetRadiusMeters, implementation_->tilesPerCubeFace);
    if (blendSet.count == 0U) {
        return {};
    }

    const RegionalTileSolveInputs regionalInputs{
        .grid = implementation_->configuration.grid.get(),
        .sourceColumns = implementation_->configuration.sourceColumns.get(),
        .queryContext = &context,
        .planetRadiusMeters = implementation_->configuration.planetRadiusMeters,
        .planetSeed = implementation_->configuration.planetSeed,
        .tilesPerCubeFace = implementation_->tilesPerCubeFace,
    };
    RegionalLandscapeSample regionalSample = implementation_->regionalStore.sampleBatch(
        blendSet,
        [&](const RegionalLandscapeTileKey& tileKey) {
            return solveRegionalLandscapeTile(tileKey, regionalInputs);
        },
        [&](const std::array<const RegionalLandscapeTileData*, maximumRegionalBlendTiles>& tilePointers) noexcept {
            return combineRegionalLandscapeTileSamples(blendSet, tilePointers, filterAttenuation);
        });
    if (regionalSample.applied) {
        regionalSample.multiscaleField = detail::evaluateRegionalSampleMultiscaleField(
            *implementation_->configuration.grid, *implementation_->configuration.sourceColumns, context, unitDirection,
            implementation_->configuration.planetRadiusMeters, implementation_->configuration.planetSeed);
        regionalSample.hasMultiscaleField = true;
        const multiscaleField::RegionalFieldSample& regionalField = regionalSample.multiscaleField.regional;
        regionalSample.prevailingWindEastNorth = {regionalField.prevailingWindEastComponent,
                                                  regionalField.prevailingWindNorthComponent};
        regionalSample.prevailingWindTangent = regionalField.prevailingWindTangent;
        regionalSample.prevailingWindSpeedMetersPerSecond = regionalField.prevailingWindSpeedMetersPerSecond;
        regionalSample.preservedImpactBasinWeight = regionalField.preservedImpactBasinWeight;
        regionalSample.preservedImpactBasinRadiusMeters = regionalField.preservedImpactBasinRadiusMeters;
        regionalSample.preservedImpactBasinRadialNormalized = regionalField.preservedImpactBasinRadialNormalized;
        regionalSample.preservedImpactBasinOffsetTangent = regionalField.preservedImpactBasinOffsetTangent;
    }
    return regionalSample;
}

const stratigraphicSubgrid::ParentColumnNormalizationScaleTable* RegionalLandscapeCache::
    acquireColumnNormalizationScaleTable(std::uint32_t parentColumnIndex) const {
    const Implementation* const implementationPointer = implementation_.get();
    if (implementationPointer == nullptr || !implementationPointer->hasColumnStratigraphy ||
        parentColumnIndex >= implementationPointer->columnNormalizationLookupPointers.size()) {
        return nullptr;
    }
    std::atomic_ref<const stratigraphicSubgrid::ParentColumnNormalizationScaleTable*> slotReference(
        implementationPointer->columnNormalizationLookupPointers[parentColumnIndex]);
    if (const auto* cachedTable = slotReference.load(std::memory_order_acquire); cachedTable != nullptr) {
        return cachedTable;
    }
    stratigraphicSubgrid::ParentColumnNormalizationScaleTable computed =
        stratigraphicSubgrid::computeParentColumnNormalizationScaleTable(
            *implementationPointer->configuration.sourceColumns, parentColumnIndex,
            stratigraphicSubgrid::defaultSubgridCellSpacingMeters, implementationPointer->configuration.planetSeed);
    std::scoped_lock lock(implementationPointer->columnNormalizationMutex);
    if (const auto* existingTable = slotReference.load(std::memory_order_relaxed); existingTable != nullptr) {
        return existingTable;
    }
    const auto* publishedTable = &implementationPointer->columnNormalizationPool.emplace_back(computed);
    slotReference.store(publishedTable, std::memory_order_release);
    return publishedTable;
}

RegionalLandscapeCacheStatistics RegionalLandscapeCache::statistics() const noexcept {
    const Implementation* const implementationPointer = implementation_.get();
    return implementationPointer != nullptr ? implementationPointer->regionalStore.statistics()
                                            : RegionalLandscapeCacheStatistics{};
}

RegionalLandscapeCacheStatistics RegionalLandscapeCache::mesoscaleStatistics() const noexcept {
    return {};
}

} // namespace derivean::engine::regionalLandscape
