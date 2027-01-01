#include "regional-landscape/service/RegionalLandscapeCache.hpp"

#include "regional-landscape/constant/RegionalLandscapeConstants.hpp"
#include "regional-landscape/fn/EvaluateMesoscaleFocusHandoff.hpp"
#include "regional-landscape/fn/EvaluateRegionalMultiscaleField.hpp"
#include "regional-landscape/fn/InternalSampleAuthoritativeProfile.hpp"
#include "regional-landscape/fn/MesoscaleTileBlendSet.hpp"
#include "regional-landscape/fn/RegionalCubeProjection.hpp"
#include "regional-landscape/fn/RegionalTileBlendSet.hpp"
#include "regional-landscape/fn/SampleMesoscaleStratifiedTile.hpp"
#include "regional-landscape/fn/SampleRegionalLandscapeTile.hpp"
#include "regional-landscape/fn/SolveMesoscaleStratifiedTile.hpp"
#include "regional-landscape/fn/SolveRegionalLandscapeTile.hpp"
#include "regional-landscape/schema/MesoscaleStratifiedTileData.hpp"
#include "regional-landscape/schema/RegionalLandscapeTileData.hpp"
#include "regional-landscape/service/InternalMesoscaleTileCacheStore.hpp"
#include "stratigraphic-subgrid/constant/StratigraphicSubgridConstants.hpp"
#include "stratigraphic-subgrid/fn/ComputeParentColumnNormalization.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <memory>
#include <mutex>
#include <unordered_map>
#include <utility>

namespace derivean::engine::regionalLandscape {

struct RegionalLandscapeCache::Implementation {
    RegionalLandscapeCacheConfiguration configuration{};
    bool valid = false;
    bool hasColumnStratigraphy = false;
    std::uint32_t tilesPerCubeFace = referenceEarthTilesPerCubeFace;
    std::uint32_t mesoscaleTilesPerCubeFace = referenceEarthTilesPerCubeFace * mesoscaleSubdivisionsPerRegionalTile;
    double approximateNodeSpacingMeters = 0.0;
    detail::SingleFlightLruTileStore<RegionalLandscapeTileData> regionalStore;
    detail::SingleFlightLruTileStore<MesoscaleStratifiedTileData> mesoscaleStore;
    mutable std::mutex columnNormalizationMutex;
    mutable std::unordered_map<std::uint32_t,
                               std::shared_ptr<const stratigraphicSubgrid::ParentColumnNormalizationScaleTable>>
        columnNormalizationTables;

    explicit Implementation(RegionalLandscapeCacheConfiguration inputConfiguration)
        : configuration(std::move(inputConfiguration)),
          regionalStore(std::max<std::size_t>(configuration.maximumCachedActiveTiles, 1U),
                        RegionalLandscapeTileData{
                            .uniformZero = true,
                            .gridSide = regionalTileGridSide,
                            .coreOffset = regionalTileApronCells,
                            .coreCells = regionalTileCoreCells,
                            .nodeSpacingMeters = 0.0,
                            .nodes = {},
                        }),
          mesoscaleStore(defaultMaximumCachedMesoscaleTiles, MesoscaleStratifiedTileData{
                                                                 .uniformZero = true,
                                                                 .gridSide = mesoscaleTileGridSide,
                                                                 .coreOffset = mesoscaleTileApronCells,
                                                                 .coreCells = mesoscaleTileCoreCells,
                                                                 .nodeSpacingMeters = 0.0,
                                                                 .nodes = {},
                                                             }) {
        valid = configuration.grid != nullptr && configuration.sourceColumns != nullptr &&
                configuration.grid->totalCellCount > 0U &&
                configuration.sourceColumns->columnCount() == configuration.grid->totalCellCount &&
                std::isfinite(configuration.planetRadiusMeters) && configuration.planetRadiusMeters > 0.0;
        hasColumnStratigraphy =
            valid && configuration.sourceColumns->stratigraphy.columnCount == configuration.grid->totalCellCount &&
            !configuration.sourceColumns->stratigraphy.layers.empty();
        const double radiusMeters = valid ? configuration.planetRadiusMeters : referenceEarthRadiusMeters;
        tilesPerCubeFace = computeRegionalTilesPerCubeFace(radiusMeters);
        mesoscaleTilesPerCubeFace = computeMesoscaleTilesPerCubeFace(tilesPerCubeFace);
        approximateNodeSpacingMeters = computeApproximateRegionalNodeSpacingMeters(radiusMeters, tilesPerCubeFace);
    }
};

RegionalLandscapeCache::RegionalLandscapeCache(RegionalLandscapeCacheConfiguration configuration)
    : implementation_(std::make_unique<Implementation>(std::move(configuration))) {
}

RegionalLandscapeCache::~RegionalLandscapeCache() = default;

bool RegionalLandscapeCache::isValid() const noexcept {
    const Implementation* const implementationPointer = implementation_.get();
    return implementationPointer != nullptr && implementationPointer->valid;
}

std::uint32_t RegionalLandscapeCache::tilesPerCubeFace() const noexcept {
    const Implementation* const implementationPointer = implementation_.get();
    return implementationPointer != nullptr ? implementationPointer->tilesPerCubeFace : referenceEarthTilesPerCubeFace;
}

double RegionalLandscapeCache::approximateNodeSpacingMeters() const noexcept {
    const Implementation* const implementationPointer = implementation_.get();
    return implementationPointer != nullptr ? implementationPointer->approximateNodeSpacingMeters : 0.0;
}

MesoscaleStratifiedSample RegionalLandscapeCache::sampleMesoscaleStratified(
    const glm::dvec3& unitDirection, const RegionalLandscapeQueryContext& context) const {
    if (!isValid() || !implementation_->hasColumnStratigraphy || context.processFields == nullptr ||
        !context.processFields->valid) {
        return {};
    }
    const double effectiveMesoscaleFilterWidthMeters =
        context.mesoscaleFilterWidthMeters >= 0.0 ? context.mesoscaleFilterWidthMeters : context.filterWidthMeters;
    const double filterHandoff = computeMesoscaleFilterWidthHandoffWeight(effectiveMesoscaleFilterWidthMeters);
    const MesoscaleFocusHandoffEvaluation focusHandoff = evaluateMesoscaleFocusHandoffWeightAndGradient(
        context.mesoscaleFocusDomain, unitDirection, implementation_->configuration.planetRadiusMeters);
    const double handoffWeight = filterHandoff * focusHandoff.weight;
    const glm::dvec2 handoffGradientEastNorth = filterHandoff * focusHandoff.gradientEastNorth;
    if (!(handoffWeight > 0.0)) {
        return {};
    }
    const RegionalTileBlendSet blendSet = evaluateMesoscaleTileBlendSet(
        unitDirection, implementation_->configuration.planetRadiusMeters, implementation_->mesoscaleTilesPerCubeFace);
    if (blendSet.count == 0U) {
        return {};
    }
    const MesoscaleTileSolveInputs solveInputs{
        .grid = implementation_->configuration.grid.get(),
        .sourceColumns = implementation_->configuration.sourceColumns.get(),
        .regionalCache = this,
        .queryContext = &context,
        .planetRadiusMeters = implementation_->configuration.planetRadiusMeters,
        .planetSeed = implementation_->configuration.planetSeed,
        .mesoscaleTilesPerCubeFace = implementation_->mesoscaleTilesPerCubeFace,
    };
    std::array<std::shared_ptr<const MesoscaleStratifiedTileData>, 12U> tileHandles{};
    std::array<const MesoscaleStratifiedTileData*, 12U> tilePointers{};
    for (std::uint32_t entryIndex = 0U; entryIndex < blendSet.count; ++entryIndex) {
        const RegionalLandscapeTileKey& tileKey = blendSet.entries[entryIndex].tileKey;
        tileHandles[entryIndex] = implementation_->mesoscaleStore.acquireTile(tileKey, [&]() {
            return solveMesoscaleStratifiedTile(tileKey, solveInputs);
        });
        tilePointers[entryIndex] = tileHandles[entryIndex].get();
    }
    return combineMesoscaleStratifiedTileSamples(blendSet, tilePointers, handoffWeight, handoffGradientEastNorth);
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
    std::array<std::shared_ptr<const RegionalLandscapeTileData>, 12U> tileHandles{};
    std::array<const RegionalLandscapeTileData*, 12U> tilePointers{};
    for (std::uint32_t entryIndex = 0U; entryIndex < blendSet.count; ++entryIndex) {
        const RegionalLandscapeTileKey& tileKey = blendSet.entries[entryIndex].tileKey;
        tileHandles[entryIndex] = implementation_->regionalStore.acquireTile(tileKey, [&]() {
            return solveRegionalLandscapeTile(tileKey, regionalInputs);
        });
        tilePointers[entryIndex] = tileHandles[entryIndex].get();
    }
    RegionalLandscapeSample regionalSample =
        combineRegionalLandscapeTileSamples(blendSet, tilePointers, filterAttenuation);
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
    if (regionalSample.applied && context.enableMesoscaleStratifiedRefinement &&
        implementation_->hasColumnStratigraphy) {
        const MesoscaleStratifiedSample mesoscale = sampleMesoscaleStratified(unitDirection, context);
        if (mesoscale.applied) {
            regionalSample.elevationDeltaMeters += mesoscale.elevationDeltaMeters;
            regionalSample.gradientEastNorth += mesoscale.gradientEastNorth;
            regionalSample.mesoscaleStratified = mesoscale;
        }
    }
    return regionalSample;
}

std::shared_ptr<const stratigraphicSubgrid::ParentColumnNormalizationScaleTable> RegionalLandscapeCache::
    acquireColumnNormalizationScaleTable(std::uint32_t parentColumnIndex) const {
    const Implementation* const implementationPointer = implementation_.get();
    if (implementationPointer == nullptr || !implementationPointer->hasColumnStratigraphy ||
        parentColumnIndex >= implementationPointer->configuration.sourceColumns->columnCount()) {
        return {};
    }
    {
        std::scoped_lock lock(implementationPointer->columnNormalizationMutex);
        const auto iterator = implementationPointer->columnNormalizationTables.find(parentColumnIndex);
        if (iterator != implementationPointer->columnNormalizationTables.end()) {
            return iterator->second;
        }
    }
    auto computed = std::make_shared<stratigraphicSubgrid::ParentColumnNormalizationScaleTable>(
        stratigraphicSubgrid::computeParentColumnNormalizationScaleTable(
            *implementationPointer->configuration.sourceColumns, parentColumnIndex,
            stratigraphicSubgrid::defaultSubgridCellSpacingMeters, implementationPointer->configuration.planetSeed));
    std::scoped_lock lock(implementationPointer->columnNormalizationMutex);
    const auto [iterator, inserted] =
        implementationPointer->columnNormalizationTables.emplace(parentColumnIndex, std::move(computed));
    return iterator->second;
}

RegionalLandscapeCacheStatistics RegionalLandscapeCache::statistics() const noexcept {
    const Implementation* const implementationPointer = implementation_.get();
    return implementationPointer != nullptr ? implementationPointer->regionalStore.statistics()
                                            : RegionalLandscapeCacheStatistics{};
}

RegionalLandscapeCacheStatistics RegionalLandscapeCache::mesoscaleStatistics() const noexcept {
    const Implementation* const implementationPointer = implementation_.get();
    return implementationPointer != nullptr ? implementationPointer->mesoscaleStore.statistics()
                                            : RegionalLandscapeCacheStatistics{};
}

bool RegionalLandscapeCache::sampleAuthoritativeHorizonProfile(const glm::dvec3& unitDirection,
                                                               mesoscaleIncision::StratifiedHorizonProfile& profileOut,
                                                               double& macroReferenceElevationMetersOut) const {
    if (!isValid() || !implementation_->hasColumnStratigraphy) {
        profileOut = {};
        macroReferenceElevationMetersOut = 0.0;
        return false;
    }
    return detail::evaluatePlanetAnchoredHorizonProfile(
        *implementation_->configuration.grid, *implementation_->configuration.sourceColumns, *this,
        implementation_->configuration.planetRadiusMeters, implementation_->configuration.planetSeed, unitDirection,
        profileOut, macroReferenceElevationMetersOut);
}

} // namespace derivean::engine::regionalLandscape
