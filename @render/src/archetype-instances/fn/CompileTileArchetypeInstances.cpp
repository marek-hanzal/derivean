#include "archetype-instances/fn/CompileTileArchetypeInstances.hpp"

#include "archetype-instances/constant/ArchetypeInstanceConstants.hpp"
#include "archetype-instances/fn/InternalArchetypeInstancePacking.hpp"
#include "archetype-instances/fn/InternalArchetypeInstanceSupport.hpp"
#include "sparse-sdf/fn/QueryColumnContextClipmapEnvelope.hpp"
#include "terrain-archetypes/constant/ArchetypeConstants.hpp"
#include "terrain-archetypes/fn/EvaluateMicroClutterArchetype.hpp"
#include "terrain-archetypes/schema/ArchetypeDebugSettings.hpp"
#include "terrain-archetypes/schema/ArchetypeLodContext.hpp"
#include "terrain-archetypes/schema/LiveArchetypeEvents.hpp"
#include "terrain-archetypes/schema/MicroClutterTileBounds.hpp"

#include <algorithm>
#include <array>
#include <cstddef>
#include <cstdint>
#include <glm/vec3.hpp>
#include <vector>

namespace derivean::render::archetypeInstances {
namespace {

using CategoryRecordScratch = std::array<std::vector<ArchetypeInstanceGpuRecord>, archetypeInstanceCategoryCount>;

[[nodiscard]] CategoryRecordScratch& acquireThreadLocalCategoryScratch() noexcept {
    thread_local CategoryRecordScratch scratch{};
    for (auto& categoryRecords : scratch) {
        categoryRecords.clear();
    }
    return scratch;
}

[[nodiscard]] engine::terrainArchetypes::MicroClutterTileBounds buildChartMicroClutterBounds(
    std::int32_t tileWestMeters, std::int32_t tileNorthMeters, std::int32_t tileEdgeMeters,
    const engine::surfaceExplorer::SurfaceExplorer& explorer, double planetRadiusMeters) noexcept {
    return engine::terrainArchetypes::MicroClutterTileBounds{
        .chartOriginUnitDirection = {explorer.up.x, explorer.up.y, explorer.up.z},
        .chartEastUnit = {explorer.east.x, explorer.east.y, explorer.east.z},
        .chartSouthUnit = {explorer.south.x, explorer.south.y, explorer.south.z},
        .westMeters = static_cast<double>(tileWestMeters),
        .northMeters = static_cast<double>(tileNorthMeters),
        .edgeMeters = static_cast<double>(tileEdgeMeters),
        .planetRadiusMeters = planetRadiusMeters,
    };
}

[[nodiscard]] engine::terrainArchetypes::ArchetypeLodContext buildTileClutterLodContext(
    std::int32_t tileEdgeMeters, std::uint32_t tileLodLevel) noexcept {
    const double edgeMeters = static_cast<double>(tileEdgeMeters);
    return engine::terrainArchetypes::ArchetypeLodContext{
        .lodLevel = tileLodLevel,
        .tileEdgeMeters = edgeMeters,
        .distanceToObserverMeters = 0.0,
        .horizontalFilterWidthMeters = std::max(edgeMeters / 64.0, 0.25),
        .metersPerPixel = 0.01,
    };
}

template <typename SupportSampler>
void seatAndPackScatteredTileRecords(
    std::span<const engine::terrainArchetypes::ArchetypeInstanceRecord> scatteredRecords,
    const engine::surfaceExplorer::SurfaceExplorer& explorer, double planetRadiusMeters,
    SupportSampler&& sampleSupportAtChart, CompiledTileArchetypeInstances& compiledOut) {
    if (scatteredRecords.empty()) {
        return;
    }
    CategoryRecordScratch& perCategoryRecords = acquireThreadLocalCategoryScratch();
    for (const engine::terrainArchetypes::ArchetypeInstanceRecord& instanceRecord : scatteredRecords) {
        const std::uint32_t categoryIndex = resolveArchetypeInstanceCategoryIndex(instanceRecord.categoryCode);
        if (categoryIndex >= archetypeInstanceCategoryCount || !(instanceRecord.scaleMeters > 0.0f)) {
            continue;
        }
        double chartEastMeters = 0.0;
        double chartSouthMeters = 0.0;
        double rawElevationMeters = 0.0;
        if (!detail::projectWorldPositionToChartCoordinates(instanceRecord.positionMeters, explorer, planetRadiusMeters,
                                                            chartEastMeters, chartSouthMeters, rawElevationMeters)) {
            continue;
        }
        const detail::ChartSurfaceSupportSample support = sampleSupportAtChart(chartEastMeters, chartSouthMeters);
        if (!support.valid) {
            continue;
        }
        const glm::vec3 alignedNormal = detail::resolveChartAlignedInstanceNormal(
            instanceRecord.normalUnit, explorer, chartEastMeters, chartSouthMeters, planetRadiusMeters,
            support.chartNormalUnit, instanceRecord.categoryCode);
        perCategoryRecords[categoryIndex].push_back(detail::buildPackedGpuInstanceRecord(
            instanceRecord, chartEastMeters, chartSouthMeters, support.elevationMeters, alignedNormal));
    }
    detail::finalizeBucketedTileInstances(perCategoryRecords, compiledOut);
}

} // namespace

void compileClipmapTileArchetypeInstances(std::int32_t tileWestMeters, std::int32_t tileNorthMeters,
                                          std::int32_t tileEdgeMeters, std::uint32_t tileLodLevel,
                                          const engine::surfaceExplorer::SurfaceExplorer& explorer,
                                          const engine::surfaceExplorer::SurfaceRelief& relief,
                                          double planetRadiusMeters,
                                          const sparseSdf::ColumnContextClipmapState& columnContextClipmap,
                                          CompiledTileArchetypeInstances& compiledOut) {
    compiledOut.clear();
    if (tileLodLevel > engine::terrainArchetypes::microClutterMaximumLodLevel || tileEdgeMeters <= 0 ||
        !(planetRadiusMeters > 0.0) || !relief.planetaryCells || !relief.planetaryCells->grid) {
        return;
    }

    const auto tileBounds =
        buildChartMicroClutterBounds(tileWestMeters, tileNorthMeters, tileEdgeMeters, explorer, planetRadiusMeters);
    const auto lodContext = buildTileClutterLodContext(tileEdgeMeters, tileLodLevel);
    constexpr engine::terrainArchetypes::ArchetypeDebugSettings clutterSettings{.enableFluidChannel = false};
    const std::vector<engine::terrainArchetypes::ArchetypeInstanceRecord> scatteredRecords =
        engine::terrainArchetypes::evaluateMicroClutterTileInstances(tileBounds, relief, lodContext, {},
                                                                     clutterSettings);

    seatAndPackScatteredTileRecords(
        scatteredRecords, explorer, planetRadiusMeters,
        [&](double chartEastMeters, double chartSouthMeters) noexcept {
            double elevationMeters = 0.0;
            glm::vec3 chartNormalUnit{0.0f, 1.0f, 0.0f};
            const bool valid = sparseSdf::sampleColumnContextBilinearSurfaceSupport(
                columnContextClipmap, chartEastMeters, chartSouthMeters, elevationMeters, chartNormalUnit);
            return detail::ChartSurfaceSupportSample{
                .elevationMeters = elevationMeters,
                .chartNormalUnit = chartNormalUnit,
                .valid = valid,
            };
        },
        compiledOut);
}

void packExplicitArchetypeInstanceRecords(
    std::span<const engine::terrainArchetypes::ArchetypeInstanceRecord> sourceRecords,
    const engine::surfaceExplorer::SurfaceExplorer& explorer, double planetRadiusMeters,
    CompiledTileArchetypeInstances& compiledOut) {
    compiledOut.clear();
    if (sourceRecords.empty() || !(planetRadiusMeters > 0.0)) {
        return;
    }
    CategoryRecordScratch& perCategoryRecords = acquireThreadLocalCategoryScratch();
    for (const auto& sourceRecord : sourceRecords) {
        const std::uint32_t categoryIndex = resolveArchetypeInstanceCategoryIndex(sourceRecord.categoryCode);
        if (categoryIndex >= archetypeInstanceCategoryCount || !(sourceRecord.scaleMeters > 0.0f)) {
            continue;
        }
        double chartEastMeters = 0.0;
        double chartSouthMeters = 0.0;
        double radialElevationMeters = 0.0;
        if (!detail::projectWorldPositionToChartCoordinates(sourceRecord.positionMeters, explorer, planetRadiusMeters,
                                                            chartEastMeters, chartSouthMeters, radialElevationMeters)) {
            continue;
        }
        const glm::vec3 alignedNormal = detail::resolveChartAlignedInstanceNormal(
            sourceRecord.normalUnit, explorer, chartEastMeters, chartSouthMeters, planetRadiusMeters,
            glm::vec3{0.0f, 1.0f, 0.0f}, sourceRecord.categoryCode);
        perCategoryRecords[categoryIndex].push_back(detail::buildPackedGpuInstanceRecord(
            sourceRecord, chartEastMeters, chartSouthMeters, radialElevationMeters, alignedNormal));
    }
    detail::finalizeBucketedTileInstances(perCategoryRecords, compiledOut);
}

} // namespace derivean::render::archetypeInstances
