#include "archetype-instances/fn/CompileTileArchetypeInstances.hpp"

#include "archetype-instances/constant/ArchetypeInstanceConstants.hpp"
#include "archetype-instances/fn/InternalArchetypeInstancePacking.hpp"
#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"
#include "terrain-archetypes/constant/ArchetypeConstants.hpp"
#include "terrain-archetypes/fn/EvaluateArchetypeHierarchy.hpp"
#include "terrain-archetypes/fn/SampleWorldArchetypeContext.hpp"
#include "terrain-archetypes/schema/ArchetypeDebugSettings.hpp"
#include "terrain-archetypes/schema/ArchetypeLodContext.hpp"
#include "terrain-archetypes/schema/LiveArchetypeEvents.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"

#include <algorithm>
#include <array>
#include <cstddef>
#include <cstdint>
#include <glm/geometric.hpp>
#include <glm/vec3.hpp>
#include <limits>
#include <vector>

namespace derivean::render::archetypeInstances {
namespace {

constexpr std::int32_t canonicalSubCellEdgeMeters = 16;

template <typename SupportSampler>
void appendEvaluatedSubCellInstances(
    const engine::terrainArchetypes::WorldArchetypeContext& subCellContext, double subCellElevationMeters,
    std::uint32_t tileLodLevel, const engine::surfaceExplorer::SurfaceExplorer& explorer, double planetRadiusMeters,
    SupportSampler&& sampleSupportAtChart,
    std::array<std::vector<ArchetypeInstanceGpuRecord>, archetypeInstanceCategoryCount>& perCategoryRecordsInOut) {
    using namespace engine::terrainArchetypes;
    const core::Vector3Double subCellOriginMeters =
        core::scaleVector(subCellContext.unitDirection, planetRadiusMeters + subCellElevationMeters);
    const ArchetypeLodContext canonicalMicroLodContext{
        .lodLevel = tileLodLevel,
        .tileEdgeMeters = static_cast<double>(canonicalSubCellEdgeMeters),
        .distanceToObserverMeters = 0.0,
        .horizontalFilterWidthMeters = static_cast<double>(canonicalSubCellEdgeMeters) / 64.0,
        .metersPerPixel = 0.01,
    };
    constexpr ArchetypeDebugSettings microInstanceDebugSettings{
        .enableFluidChannel = false,
    };
    const ArchetypeCompositeSample compositeSample =
        evaluateArchetypeHierarchy(subCellOriginMeters, subCellContext, LiveArchetypeEvents{}, canonicalMicroLodContext,
                                   microInstanceDebugSettings);
    for (const ArchetypeInstanceRecord& instanceRecord : compositeSample.instances) {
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
        perCategoryRecordsInOut[categoryIndex].push_back(detail::buildPackedGpuInstanceRecord(
            instanceRecord, chartEastMeters, chartSouthMeters, support.elevationMeters, alignedNormal));
    }
}

} // namespace

void compileCdlodTileArchetypeInstances(
    std::int32_t tileWestMeters, std::int32_t tileNorthMeters, std::int32_t tileEdgeMeters, std::uint32_t tileLodLevel,
    std::uint32_t tileCellsPerSide, const engine::surfaceExplorer::SurfaceExplorer& explorer, double planetRadiusMeters,
    std::span<const engine::terrainArchetypes::WorldArchetypeContext> interiorContexts,
    std::span<const double> haloFineElevations, std::uint32_t haloGridSide, double vertexSpacingMeters,
    CompiledTileArchetypeInstances& compiledOut) {
    compiledOut.clear();
    if (tileLodLevel > engine::terrainArchetypes::microClutterMaximumLodLevel || tileEdgeMeters <= 0 ||
        tileCellsPerSide == 0U || !(planetRadiusMeters > 0.0) || !(vertexSpacingMeters > 0.0)) {
        return;
    }
    const std::uint32_t gridPointsPerSide = tileCellsPerSide + 1U;
    if (interiorContexts.size() < static_cast<std::size_t>(gridPointsPerSide) * gridPointsPerSide) {
        return;
    }

    const std::uint32_t subCellsPerSide =
        static_cast<std::uint32_t>(std::max(1, tileEdgeMeters / canonicalSubCellEdgeMeters));
    const double originEastMeters = static_cast<double>(tileWestMeters);
    const double originSouthMeters = static_cast<double>(tileNorthMeters);
    std::array<std::vector<ArchetypeInstanceGpuRecord>, archetypeInstanceCategoryCount> perCategoryRecords{};

    const auto sampleSupport = [&](double chartEastMeters, double chartSouthMeters) noexcept {
        return detail::sampleCdlodHeightfieldSupport(chartEastMeters, chartSouthMeters, originEastMeters,
                                                     originSouthMeters, tileCellsPerSide, vertexSpacingMeters,
                                                     haloFineElevations, haloGridSide);
    };

    for (std::uint32_t subSouth = 0U; subSouth < subCellsPerSide; ++subSouth) {
        const std::uint32_t gridSouth = ((2U * subSouth + 1U) * tileCellsPerSide) / (2U * subCellsPerSide);
        for (std::uint32_t subEast = 0U; subEast < subCellsPerSide; ++subEast) {
            const std::uint32_t gridEast = ((2U * subEast + 1U) * tileCellsPerSide) / (2U * subCellsPerSide);
            const std::size_t contextSlot = static_cast<std::size_t>(gridSouth) * gridPointsPerSide + gridEast;
            const std::size_t haloSlot = static_cast<std::size_t>(gridSouth + 1U) * haloGridSide + (gridEast + 1U);
            if (haloSlot >= haloFineElevations.size()) {
                continue;
            }
            appendEvaluatedSubCellInstances(interiorContexts[contextSlot], haloFineElevations[haloSlot], tileLodLevel,
                                            explorer, planetRadiusMeters, sampleSupport, perCategoryRecords);
        }
    }
    detail::finalizeBucketedTileInstances(perCategoryRecords, compiledOut);
}

void compileVolumetricTileArchetypeInstances(
    std::int32_t tileWestMeters, std::int32_t tileNorthMeters, std::int32_t tileEdgeMeters, std::uint32_t tileLodLevel,
    const engine::surfaceExplorer::SurfaceExplorer& explorer, const engine::surfaceExplorer::SurfaceRelief& relief,
    double planetRadiusMeters, std::span<const world::VolumetricTerrainGpuVertex> volumetricVertices,
    std::span<const std::uint16_t> volumetricPaddedIndices,
    std::span<const VolumetricSupportSubDrawRange> volumetricSubDraws, CompiledTileArchetypeInstances& compiledOut) {
    compiledOut.clear();
    if (tileLodLevel > engine::terrainArchetypes::microClutterMaximumLodLevel || tileEdgeMeters <= 0 ||
        !(planetRadiusMeters > 0.0) || volumetricVertices.empty() || volumetricSubDraws.empty()) {
        return;
    }

    const std::uint32_t subCellsPerSide =
        static_cast<std::uint32_t>(std::max(1, tileEdgeMeters / canonicalSubCellEdgeMeters));
    const double subCellEdgeMeters = static_cast<double>(tileEdgeMeters) / static_cast<double>(subCellsPerSide);
    std::uint32_t triangleHint = std::numeric_limits<std::uint32_t>::max();
    const engine::terrainArchetypes::LiveArchetypeEvents liveEvents{};
    std::array<std::vector<ArchetypeInstanceGpuRecord>, archetypeInstanceCategoryCount> perCategoryRecords{};

    const auto sampleSupport = [&](double chartEastMeters, double chartSouthMeters) noexcept {
        return detail::sampleVolumetricSurfaceSupport(chartEastMeters, chartSouthMeters, volumetricVertices,
                                                      volumetricPaddedIndices, volumetricSubDraws);
    };

    for (std::uint32_t subSouth = 0U; subSouth < subCellsPerSide; ++subSouth) {
        const double centerSouthMeters =
            static_cast<double>(tileNorthMeters) + (static_cast<double>(subSouth) + 0.5) * subCellEdgeMeters;
        for (std::uint32_t subEast = 0U; subEast < subCellsPerSide; ++subEast) {
            const double centerEastMeters =
                static_cast<double>(tileWestMeters) + (static_cast<double>(subEast) + 0.5) * subCellEdgeMeters;
            const glm::dvec3 directionWorld = glm::normalize(engine::surfaceExplorer::surfaceDirectionToWorld(
                explorer, {centerEastMeters / planetRadiusMeters, 1.0, centerSouthMeters / planetRadiusMeters}));
            const auto worldContext = engine::terrainArchetypes::sampleWorldArchetypeContextDirect(
                relief, core::Vector3Double{directionWorld.x, directionWorld.y, directionWorld.z}, planetRadiusMeters,
                triangleHint, liveEvents);
            const detail::ChartSurfaceSupportSample centerSupport = sampleSupport(centerEastMeters, centerSouthMeters);
            const double originElevationMeters =
                centerSupport.valid ? centerSupport.elevationMeters : worldContext.elevationMeters;
            appendEvaluatedSubCellInstances(worldContext, originElevationMeters, tileLodLevel, explorer,
                                            planetRadiusMeters, sampleSupport, perCategoryRecords);
        }
    }
    detail::finalizeBucketedTileInstances(perCategoryRecords, compiledOut);
}

void packExplicitArchetypeInstanceRecords(
    std::span<const engine::terrainArchetypes::ArchetypeInstanceRecord> sourceRecords,
    const engine::surfaceExplorer::SurfaceExplorer& explorer, double planetRadiusMeters,
    CompiledTileArchetypeInstances& compiledOut) {
    compiledOut.clear();
    if (sourceRecords.empty() || !(planetRadiusMeters > 0.0)) {
        return;
    }
    std::array<std::vector<ArchetypeInstanceGpuRecord>, archetypeInstanceCategoryCount> perCategoryRecords{};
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
