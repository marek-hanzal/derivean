// Cohesive Voronoi radial-column MaterialFields geometry, snapshot builder, and O(log N) point/ray queries (267 lines).
#include "matter/fn/MaterialFields.hpp"

#include "matter/fn/ColumnGeometry.hpp"
#include "sphere-bvh/fn/BuildSphereBvh.hpp"
#include "sphere-bvh/fn/QuerySphereBvh.hpp"
#include "vector/fn/SphericalGeometry.hpp"
#include "voronoi-sphere/location/fn/LocateDelaunayCell.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <numbers>
#include <utility>

namespace derivean::world {

namespace {

[[nodiscard]] SurfaceReference computeSurfaceReference(const MaterialFields& fields) noexcept {
    SurfaceReference reference{};
    const auto& grid = *fields.grid;
    const std::size_t columnCount = fields.surfaceRadiusMeters.size();
    if (columnCount == 0U) {
        return reference;
    }

    double minimumRadius = std::numeric_limits<double>::max();
    double maximumRadius = 0.0;
    CompensatedSum solidAngleWeightedRadiusSum{};
    CompensatedSum solidAngleSum{};
    CompensatedSum totalVolumeSum{};

    accumulate(totalVolumeSum, fields.volumeCubicMeters[0]);
    for (std::size_t columnIndex = 0U; columnIndex < columnCount; ++columnIndex) {
        const double radius = fields.surfaceRadiusMeters[columnIndex];
        const double solidAngle = grid.cellSolidAnglesSteradians[columnIndex];
        minimumRadius = std::min(minimumRadius, radius);
        maximumRadius = std::max(maximumRadius, radius);
        accumulate(solidAngleWeightedRadiusSum, radius * solidAngle);
        accumulate(solidAngleSum, solidAngle);
        for (std::uint32_t layerIndex = 0U; layerIndex < fields.radialLayerCount; ++layerIndex) {
            const std::uint32_t index =
                columnCellIndex(static_cast<std::uint32_t>(columnIndex), layerIndex, fields.radialLayerCount);
            accumulate(totalVolumeSum, fields.volumeCubicMeters[index]);
        }
    }

    const double totalVolume = combined(totalVolumeSum);
    const double totalSolidAngle = combined(solidAngleSum);
    reference.minimumSurfaceRadiusMeters = minimumRadius;
    reference.maximumSurfaceRadiusMeters = maximumRadius;
    reference.meanSurfaceRadiusMeters =
        totalSolidAngle > 0.0 ? combined(solidAngleWeightedRadiusSum) / totalSolidAngle : 0.0;
    reference.totalVolumeCubicMeters = totalVolume;
    reference.equalVolumeRadiusMeters =
        totalVolume > 0.0 ? std::cbrt((3.0 * totalVolume) / (4.0 * std::numbers::pi)) : 0.0;
    return reference;
}

} // namespace

double cellMassKilograms(const MaterialFields& fields, std::size_t cellIndex) noexcept {
    CompensatedSum total{};
    for (const auto& entry : componentsAt(fields, cellIndex)) {
        accumulate(total, entry.kilograms);
    }
    return combined(total);
}

PointProperties pointProperties(const MaterialFields& fields, std::size_t cellIndex) noexcept {
    const double volume = fields.volumeCubicMeters[cellIndex];
    const double mass = cellMassKilograms(fields, cellIndex);
    const double inverseMass = mass > 0.0 ? (1.0 / mass) : 0.0;
    return PointProperties{
        .point = static_cast<std::uint32_t>(cellIndex),
        .volumeCubicMeters = volume,
        .massKilograms = mass,
        .densityKilogramsPerCubicMeter = volume > 0.0 ? (mass / volume) : 0.0,
        .velocityMetersPerSecond = scaleVector(fields.momentumKilogramMetersPerSecond[cellIndex], inverseMass),
    };
}

std::expected<void, std::string> validateMaterialFields(const MaterialFields& fields) {
    if (!fields.grid || fields.grid->totalCellCount == 0U) {
        return std::unexpected("Material fields require a non-empty Voronoi sphere grid");
    }
    if (fields.radialLayerCount == 0U) {
        return std::unexpected("Material fields require at least one radial column layer");
    }
    if (!std::isfinite(fields.coreInnerRadiusMeters) || !(fields.coreInnerRadiusMeters > 0.0)) {
        return std::unexpected("Central inner core radius must be finite and positive");
    }
    const std::uint32_t columnCount = fields.grid->totalCellCount;
    if (fields.surfaceRadiusMeters.size() != columnCount) {
        return std::unexpected("Surface radius count must match Voronoi column count");
    }
    const std::size_t expectedCellCount = totalColumnCellCount(columnCount, fields.radialLayerCount);
    if (fields.columnIndexByCell.size() != expectedCellCount || fields.layerIndexByCell.size() != expectedCellCount ||
        fields.innerRadiusMeters.size() != expectedCellCount || fields.outerRadiusMeters.size() != expectedCellCount ||
        fields.volumeCubicMeters.size() != expectedCellCount || fields.centroidMeters.size() != expectedCellCount ||
        fields.internalEnergyJoules.size() != expectedCellCount ||
        fields.momentumKilogramMetersPerSecond.size() != expectedCellCount ||
        fields.componentOffsets.size() != expectedCellCount + 1U) {
        return std::unexpected("Material field array sizes do not match central core plus Voronoi columns");
    }
    if (fields.componentOffsets.front() != 0U || fields.componentOffsets.back() != fields.components.size()) {
        return std::unexpected("Material component offsets are inconsistent");
    }
    if (fields.columnIndexByCell[0] != centralCoreColumnSentinel || fields.innerRadiusMeters[0] != 0.0 ||
        fields.outerRadiusMeters[0] != fields.coreInnerRadiusMeters) {
        return std::unexpected("Cell 0 must describe the central inner-core sphere");
    }

    for (std::size_t cellIndex = 0U; cellIndex < expectedCellCount; ++cellIndex) {
        const double innerRadius = fields.innerRadiusMeters[cellIndex];
        const double outerRadius = fields.outerRadiusMeters[cellIndex];
        const double volume = fields.volumeCubicMeters[cellIndex];
        const double energy = fields.internalEnergyJoules[cellIndex];
        if (!std::isfinite(innerRadius) || !std::isfinite(outerRadius) || !(outerRadius > innerRadius) ||
            innerRadius < 0.0 || !std::isfinite(volume) || !(volume > 0.0) || !std::isfinite(energy) ||
            !finitePosition(fields.centroidMeters[cellIndex]) ||
            !finitePosition(fields.momentumKilogramMetersPerSecond[cellIndex])) {
            return std::unexpected("Non-finite or invalid geometry or energy in material cell " +
                                   std::to_string(cellIndex));
        }
        const std::size_t beginOffset = fields.componentOffsets[cellIndex];
        const std::size_t endOffset = fields.componentOffsets[cellIndex + 1U];
        if (endOffset < beginOffset || endOffset > fields.components.size()) {
            return std::unexpected("Invalid component offset range for cell " + std::to_string(cellIndex));
        }
        double totalMass = 0.0;
        for (std::size_t entryIndex = beginOffset; entryIndex < endOffset; ++entryIndex) {
            const auto& entry = fields.components[entryIndex];
            if (!std::isfinite(entry.kilograms) || !(entry.kilograms > 0.0)) {
                return std::unexpected("Component mass must be finite and positive");
            }
            if (entryIndex > beginOffset && entry.component <= fields.components[entryIndex - 1U].component) {
                return std::unexpected("Component identifiers must be strictly ascending within each cell");
            }
            totalMass += entry.kilograms;
        }
        if (!(totalMass > 0.0) || !std::isfinite(totalMass)) {
            return std::unexpected("Each material cell must contain positive finite mass");
        }
    }

    for (std::uint32_t columnIndex = 0U; columnIndex < columnCount; ++columnIndex) {
        const double surfaceRadius = fields.surfaceRadiusMeters[columnIndex];
        if (!std::isfinite(surfaceRadius) || !(surfaceRadius > fields.coreInnerRadiusMeters)) {
            return std::unexpected("Column surface radius must exceed central core radius");
        }
        const std::uint32_t bottomCell = columnCellIndex(columnIndex, 0U, fields.radialLayerCount);
        const std::uint32_t topCell = surfaceCellIndex(columnIndex, fields.radialLayerCount);
        if (fields.innerRadiusMeters[bottomCell] != fields.coreInnerRadiusMeters ||
            fields.outerRadiusMeters[topCell] != surfaceRadius) {
            return std::unexpected("Column radial boundaries must connect core to surface contiguously");
        }
        for (std::uint32_t layerIndex = 1U; layerIndex < fields.radialLayerCount; ++layerIndex) {
            const std::uint32_t lowerCell = columnCellIndex(columnIndex, layerIndex - 1U, fields.radialLayerCount);
            const std::uint32_t upperCell = columnCellIndex(columnIndex, layerIndex, fields.radialLayerCount);
            if (fields.outerRadiusMeters[lowerCell] != fields.innerRadiusMeters[upperCell]) {
                return std::unexpected("Radial shells within a column must be contiguous");
            }
        }
    }
    return {};
}

std::expected<MatterView, std::string> makeMatterView(MaterialFields fields) {
    if (auto valid = validateMaterialFields(fields); !valid) {
        return std::unexpected(std::move(valid.error()));
    }
    auto grid = fields.grid;
    auto surfaceBvh = sphereBvh::buildSphereBvh(*grid, fields.surfaceRadiusMeters);
    const SurfaceReference reference = computeSurfaceReference(fields);
    auto sharedFields = std::make_shared<const MaterialFields>(std::move(fields));
    return std::make_shared<const MatterSnapshot>(
        MatterSnapshot{std::move(sharedFields), std::move(grid), std::move(surfaceBvh), reference});
}

PointQueryResult queryPoint(const MatterSnapshot& snapshot, const core::Vector3Double& positionMeters) noexcept {
    const auto& fields = *snapshot.fields;
    const auto& grid = *snapshot.grid;
    const double radiusMeters = computeVectorLength(positionMeters);
    const core::Vector3Double unitDirection =
        radiusMeters > 0.0 ? scaleVector(positionMeters, 1.0 / radiusMeters) : core::Vector3Double{1.0, 0.0, 0.0};
    const std::uint32_t columnIndex = voronoiSphere::locateVoronoiCell(grid, unitDirection);
    const double surfaceRadius = fields.surfaceRadiusMeters[columnIndex];
    const double signedHeight = radiusMeters - snapshot.reference.equalVolumeRadiusMeters;

    if (radiusMeters <= fields.coreInnerRadiusMeters) {
        return PointQueryResult{
            .occupied = true,
            .cellIndex = 0U,
            .columnIndex = centralCoreColumnSentinel,
            .layerIndex = 0U,
            .radiusMeters = radiusMeters,
            .surfaceRadiusMeters = surfaceRadius,
            .depthBelowSurfaceMeters = std::max(0.0, surfaceRadius - radiusMeters),
            .signedHeightMeters = signedHeight,
            .unitDirection = unitDirection,
        };
    }

    if (radiusMeters > surfaceRadius) {
        return PointQueryResult{
            .occupied = false,
            .cellIndex = 0U,
            .columnIndex = columnIndex,
            .layerIndex = 0U,
            .radiusMeters = radiusMeters,
            .surfaceRadiusMeters = surfaceRadius,
            .depthBelowSurfaceMeters = 0.0,
            .signedHeightMeters = signedHeight,
            .unitDirection = unitDirection,
        };
    }

    const std::uint32_t firstLayerCell = columnCellIndex(columnIndex, 0U, fields.radialLayerCount);
    const auto outerBegin = fields.outerRadiusMeters.begin() + static_cast<std::ptrdiff_t>(firstLayerCell);
    const auto outerEnd = outerBegin + static_cast<std::ptrdiff_t>(fields.radialLayerCount);
    const auto iterator = std::lower_bound(outerBegin, outerEnd, radiusMeters);
    const std::uint32_t layerIndex = static_cast<std::uint32_t>(
        std::min<std::ptrdiff_t>(iterator - outerBegin, static_cast<std::ptrdiff_t>(fields.radialLayerCount - 1U)));

    return PointQueryResult{
        .occupied = true,
        .cellIndex = firstLayerCell + layerIndex,
        .columnIndex = columnIndex,
        .layerIndex = layerIndex,
        .radiusMeters = radiusMeters,
        .surfaceRadiusMeters = surfaceRadius,
        .depthBelowSurfaceMeters = std::max(0.0, surfaceRadius - radiusMeters),
        .signedHeightMeters = signedHeight,
        .unitDirection = unitDirection,
    };
}

PointQueryResult querySurfaceAtDirection(const MatterSnapshot& snapshot,
                                         const core::Vector3Double& unitDirection) noexcept {
    const auto& fields = *snapshot.fields;
    const auto& grid = *snapshot.grid;
    const core::Vector3Double normalized = normalizeVector(unitDirection);
    const std::uint32_t columnIndex = voronoiSphere::locateVoronoiCell(grid, normalized);
    const double surfaceRadius = fields.surfaceRadiusMeters[columnIndex];
    const std::uint32_t topLayerIndex = fields.radialLayerCount - 1U;
    return PointQueryResult{
        .occupied = true,
        .cellIndex = surfaceCellIndex(columnIndex, fields.radialLayerCount),
        .columnIndex = columnIndex,
        .layerIndex = topLayerIndex,
        .radiusMeters = surfaceRadius,
        .surfaceRadiusMeters = surfaceRadius,
        .depthBelowSurfaceMeters = 0.0,
        .signedHeightMeters = surfaceRadius - snapshot.reference.equalVolumeRadiusMeters,
        .unitDirection = normalized,
    };
}

std::optional<sphereBvh::ColumnRayHit> traceSurfaceRay(const MatterSnapshot& snapshot,
                                                       const core::Vector3Double& originMeters,
                                                       const core::Vector3Double& unitDirection) noexcept {
    return sphereBvh::traceSurfaceRay(snapshot.surfaceBvh, *snapshot.grid, snapshot.fields->surfaceRadiusMeters,
                                      snapshot.fields->radialLayerCount, originMeters, unitDirection);
}

} // namespace derivean::world
