#include "planet-archive/fn/ArchiveMatter.hpp"
#include "matter/fn/ColumnGeometry.hpp"
#include "matter/fn/MaterialFields.hpp"
#include "planet-archive/fn/ArchiveNumbers.hpp"
#include "voronoi-sphere/fn/BuildVoronoiSphereGrid.hpp"

#include <cmath>
#include <limits>
#include <utility>

namespace derivean::engine::planetArchive {
namespace {

constexpr std::size_t matterHeaderBytes = sizeof(std::uint64_t) + sizeof(std::uint32_t) * 4U + sizeof(double) * 2U;
constexpr std::size_t cellRecordBytes = sizeof(double) * 6U + sizeof(std::uint32_t);
constexpr std::size_t componentRecordBytes = sizeof(std::uint32_t) + sizeof(double);

} // namespace

std::expected<void, std::string> appendArchiveMatter(std::vector<std::byte>& bytes,
                                                     const world::MaterialFields& fields) {
    if (auto valid = world::validateMaterialFields(fields); !valid) {
        return std::unexpected("Cannot archive invalid material fields: " + valid.error());
    }
    const std::uint32_t cellTotal = static_cast<std::uint32_t>(world::cellCount(fields));
    const std::uint32_t componentTotal = static_cast<std::uint32_t>(fields.components.size());

    number::append(bytes, fields.revision);
    number::append(bytes, fields.grid->subdivisionLevel);
    number::append(bytes, fields.radialLayerCount);
    number::append(bytes, cellTotal);
    number::append(bytes, componentTotal);
    number::appendBinary64(bytes, fields.grid->planetRadiusMeters);
    number::appendBinary64(bytes, fields.coreInnerRadiusMeters);

    for (std::size_t cellIndex = 0U; cellIndex < cellTotal; ++cellIndex) {
        const std::uint32_t localComponentCount =
            static_cast<std::uint32_t>(fields.componentOffsets[cellIndex + 1U] - fields.componentOffsets[cellIndex]);
        number::appendBinary64(bytes, fields.innerRadiusMeters[cellIndex]);
        number::appendBinary64(bytes, fields.outerRadiusMeters[cellIndex]);
        number::appendBinary64(bytes, fields.internalEnergyJoules[cellIndex]);
        number::appendVector(bytes, fields.momentumKilogramMetersPerSecond[cellIndex]);
        number::append(bytes, localComponentCount);
    }
    for (const auto& entry : fields.components) {
        number::append(bytes, entry.component);
        number::appendBinary64(bytes, entry.kilograms);
    }
    return {};
}

std::expected<std::shared_ptr<const world::MaterialFields>, std::string> takeArchiveMatter(
    std::span<const std::byte>& bytes) {
    if (bytes.size() < matterHeaderBytes) {
        return std::unexpected("Truncated Voronoi matter header");
    }
    const std::uint64_t revision = number::take<std::uint64_t>(bytes);
    const std::uint32_t subdivisionLevel = number::take<std::uint32_t>(bytes);
    const std::uint32_t radialLayerCount = number::take<std::uint32_t>(bytes);
    const std::uint32_t cellTotal = number::take<std::uint32_t>(bytes);
    const std::uint32_t componentTotal = number::take<std::uint32_t>(bytes);
    const double gridRadiusMeters = number::takeBinary64(bytes);
    const double coreInnerRadiusMeters = number::takeBinary64(bytes);

    if (revision == 0U || subdivisionLevel < world::voronoiSphere::minimumPlanetarySubdivisionLevel ||
        subdivisionLevel > world::voronoiSphere::maximumPlanetarySubdivisionLevel || radialLayerCount == 0U ||
        !std::isfinite(gridRadiusMeters) || !(gridRadiusMeters > 0.0) || !std::isfinite(coreInnerRadiusMeters) ||
        !(coreInnerRadiusMeters > 0.0)) {
        return std::unexpected("Invalid Voronoi matter header parameters");
    }

    auto grid =
        world::voronoiSphere::acquireSharedVoronoiSphereGridForSubdivisionLevel(subdivisionLevel, gridRadiusMeters);
    if (!grid) {
        return std::unexpected("Failed to rebuild archived Voronoi sphere grid");
    }
    const std::uint32_t columnCount = grid->totalCellCount;
    const std::size_t expectedCellCount = world::totalColumnCellCount(columnCount, radialLayerCount);
    if (cellTotal != expectedCellCount) {
        return std::unexpected("Archived cell count does not match Voronoi grid topology");
    }
    const std::size_t requiredBytes = static_cast<std::size_t>(cellTotal) * cellRecordBytes +
                                      static_cast<std::size_t>(componentTotal) * componentRecordBytes;
    if (bytes.size() < requiredBytes) {
        return std::unexpected("Truncated Voronoi matter payload");
    }

    auto fields = std::make_shared<world::MaterialFields>();
    fields->revision = revision;
    fields->grid = grid;
    fields->radialLayerCount = radialLayerCount;
    fields->coreInnerRadiusMeters = coreInnerRadiusMeters;
    fields->surfaceRadiusMeters.assign(columnCount, 0.0);
    fields->columnIndexByCell.resize(expectedCellCount);
    fields->layerIndexByCell.resize(expectedCellCount);
    fields->innerRadiusMeters.resize(expectedCellCount);
    fields->outerRadiusMeters.resize(expectedCellCount);
    fields->volumeCubicMeters.resize(expectedCellCount);
    fields->centroidMeters.resize(expectedCellCount);
    fields->internalEnergyJoules.resize(expectedCellCount);
    fields->momentumKilogramMetersPerSecond.resize(expectedCellCount);
    fields->componentOffsets.resize(expectedCellCount + 1U, 0U);
    fields->components.resize(componentTotal);

    std::size_t offset = 0U;
    for (std::size_t cellIndex = 0U; cellIndex < expectedCellCount; ++cellIndex) {
        const double innerRadius = number::takeBinary64(bytes);
        const double outerRadius = number::takeBinary64(bytes);
        const double internalEnergy = number::takeBinary64(bytes);
        const auto momentum = number::takeVector(bytes);
        const std::uint32_t localComponentCount = number::take<std::uint32_t>(bytes);

        if (offset + localComponentCount > componentTotal) {
            return std::unexpected("Archived component offsets exceed table size");
        }
        fields->componentOffsets[cellIndex] = offset;
        offset += localComponentCount;

        fields->innerRadiusMeters[cellIndex] = innerRadius;
        fields->outerRadiusMeters[cellIndex] = outerRadius;
        fields->internalEnergyJoules[cellIndex] = internalEnergy;
        fields->momentumKilogramMetersPerSecond[cellIndex] = momentum;

        if (cellIndex == 0U) {
            fields->columnIndexByCell[0] = world::centralCoreColumnSentinel;
            fields->layerIndexByCell[0] = 0U;
            fields->volumeCubicMeters[0] = world::centralCoreVolumeCubicMeters(outerRadius);
            fields->centroidMeters[0] = {0.0, 0.0, 0.0};
        } else {
            const std::uint32_t columnIndex = static_cast<std::uint32_t>((cellIndex - 1U) / radialLayerCount);
            const std::uint32_t layerIndex = static_cast<std::uint32_t>((cellIndex - 1U) % radialLayerCount);
            fields->columnIndexByCell[cellIndex] = columnIndex;
            fields->layerIndexByCell[cellIndex] = layerIndex;
            fields->volumeCubicMeters[cellIndex] = world::columnCellVolumeCubicMeters(
                grid->cellSolidAnglesSteradians[columnIndex], innerRadius, outerRadius);
            fields->centroidMeters[cellIndex] = world::scaleVector(
                grid->cellDirections[columnIndex], world::columnCellCentroidRadiusMeters(innerRadius, outerRadius));
            if (layerIndex + 1U == radialLayerCount) {
                fields->surfaceRadiusMeters[columnIndex] = outerRadius;
            }
        }
    }
    if (offset != componentTotal) {
        return std::unexpected("Archived component table count mismatch");
    }
    fields->componentOffsets[expectedCellCount] = offset;

    for (std::size_t index = 0U; index < componentTotal; ++index) {
        const std::uint32_t component = number::take<std::uint32_t>(bytes);
        const double kilograms = number::takeBinary64(bytes);
        fields->components[index] = {component, kilograms};
    }

    if (auto valid = world::validateMaterialFields(*fields); !valid) {
        return std::unexpected("Invalid archived Voronoi matter: " + valid.error());
    }
    return fields;
}

} // namespace derivean::engine::planetArchive
