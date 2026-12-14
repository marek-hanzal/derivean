#include "planet-archive/fn/ArchiveMatter.hpp"
#include "material-geometry/fn/VolumeGeometry.hpp"
#include "matter-field/fn/MaterialField.hpp"
#include "matter/fn/MaterialFields.hpp"
#include "planet-archive/fn/ArchiveNumbers.hpp"
#include <algorithm>
#include <cmath>
#include <concepts>
#include <utility>

namespace derivean::engine::planetArchive {
namespace {

// An identifier width change needs an explicit compatibility decision for the fixed-width record.
static_assert(std::same_as<decltype(world::ComponentMass::component), std::uint32_t>);

bool validComponents(std::span<const world::ComponentMass> components) {
    return std::ranges::all_of(components,
                               [](const auto& component) {
                                   return std::isfinite(component.kilograms) && component.kilograms >= 0;
                               }) &&
           std::ranges::adjacent_find(components, [](const auto& first, const auto& second) {
               return first.component >= second.component;
           }) == components.end();
}

void appendVector(std::vector<std::byte>& bytes, const world::Vector3Double& vector) {
    const auto& [coordinateX, coordinateY, coordinateZ] = vector;
    number::appendBinary64(bytes, coordinateX);
    number::appendBinary64(bytes, coordinateY);
    number::appendBinary64(bytes, coordinateZ);
}

world::Vector3Double takeVector(std::span<const std::byte>& bytes) {
    return {number::takeBinary64(bytes), number::takeBinary64(bytes), number::takeBinary64(bytes)};
}

} // namespace

std::expected<MaterialCounts, std::string> validateArchiveMatter(const Archive& archive) {
    if (!archive.matter) {
        return std::unexpected("Missing committed matter");
    }
    const auto& [revision, extents, componentOffsets, components, energy, momentum, gradientRanges, gradients] =
        *archive.matter;
    if (world::hasMaterialFieldGradients(*archive.matter)) {
        return std::unexpected("Planet archive version 1 cannot preserve spatial material gradients");
    }
    const auto points = extents.size();
    if (!std::in_range<std::uint32_t>(points) || !std::in_range<std::uint32_t>(components.size()) ||
        archive.layerByPoint.size() != points || energy.size() != points || momentum.size() != points ||
        componentOffsets.size() != points + 1 || componentOffsets.front() != 0 ||
        componentOffsets.back() != components.size()) {
        return std::unexpected("Inconsistent material column dimensions");
    }
    for (std::size_t point = 0; point < points; ++point) {
        const auto first = componentOffsets[point];
        const auto last = componentOffsets[point + 1];
        if (last <= first || last > components.size() || !std::in_range<std::uint32_t>(archive.layerByPoint[point])) {
            return std::unexpected("Invalid component or layer reference at point " + std::to_string(point));
        }
        if (!validComponents(std::span(components).subspan(first, last - first)) ||
            !std::ranges::all_of(extents[point].cornersMeters, world::finitePosition) ||
            !std::isfinite(energy[point]) || !world::finitePosition(momentum[point])) {
            return std::unexpected("Invalid geometry, mass, energy or momentum at point " + std::to_string(point));
        }
    }
    return MaterialCounts{static_cast<std::uint32_t>(points), static_cast<std::uint32_t>(components.size())};
}

std::expected<void, std::string> appendArchiveMatter(std::vector<std::byte>& bytes, const world::MaterialFields& matter,
                                                     std::span<const std::size_t> layerByPoint) {
    // Decomposition makes an added authoritative member require an explicit persistence decision.
    const auto& [revision, extents, componentOffsets, components, energy, momentum, gradientRanges, gradients] = matter;
    if (world::hasMaterialFieldGradients(matter)) {
        return std::unexpected("Planet archive version 1 cannot preserve spatial material gradients");
    }
    for (std::size_t point = 0; point < extents.size(); ++point) {
        number::append(bytes, static_cast<std::uint32_t>(layerByPoint[point]));
        number::append(bytes, static_cast<std::uint32_t>(componentOffsets[point + 1] - componentOffsets[point]));
        const auto& [cornersMeters] = extents[point];
        for (const auto& corner : cornersMeters) {
            appendVector(bytes, corner);
        }
        number::appendBinary64(bytes, energy[point]);
        appendVector(bytes, momentum[point]);
    }
    for (const auto& [component, kilograms] : components) {
        number::append<std::uint32_t>(bytes, component);
        number::appendBinary64(bytes, kilograms);
    }
    return {};
}

std::expected<void, std::string> takeArchiveMatter(std::span<const std::byte>& bytes, std::uint64_t revision,
                                                   MaterialCounts counts, Archive& archive) {
    auto pointsBytes = bytes.first(static_cast<std::size_t>(counts.points) * pointRecordBytes);
    auto componentBytes =
        bytes.subspan(pointsBytes.size(), static_cast<std::size_t>(counts.components) * componentRecordBytes);
    const auto consumed = pointsBytes.size() + componentBytes.size();
    std::vector<world::MaterialPointInput> points;
    points.reserve(counts.points);
    archive.layerByPoint.reserve(counts.points);
    for (std::uint32_t point = 0; point < counts.points; ++point) {
        const auto layer = number::take<std::uint32_t>(pointsBytes);
        const auto componentCount = number::take<std::uint32_t>(pointsBytes);
        if (componentCount == 0 || componentCount > componentBytes.size() / componentRecordBytes) {
            return std::unexpected("Invalid component range at point " + std::to_string(point));
        }
        auto& [extent, components, energy, momentum, gradients] = points.emplace_back();
        for (auto& corner : extent.cornersMeters) {
            corner = takeVector(pointsBytes);
        }
        energy = number::takeBinary64(pointsBytes);
        momentum = takeVector(pointsBytes);
        components.reserve(componentCount);
        for (std::uint32_t component = 0; component < componentCount; ++component) {
            components.push_back({number::take<std::uint32_t>(componentBytes), number::takeBinary64(componentBytes)});
        }
        if (!validComponents(components)) {
            return std::unexpected("Invalid or unordered material components at point " + std::to_string(point));
        }
        archive.layerByPoint.push_back(layer);
    }
    if (!componentBytes.empty()) {
        return std::unexpected("Unused entries in the material component table");
    }
    auto matter = world::assembleMaterialFields(points, revision);
    if (!matter) {
        return std::unexpected("Invalid archived matter: " + matter.error());
    }
    archive.matter = std::move(*matter);
    bytes = bytes.subspan(consumed);
    return {};
}

} // namespace derivean::engine::planetArchive
