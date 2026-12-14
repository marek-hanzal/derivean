#include "planet-archive/fn/ArchiveMatter.hpp"
#include "material-geometry/fn/VolumeGeometry.hpp"
#include "matter/fn/MaterialFields.hpp"
#include "planet-archive/fn/ArchiveGradients.hpp"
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

} // namespace

std::expected<MaterialCounts, std::string> validateArchiveMatter(const Archive& archive) {
    if (!archive.matter) {
        return std::unexpected("Missing committed matter");
    }
    const auto& [revision, extents, componentOffsets, components, energy, momentum, gradientRanges, gradients] =
        *archive.matter;
    const auto points = extents.size();
    if (!std::in_range<std::uint32_t>(points) || !std::in_range<std::uint32_t>(components.size()) ||
        !std::in_range<std::uint32_t>(gradients.size()) || gradientRanges.size() > points ||
        archive.layerByPoint.size() != points || energy.size() != points || momentum.size() != points ||
        componentOffsets.size() != points + 1 || componentOffsets.front() != 0 ||
        componentOffsets.back() != components.size()) {
        return std::unexpected("Inconsistent material column dimensions");
    }
    auto remainingRanges = std::span(gradientRanges);
    auto remainingGradients = std::span(gradients);
    for (std::size_t point = 0; point < points; ++point) {
        const auto first = componentOffsets[point];
        const auto last = componentOffsets[point + 1];
        if (last <= first || last > components.size() || !std::in_range<std::uint32_t>(archive.layerByPoint[point])) {
            return std::unexpected("Invalid component or layer reference at point " + std::to_string(point));
        }
        const auto pointComponents = std::span(components).subspan(first, last - first);
        if (!validComponents(pointComponents) ||
            !std::ranges::all_of(extents[point].cornersMeters, world::finitePosition) ||
            !std::isfinite(energy[point]) || !world::finitePosition(momentum[point])) {
            return std::unexpected("Invalid geometry, mass, energy or momentum at point " + std::to_string(point));
        }
        if (!remainingRanges.empty() && remainingRanges.front().point == point) {
            const auto& [owner, offset, count] = remainingRanges.front();
            if (offset != gradients.size() - remainingGradients.size() || count == 0 ||
                count > remainingGradients.size() ||
                !validArchiveGradients(remainingGradients.first(count), pointComponents)) {
                return std::unexpected("Invalid affine field range or coefficient at point " + std::to_string(point));
            }
            remainingGradients = remainingGradients.subspan(count);
            remainingRanges = remainingRanges.subspan(1);
        }
    }
    if (!remainingRanges.empty() || !remainingGradients.empty()) {
        return std::unexpected("Unreferenced or unordered entries in affine field ranges");
    }
    return MaterialCounts{static_cast<std::uint32_t>(points), static_cast<std::uint32_t>(components.size()),
                          static_cast<std::uint32_t>(gradients.size())};
}

void appendArchiveMatter(std::vector<std::byte>& bytes, const world::MaterialFields& matter,
                         std::span<const std::size_t> layerByPoint) {
    // Decomposition makes an added authoritative member require an explicit persistence decision.
    const auto& [revision, extents, componentOffsets, components, energy, momentum, gradientRanges, gradients] = matter;
    auto remainingRanges = std::span(gradientRanges);
    for (std::size_t point = 0; point < extents.size(); ++point) {
        number::append(bytes, static_cast<std::uint32_t>(layerByPoint[point]));
        number::append(bytes, static_cast<std::uint32_t>(componentOffsets[point + 1] - componentOffsets[point]));
        std::uint32_t gradientCount = 0;
        if (!remainingRanges.empty() && remainingRanges.front().point == point) {
            gradientCount = static_cast<std::uint32_t>(remainingRanges.front().count);
            remainingRanges = remainingRanges.subspan(1);
        }
        number::append(bytes, gradientCount);
        const auto& [cornersMeters] = extents[point];
        for (const auto& corner : cornersMeters) {
            number::appendVector(bytes, corner);
        }
        number::appendBinary64(bytes, energy[point]);
        number::appendVector(bytes, momentum[point]);
    }
    for (const auto& [component, kilograms] : components) {
        number::append<std::uint32_t>(bytes, component);
        number::appendBinary64(bytes, kilograms);
    }
    appendArchiveGradients(bytes, gradients);
}

std::expected<void, std::string> takeArchiveMatter(std::span<const std::byte>& bytes, std::uint64_t revision,
                                                   MaterialCounts counts, Archive& archive) {
    auto pointsBytes = bytes.first(static_cast<std::size_t>(counts.points) * pointRecordBytes);
    auto componentBytes =
        bytes.subspan(pointsBytes.size(), static_cast<std::size_t>(counts.components) * componentRecordBytes);
    auto gradientBytes = bytes.subspan(pointsBytes.size() + componentBytes.size(),
                                       static_cast<std::size_t>(counts.gradients) * gradientRecordBytes);
    const auto consumed = pointsBytes.size() + componentBytes.size() + gradientBytes.size();
    std::vector<world::MaterialPointInput> points;
    points.reserve(counts.points);
    archive.layerByPoint.reserve(counts.points);
    for (std::uint32_t point = 0; point < counts.points; ++point) {
        const auto layer = number::take<std::uint32_t>(pointsBytes);
        const auto componentCount = number::take<std::uint32_t>(pointsBytes);
        const auto gradientCount = number::take<std::uint32_t>(pointsBytes);
        if (componentCount == 0 || componentCount > componentBytes.size() / componentRecordBytes) {
            return std::unexpected("Invalid component range at point " + std::to_string(point));
        }
        constexpr unsigned maximumNonComponentGradients = 4;
        if (gradientCount > gradientBytes.size() / gradientRecordBytes ||
            gradientCount > componentCount + maximumNonComponentGradients) {
            return std::unexpected("Invalid affine field range at point " + std::to_string(point));
        }
        auto& [extent, components, energy, momentum, gradients] = points.emplace_back();
        for (auto& corner : extent.cornersMeters) {
            corner = number::takeVector(pointsBytes);
        }
        energy = number::takeBinary64(pointsBytes);
        momentum = number::takeVector(pointsBytes);
        components.reserve(componentCount);
        for (std::uint32_t component = 0; component < componentCount; ++component) {
            components.push_back({number::take<std::uint32_t>(componentBytes), number::takeBinary64(componentBytes)});
        }
        if (!validComponents(components)) {
            return std::unexpected("Invalid or unordered material components at point " + std::to_string(point));
        }
        gradients.reserve(gradientCount);
        for (std::uint32_t gradient = 0; gradient < gradientCount; ++gradient) {
            gradients.push_back(takeArchiveGradient(gradientBytes));
        }
        if (!validArchiveGradients(gradients, components)) {
            return std::unexpected("Invalid or unordered affine field coefficients at point " + std::to_string(point));
        }
        archive.layerByPoint.push_back(layer);
    }
    if (!componentBytes.empty() || !gradientBytes.empty()) {
        return std::unexpected("Unused entries in the material component or affine field table");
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
