#include "planet-restoration/fn/PartitionedSupports.hpp"
#include "material-geometry/fn/ScaledInteger.hpp"
#include "material-subdivision/fn/SubdivideMaterialVolume.hpp"
#include "matter-field/fn/ExactMaterialField.hpp"
#include "matter-refinement/schema/MatterRefinementLimits.hpp"
#include "matter/fn/MaterialFields.hpp"
#include "planet-run/fn/CompositionRefinement.hpp"
#include <algorithm>
#include <array>
#include <format>
#include <optional>

namespace derivean::engine::planetRestoration {
namespace {
using world::MaterialVolume;

std::optional<MaterialVolume> recoverParent(const MaterialVolume& firstChild,
                                            std::span<const MaterialVolume> appended) {
    const auto& first = firstChild.cornersMeters;
    const auto& second = appended.front().cornersMeters;
    std::array<std::size_t, 4> differences{};
    std::size_t differentCount = 0;
    for (std::size_t corner = 0; corner < first.size(); ++corner) {
        if (first[corner] != second[corner]) {
            differences[differentCount++] = corner;
        }
    }
    if (differentCount != 2) {
        return std::nullopt;
    }

    MaterialVolume parent = firstChild;
    const auto firstDifference = differences[0];
    const auto secondDifference = differences[1];
    if (appended.size() == 1) {
        if (first[secondDifference] != second[firstDifference]) {
            return std::nullopt;
        }
        parent.cornersMeters[secondDifference] = second[secondDifference];
    } else {
        if (firstDifference != 0 || secondDifference != 1 || first[0] != second[1]) {
            return std::nullopt;
        }
        parent.cornersMeters[0] = second[0];
    }

    // S09e uses equal resolution scales for this graph. Reapply the exact geometry rule to the inferred
    // support, then match every stored corner and child in order. Never use these supports as matter.
    const auto subdivision = world::subdivideMaterialVolume(parent, {1, 1, 1});
    const auto sameCorners = [](const MaterialVolume& left, const MaterialVolume& right) {
        return left.cornersMeters == right.cornersMeters;
    };
    if (!subdivision || subdivision->count != 1 + appended.size() ||
        !sameCorners(firstChild, subdivision->extents.front()) ||
        !std::ranges::equal(appended, subdivision->children().subspan(1), sameCorners)) {
        return std::nullopt;
    }
    return parent;
}

bool sameUniformInventory(const world::MaterialFields& fields, std::size_t first, std::size_t other,
                          const world::ExactMaterialFieldNumber& firstVolume,
                          const world::ExactMaterialFieldNumber& otherVolume) {
    // Two rounded restrictions of one source may each spend the S09e local relative error budget.
    constexpr auto limits = world::MatterRefinementLimits{};
    const auto tolerance = world::rationalCoordinate(limits.relativeTolerance);
    const auto consistent = [&](double firstIntegral, double otherIntegral) {
        const world::ExactMaterialFieldNumber scaledFirst = world::rationalCoordinate(firstIntegral) * otherVolume;
        const world::ExactMaterialFieldNumber scaledOther = world::rationalCoordinate(otherIntegral) * firstVolume;
        return abs(scaledFirst - scaledOther) * (1 - tolerance) <=
               2 * tolerance * std::max(abs(scaledFirst), abs(scaledOther));
    };
    return std::ranges::equal(world::pointComponents(fields, first), world::pointComponents(fields, other),
                              [&](const auto& left, const auto& right) {
                                  return left.component == right.component &&
                                         consistent(left.kilograms, right.kilograms);
                              }) &&
           consistent(fields.internalEnergyJoules[first], fields.internalEnergyJoules[other]);
}

struct Partition {
    MaterialVolume parent;
    std::size_t firstChild;
    std::size_t appendedChildCount;
};

std::expected<Partition, std::string> findPartition(std::span<const MaterialVolume> extents, std::size_t searchStart,
                                                    std::size_t initialPointCount, std::size_t appendedStart) {
    std::optional<Partition> match;
    // Edge bisection appends one child. Interior coning appends three.
    for (std::size_t appendedCount : {1, 3}) {
        if (appendedCount > extents.size() - appendedStart) {
            continue;
        }
        const auto appended = extents.subspan(appendedStart, appendedCount);
        for (std::size_t first = searchStart; first < initialPointCount; ++first) {
            if (const auto parent = recoverParent(extents[first], appended)) {
                if (match) {
                    return std::unexpected(std::format("Ambiguous S09e sibling geometry at point {}", appendedStart));
                }
                match = Partition{*parent, first, appendedCount};
            }
        }
    }
    if (!match) {
        return std::unexpected(
            std::format("Missing S09e sibling or invalid child geometry at point {}", appendedStart));
    }
    return *match;
}

bool shareFace(const MaterialVolume& first, const MaterialVolume& second) {
    return std::ranges::count_if(first.cornersMeters, [&](world::Vector3Double corner) {
               return std::ranges::contains(second.cornersMeters, corner);
           }) == 3;
}
} // namespace

std::expected<std::vector<world::MaterialVolume>, std::string> recoverSupports(const world::MaterialFields& fields,
                                                                               std::span<const std::size_t> layers,
                                                                               std::size_t initialPointCount) {
    const auto pointCount = fields.extents.size();
    if (pointCount < initialPointCount || pointCount - initialPointCount > planetRun::maximumAddedCompositionPoints) {
        return std::unexpected(std::format("Planet has {} actual tetrahedra for {} initial supports; S09f allows at "
                                           "most {} added children",
                                           pointCount, initialPointCount, planetRun::maximumAddedCompositionPoints));
    }
    auto extents = std::span(fields.extents);
    const auto initial = extents.first(initialPointCount);
    std::vector<MaterialVolume> supports(initial.begin(), initial.end());
    if (pointCount == initialPointCount) {
        return supports;
    }

    std::array<std::size_t, planetRun::compositionInterfaceOwners> firstChildren{};
    std::size_t appended = initialPointCount;
    std::size_t searchStart = 0;
    for (auto& first : firstChildren) {
        if (appended == pointCount) {
            return std::unexpected("Incomplete S09f partition of the two incident supports");
        }
        const auto partition = findPartition(extents, searchStart, initialPointCount, appended);
        if (!partition) {
            return std::unexpected(partition.error());
        }
        first = partition->firstChild;
        const auto firstVolume = world::exactMaterialFieldGeometry(extents[first]).volumeCubicMeters;
        const auto parentVolume = world::exactMaterialFieldGeometry(partition->parent).volumeCubicMeters;
        const world::ExactMaterialFieldNumber maximumChildVolume =
            parentVolume * world::rationalCoordinate(planetRun::maximumChildVolumeFraction);
        if (firstVolume > maximumChildVolume) {
            return std::unexpected(std::format("S09e child {} exceeds the support volume fraction", first));
        }
        for (std::size_t child = appended; child < appended + partition->appendedChildCount; ++child) {
            const auto childVolume = world::exactMaterialFieldGeometry(extents[child]).volumeCubicMeters;
            if (childVolume > maximumChildVolume) {
                return std::unexpected(std::format("S09e child {} exceeds the support volume fraction", child));
            }
            if (layers[child] != layers[first] ||
                !sameUniformInventory(fields, first, child, firstVolume, childVolume)) {
                return std::unexpected(std::format("S09e child {} and sibling {} disagree on layer, component "
                                                   "density or internal energy density",
                                                   child, first));
            }
        }
        supports[first] = partition->parent;
        appended += partition->appendedChildCount;
        // S09e sorts source owners before appending each group (MatterRefinement::changes).
        searchStart = first + 1;
    }
    const auto [first, second] = firstChildren;
    if (appended != pointCount || layers[first] != layers[second] || !shareFace(supports[first], supports[second])) {
        return std::unexpected("S09f requires two complete partitions of adjacent supports in the same layer");
    }
    return supports;
}
} // namespace derivean::engine::planetRestoration
