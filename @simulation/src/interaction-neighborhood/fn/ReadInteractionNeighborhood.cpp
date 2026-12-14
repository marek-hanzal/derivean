#include "interaction-neighborhood/fn/ReadInteractionNeighborhood.hpp"
#include "material-geometry/fn/BoxBounds.hpp"
#include "material-geometry/fn/ScaledInteger.hpp"
#include "material-geometry/fn/VolumeGeometry.hpp"
#include "matter-contact/fn/ReadMatterContacts.hpp"
#include "matter-sphere/fn/ReadMatterSphere.hpp"
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <utility>
#include <vector>

namespace derivean::simulation {
namespace {

bool sphereCoversSupport(const InteractionNeighborhoodQuery& query) {
    const auto& support = query.supportMeters;
    if (!world::finitePosition(query.centerMeters) || !world::finitePosition(support.lowerMeters) ||
        !world::finitePosition(support.upperMeters) || !std::isfinite(query.searchRadiusMeters) ||
        query.searchRadiusMeters <= 0 || !world::boxesOverlap(support, support, true)) {
        return false;
    }

    // The farthest box corner independently maximizes the squared distance on each axis.
    using boost::multiprecision::cpp_rational;
    cpp_rational squaredDistance = 0;
    for (const auto coordinate : world::coordinateAxes) {
        const auto center = world::rationalCoordinate(query.centerMeters.*coordinate);
        const cpp_rational lower = world::rationalCoordinate(support.lowerMeters.*coordinate) - center;
        const cpp_rational upper = world::rationalCoordinate(support.upperMeters.*coordinate) - center;
        squaredDistance += std::max(lower * lower, upper * upper);
    }
    const auto radius = world::rationalCoordinate(query.searchRadiusMeters);
    return squaredDistance <= radius * radius;
}

std::vector<std::uint32_t> occupiedNeighbors(const world::MatterContactReading& contacts) {
    std::vector<std::uint32_t> neighbors;
    for (const auto& patch : contacts.patches) {
        if (patch.oppositePoint) {
            neighbors.push_back(*patch.oppositePoint);
        }
    }
    std::ranges::sort(neighbors);
    const auto duplicates = std::ranges::unique(neighbors);
    neighbors.erase(duplicates.begin(), duplicates.end());
    return neighbors;
}

InteractionCandidateUse classifyCandidate(std::uint32_t point, std::uint32_t ownerPoint, bool positiveVolume,
                                          const std::vector<std::uint32_t>& neighbors) {
    using enum InteractionCandidateUse;
    if (!positiveVolume) {
        return sphereTangency;
    }
    if (point == ownerPoint) {
        return InteractionCandidateUse::owner;
    }
    return std::ranges::binary_search(neighbors, point) ? contactInSupport : noContactInSupport;
}

} // namespace

std::expected<InteractionNeighborhood, std::string> readInteractionNeighborhood(
    const world::MatterView& view, const InteractionNeighborhoodQuery& query) {
    if (!sphereCoversSupport(query)) {
        return std::unexpected(
            "interaction neighborhood requires finite ordered support inside a finite positive-radius search sphere");
    }
    auto sphere = world::readMatterSphere(view, query.centerMeters, query.searchRadiusMeters);
    if (!sphere) {
        return std::unexpected(std::move(sphere.error()));
    }
    auto contacts = world::readMatterContactsWithExactCentroids(view, query.owner, query.supportMeters);
    if (!contacts) {
        return std::unexpected(std::move(contacts.error()));
    }

    const auto neighbors = occupiedNeighbors(*contacts);
    InteractionNeighborhood result{view, query, {}, std::move(*contacts)};
    result.candidates.reserve(sphere->candidates.size());
    auto hit = sphere->hits.begin();
    std::size_t confirmedNeighbors = 0;
    bool confirmedOwner = false;
    for (const auto point : sphere->candidates) {
        auto use = InteractionCandidateUse::outsideSphere;
        if (hit != sphere->hits.end() && hit->point == point) {
            use = classifyCandidate(point, query.owner, hit->positiveVolume, neighbors);
            ++hit;
        }
        confirmedNeighbors += use == InteractionCandidateUse::contactInSupport;
        confirmedOwner |= use == InteractionCandidateUse::owner;
        result.candidates.push_back({point, use});
    }
    // A positive-area planar patch cannot lie on the curved boundary of its containing sphere.
    // Both sides of an occupied patch must therefore have a positive-volume hit.
    if (hit != sphere->hits.end() || confirmedNeighbors != neighbors.size() ||
        (!confirmedOwner && !result.contacts.patches.empty())) {
        return std::unexpected("interaction neighborhood has inconsistent sphere hits and contact support");
    }
    return result;
}
} // namespace derivean::simulation
