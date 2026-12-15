#include "motion-accuracy-edge/fn/ContactRefinements.hpp"
#include "material-bisection/fn/BisectMaterialVolume.hpp"
#include "material-geometry/fn/Orientation.hpp"
#include "motion-accuracy-contact/constant/MaximumRelativeOpposingSpeed.hpp"
#include "refinement-graph/fn/RestrictRefinementOwners.hpp"
#include <algorithm>
#include <array>
#include <format>
#include <map>
#include <set>

namespace derivean::simulation::motion::accuracy {
namespace {
using world::Vector3Double;

// S09e uses the Euclidean metric for the motion graph. The exact rounded split must be common to the entire edge.
using EdgeSplit = std::pair<world::DirectedSegment, Vector3Double>;

std::expected<EdgeSplit, std::string> contactSplit(const world::MaterialVolume& parent) {
    const auto children = world::bisectMaterialVolume(parent, {1, 1, 1});
    if (!children) {
        return std::unexpected("an interior subdivision preserves the unresolved contact face");
    }
    world::DirectedSegment edge{};
    Vector3Double vertex{};
    for (std::size_t child = 0; child < children->size(); ++child) {
        const auto& corners = children->at(child).cornersMeters;
        const auto changed = std::ranges::mismatch(corners, parent.cornersMeters);
        if (changed.in1 == corners.end()) {
            return std::unexpected("missing edge vertex after bisection");
        }
        edge[child] = *changed.in2;
        vertex = *changed.in1;
    }
    return EdgeSplit{edge, vertex};
}

std::expected<std::vector<std::uint32_t>, std::string> incidentOwners(const world::MatterView& matter,
                                                                      const MixedContact& contact,
                                                                      const EdgeSplit& split) {
    const world::SpaceBox support{split.second, split.second};
    auto owners = world::closedCandidates(*matter, support);
    if (auto restricted = refinement::restrictRefinementOwners(matter, support, owners); !restricted) {
        return std::unexpected(restricted.error());
    }
    if (!std::ranges::binary_search(owners, contact.first) || !std::ranges::binary_search(owners, contact.second)) {
        return std::unexpected("selected edge does not divide both sides of the contact");
    }
    for (const auto owner : owners) {
        const auto candidate = contactSplit(matter->fields->extents[owner]);
        if (!candidate || candidate->second != split.second ||
            !std::ranges::is_permutation(candidate->first, split.first)) {
            return std::unexpected(std::format("owner {} cannot share the contact bisection", owner));
        }
    }
    return owners;
}
} // namespace

std::expected<std::vector<refinement::RefinementCandidate>, std::string> contactRefinements(
    const world::MatterView& matter, const graph::CalculationContext& context, std::span<const MixedContact> contacts,
    std::size_t maximumResultPoints, std::stop_token cancellation) {
    std::vector<refinement::RefinementCandidate> requests;
    std::map<std::array<double, 3>, std::size_t> requestByVertex;
    std::set<std::uint32_t> parents;
    for (const auto& contact : contacts) {
        if (cancellation.stop_requested()) {
            return std::unexpected("motion refinement cancelled");
        }
        const auto failure = [&](const std::string& reason) {
            return std::unexpected(std::format("motion contact {} and {} at {} s: {}", contact.first, contact.second,
                                               context.physicalInterval.beginSeconds.str(), reason));
        };
        const auto split = contactSplit(matter->fields->extents[contact.first]);
        if (!split) {
            return failure(split.error());
        }
        // A closed point, including on an index boundary, selects every incident owner in a single mandatory request.
        const auto vertex = split->second;
        const world::SpaceBox support{vertex, vertex};
        const auto owners = incidentOwners(matter, contact, *split);
        if (!owners) {
            return failure(owners.error());
        }
        parents.insert(owners->begin(), owners->end());
        if (parents.size() > maximumResultPoints - matter->fields->extents.size()) {
            return failure("insufficient point budget for conforming contact refinement");
        }
        const std::array key{vertex.coordinateX, vertex.coordinateY, vertex.coordinateZ};
        const auto [entry, added] = requestByVertex.try_emplace(key, requests.size());
        if (added) {
            requests.push_back(
                {{"normal contact motion",
                  context.area,
                  context.interval,
                  {support, matter->layout.coverage},
                  {"relative opposing normal speed", "1", "contact kinematics", 0, maximumRelativeOpposingSpeed},
                  {refinement::ActivitySource::materialRange, 0, true, {}},
                  {refinement::RefinementAxis::space, std::nullopt},
                  true},
                 {3 * owners->size(), 0},
                 {}});
        }
        auto& evidence = requests[entry->second].request.evidence;
        if (contact.relativeError > *evidence.absoluteError) {
            evidence.absoluteError = contact.relativeError;
            evidence.reason = std::format("contact {} and {} opens and closes, opposite speed {} m/s", contact.first,
                                          contact.second, contact.oppositeRateMetersPerSecond);
        }
    }
    return requests;
}
} // namespace derivean::simulation::motion::accuracy
