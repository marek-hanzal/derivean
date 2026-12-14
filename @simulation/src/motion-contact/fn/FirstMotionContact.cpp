#include "planet-motion/fn/FirstMotionContact.hpp"
#include "material-geometry/fn/BoxBounds.hpp"
#include "material-geometry/fn/VolumeGeometry.hpp"
#include "matter-section/fn/ExactPlaneGeometry.hpp"
#include "moving-contact/fn/RadialSeparation.hpp"
#include "moving-contact/fn/SweptContact.hpp"
#include <algorithm>
#include <numeric>
#include <tuple>

namespace derivean::simulation::motion {
namespace {
world::SpaceBox sweptBounds(const world::MaterialVolume& first, const world::MaterialVolume& last) {
    auto bounds = volumeBounds(first);
    const auto end = volumeBounds(last);
    for (auto coordinate : world::coordinateAxes) {
        bounds.lowerMeters.*coordinate = std::min(bounds.lowerMeters.*coordinate, end.lowerMeters.*coordinate);
        bounds.upperMeters.*coordinate = std::max(bounds.upperMeters.*coordinate, end.upperMeters.*coordinate);
    }
    return bounds;
}

auto priority(const MotionContact& contact) {
    return std::tuple{contact.timeFraction, contact.firstPoint, contact.secondPoint};
}
} // namespace

std::expected<std::vector<MotionContact>, MotionError> firstMotionContacts(const world::MatterView& start,
                                                                           std::span<const world::MaterialVolume> end,
                                                                           std::span<const std::size_t> components,
                                                                           std::stop_token cancellation) try {
    if (!start || !start->fields || start->fields->extents.size() != end.size() || components.size() != end.size()) {
        return std::unexpected(MotionError{"contact trajectories require one start, end and component per owner"});
    }
    const auto& initial = start->fields->extents;
    std::vector<world::SpaceBox> bounds;
    bounds.reserve(end.size());
    std::vector<std::size_t> order(end.size());
    std::iota(order.begin(), order.end(), std::size_t{0});
    for (auto point : order) {
        if (cancellation.stop_requested()) {
            return std::unexpected(MotionError{"motion contact search cancelled", point});
        }
        if (!std::ranges::all_of(end[point].cornersMeters, world::finitePosition) ||
            !world::moving::preservesOrientation(initial[point], end[point])) {
            return std::unexpected(MotionError{
                .reason = "singular or invalid tetrahedron trajectory", .point = point, .shorterStepMayHelp = true});
        }
        bounds.push_back(sweptBounds(initial[point], end[point]));
    }
    if (!components.empty() &&
        std::ranges::all_of(components,
                            [&](auto value) {
                                return value == components.front();
                            }) &&
        world::moving::radialSeparation(initial, end)) {
        return std::vector<MotionContact>{};
    }
    std::ranges::sort(order, {}, [&](std::size_t point) {
        return std::pair{bounds[point].lowerMeters.coordinateX, point};
    });
    std::vector<MotionContact> earliest;
    boost::multiprecision::cpp_rational earliestFraction = 1;
    for (auto current = order.begin(); current != order.end(); ++current) {
        if (cancellation.stop_requested()) {
            return std::unexpected(MotionError{"motion contact search cancelled", *current});
        }
        for (auto other = current + 1; other != order.end(); ++other) {
            if (bounds[*other].lowerMeters.coordinateX > bounds[*current].upperMeters.coordinateX) {
                break;
            }
            if (!world::boxesOverlap(bounds[*current], bounds[*other], true)) {
                continue;
            }
            const auto [first, second] = std::minmax(*current, *other);
            world::moving::CornerPaths paths;
            for (std::size_t corner = 0; corner < 4; ++corner) {
                paths[corner] = {initial[first].cornersMeters[corner], end[first].cornersMeters[corner]};
                paths[corner + 4] = {initial[second].cornersMeters[corner], end[second].cornersMeters[corner]};
            }
            const auto hit = world::moving::sweptContact(paths, components[first] == components[second]);
            if (!hit) {
                // A shorter chord can resolve a hit too close to the start. Storage failures throw here.
                return std::unexpected(MotionError{.reason = hit.error() + " with owner " + std::to_string(second),
                                                   .point = first,
                                                   .shorterStepMayHelp = true});
            }
            if (*hit) {
                const MotionContact contact{(*hit)->timeFraction, first, second,
                                            world::roundExactPosition((*hit)->positionMeters),
                                            (*hit)->unitNormalFromFirst};
                const auto& fraction = (*hit)->sampleFraction;
                if (fraction < earliestFraction) {
                    earliestFraction = fraction;
                    earliest.clear();
                }
                if (fraction == earliestFraction) {
                    earliest.push_back(contact);
                }
            }
        }
    }
    std::ranges::sort(earliest, {}, priority);
    return earliest;
} catch (const std::bad_alloc&) {
    return std::unexpected(MotionError{"insufficient storage for motion contacts"});
} catch (const std::length_error&) {
    return std::unexpected(MotionError{"motion contact storage capacity exceeded"});
}

std::expected<std::optional<MotionContact>, MotionError> firstMotionContact(const world::MatterView& start,
                                                                            std::span<const world::MaterialVolume> end,
                                                                            std::span<const std::size_t> components,
                                                                            std::stop_token cancellation) {
    auto contacts = firstMotionContacts(start, end, components, cancellation);
    if (!contacts) {
        return std::unexpected(std::move(contacts.error()));
    }
    if (contacts->empty()) {
        return std::nullopt;
    }
    return contacts->front();
}
} // namespace derivean::simulation::motion
