#include "planet-motion-event/fn/EndpointContact.hpp"
#include "material-geometry/fn/BoxBounds.hpp"
#include "material-geometry/fn/VolumeGeometry.hpp"
#include "motion-contact/fn/ResolveMotionContact.hpp"
#include "moving-contact/fn/ContactLocation.hpp"
#include "moving-contact/fn/SweptContact.hpp"
#include "planet-motion-step/fn/DisplaceMatter.hpp"
#include "planet-motion-step/fn/PredictMiddle.hpp"
#include "planet-motion-step/fn/PressureKick.hpp"
#include "planet-motion/fn/FirstMotionContact.hpp"
#include <algorithm>
#include <cmath>
#include <limits>
#include <optional>

namespace derivean::simulation::motion {
namespace {
using Volumes = std::vector<world::MaterialVolume>;
using Fraction = boost::multiprecision::cpp_rational;

std::expected<std::optional<world::MatterView>, MotionError> precedingDrift(const MotionStage& start,
                                                                            std::uint64_t revision, double seconds,
                                                                            MaterialProvider material,
                                                                            std::stop_token cancellation) {
    auto half = predictorVolumes(start, seconds * 0.5, cancellation);
    if (!half) {
        return std::unexpected(std::move(half.error()));
    }
    const auto prediction = firstMotionContacts(start.matter, *half, start.mesh.components, cancellation);
    if (!prediction) {
        return std::unexpected(prediction.error());
    }
    if (!prediction->empty()) {
        return std::nullopt;
    }
    auto middle = predictMiddle(start, revision, seconds, *half, material, cancellation);
    if (!middle) {
        return std::unexpected(std::move(middle.error()));
    }
    const auto count = start.mesh.nodes.size();
    std::vector<CornerVectors> finalVelocities(count);
    std::vector<CornerVectors> averageVelocities(count);
    std::vector<MotionWork> work(count);
    auto kick = pressureKick(start, *middle, seconds, finalVelocities, averageVelocities, work, cancellation);
    if (!kick) {
        return std::unexpected(std::move(kick.error()));
    }
    auto volumes = displaceMatter(start, averageVelocities, seconds);
    if (!volumes) {
        return std::unexpected(std::move(volumes.error()));
    }
    auto earlier = firstMotionContacts(start.matter, *volumes, start.mesh.components, cancellation);
    if (!earlier) {
        return std::unexpected(std::move(earlier.error()));
    }
    if (!earlier->empty()) {
        return std::nullopt;
    }
    auto matter = movedInventory(start, revision, *volumes, finalVelocities, work);
    if (!matter) {
        return std::unexpected(std::move(matter.error()));
    }
    return std::move(*matter);
}

world::Vector3Double positionAt(world::Vector3Double first, world::Vector3Double last, const Fraction& fraction,
                                std::float_round_style rounding) {
    if (first == last) {
        return first;
    }
    const auto position = world::moving::contactGeometry::position({first, last}, fraction);
    auto rounded = world::roundExactPosition(position);
    if (rounding != std::round_to_nearest) {
        std::size_t index = 0;
        for (auto axis : world::coordinateAxes) {
            const Fraction difference = position[index++] - world::rationalCoordinate(rounded.*axis);
            // The directed mode applies to the change from the safe endpoint.
            const bool upward =
                rounding == std::round_toward_zero ? last.*axis < first.*axis : rounding == std::round_toward_infinity;
            const int direction = upward ? 1 : -1;
            if (difference.sign() == direction) {
                rounded.*axis = std::nextafter(rounded.*axis, direction * std::numeric_limits<double>::infinity());
            }
        }
    }
    return rounded;
}

bool samePairs(const std::vector<MotionContact>& first, const std::vector<MotionContact>& second) {
    return std::ranges::equal(first, second, [](const auto& left, const auto& right) {
        return left.firstPoint == right.firstPoint && left.secondPoint == right.secondPoint;
    });
}
} // namespace

bool opensInPredictor(const MotionContact& contact, std::span<const world::MaterialVolume> predictor) {
    // The full predictor sweep has already certified that no contact closes on this path.
    return !world::moving::touchingFeature(predictor[contact.firstPoint], predictor[contact.secondPoint]);
}

std::expected<bool, MotionError> endpointContact(const MotionStage& start, std::uint64_t revision, double seconds,
                                                 MaterialProvider material, std::stop_token cancellation,
                                                 Volumes& volumes, std::vector<MotionContact>& contacts,
                                                 Volumes& witness) {
    const auto& components = start.mesh.components;
    auto previous = precedingDrift(start, revision, std::nextafter(seconds, 0.), material, cancellation);
    if (!previous) {
        return std::unexpected(std::move(previous.error()));
    }
    if (!*previous) {
        return false;
    }
    const auto& lower = (**previous)->fields->extents;
    // The pair proposed by the upper drift must also be first across the entire adjacent-time bracket.
    auto bracket = firstMotionContacts(**previous, volumes, components, cancellation);
    if (!bracket) {
        return std::unexpected(std::move(bracket.error()));
    }
    if (!samePairs(*bracket, contacts)) {
        return false;
    }
    const auto first = contacts.front().firstPoint;
    const auto second = contacts.front().secondPoint;
    world::moving::CornerPaths paths;
    for (std::size_t corner = 0; corner < 4; ++corner) {
        for (auto point : {first, second}) {
            paths[corner + (point == first ? 0 : 4)] = {lower[point].cornersMeters[corner],
                                                        volumes[point].cornersMeters[corner]};
        }
    }
    auto instant = world::moving::sweptContact(paths, components[first] == components[second]);
    if (!instant) {
        return std::unexpected(MotionError{instant.error(), first});
    }
    if (!*instant) {
        return false;
    }
    // Round once after interpolation in the adjacent-time bracket. If the nearest point crosses
    // the surface, first round each increment back toward the safe end, even for opposing motions.
    // A single rule for the whole mesh preserves shared corners.
    const auto& fraction = (*instant)->sampleFraction;
    for (auto rounding :
         {std::round_to_nearest, std::round_toward_zero, std::round_toward_neg_infinity, std::round_toward_infinity}) {
        Volumes candidate = lower;
        for (std::size_t point = 0; point < candidate.size(); ++point) {
            for (std::size_t corner = 0; corner < 4; ++corner) {
                auto& position = candidate[point].cornersMeters[corner];
                position = positionAt(position, volumes[point].cornersMeters[corner], fraction, rounding);
            }
        }
        auto reached = firstMotionContacts(start.matter, candidate, components, cancellation);
        if (!reached) {
            return std::unexpected(std::move(reached.error()));
        }
        if (!reached->empty()) {
            if (reached->front().timeFraction != 1 || !samePairs(*reached, contacts)) {
                continue;
            }
        } else {
            auto end = movedInventory(start, revision, candidate, start.mesh.velocities, {});
            if (!end) {
                return std::unexpected(std::move(end.error()));
            }
            reached = firstMotionContacts(*end, volumes, components, cancellation);
            if (!reached) {
                return std::unexpected(std::move(reached.error()));
            }
            if (!samePairs(*reached, contacts)) {
                continue;
            }
            bool resolved = true;
            for (const auto& contact : *reached) {
                auto within = withinMotionContactResolution(
                    *end, contact, volumes, components[contact.firstPoint] == components[contact.secondPoint]);
                if (!within) {
                    return std::unexpected(std::move(within.error()));
                }
                resolved &= *within;
            }
            if (!resolved) {
                continue;
            }
            witness = std::move(volumes);
        }
        volumes = std::move(candidate);
        contacts = std::move(*reached);
        return true;
    }
    return false;
}
} // namespace derivean::simulation::motion
