#include "insert-motion/fn/FaceMotion.hpp"
#include "insert-motion/fn/ReceiverAperture.hpp"
#include "world-cut/fn/CarriedCut.hpp"
#include "world-grid/fn/Panel.hpp"
#include "world-layout/fn/PulseSupport.hpp"
#include <algorithm>
#include <cmath>

namespace derivean::simulation::magma::inserts {
namespace {
using Pulses = std::vector<world::FacePulse>;

bool encounter(Pulses& pulses, world::FacePulse pulse, const InsertSystem& system, std::size_t host, double start,
               unsigned remaining);

world::Vector3Double mirror(world::Vector3Double value, world::Vector3Double normal) {
    return world::subtractVectors(value, world::scaleVector(normal, 2. * world::computeDotProduct(normal, value)));
}

bool scatter(Pulses& pulses, world::FacePulse transmitted, const InsertSystem& system, const InsertContact& contact,
             const InsertBody& receiver, double wall, unsigned remaining) {
    if (!remaining) {
        return false;
    }
    const auto& target = system.portions[contact.stock].state;
    const double incoming = transmitted.pressureChangePascals / transmitted.normalSpeedMetersPerSecond;
    const double receiving = target.densityKilogramsPerCubicMeter * target.soundSpeedMetersPerSecond;
    if (!(incoming > 0. && receiving > 0.)) {
        return false;
    }
    // Giannetta (2025), Acoustics, normal incidence. The velocity reflection
    // coefficient uses the incident axis. The reflected ray uses its opposite.
    const double reflection = (incoming - receiving) / (incoming + receiving);
    const auto normal = transmitted.normal;
    if (reflection != 0.) {
        auto reflected = world::pulseShare(transmitted, reflection * reflection);
        reflected.momentum = world::pulseShare(transmitted, std::abs(reflection)).momentum;
        transmitted.kineticEnergy -= reflected.kineticEnergy;
        for (std::size_t axis = 0; axis < 3; ++axis) {
            if (reflection < 0.) {
                reflected.momentum[axis] = -reflected.momentum[axis];
            }
            if (__builtin_sub_overflow(transmitted.momentum[axis], reflected.momentum[axis],
                                       &transmitted.momentum[axis])) {
                return false;
            }
        }
        reflected.originMeters = world::addVectors(reflected.originMeters, world::scaleVector(normal, 2. * wall));
        reflected.normal = world::scaleVector(normal, -1.);
        reflected.normalSpeedMetersPerSecond *= -reflection;
        reflected.pressureChangePascals *= -reflection;
        for (auto& plane : reflected.planes) {
            plane.normal = mirror(plane.normal, normal);
        }
        for (auto& cut : reflected.cuts) {
            cut.center = mirror(cut.center, normal);
        }
        // Below both count resolutions the transmitted ray already holds
        // every quantum. Do not iterate an unrepresentable reflection down
        // to a zero pressure/velocity ratio.
        if ((reflected.kineticEnergy || reflected.momentum != world::MaterialBalance{}.momentum) &&
            !encounter(pulses, std::move(reflected), system, contact.host, wall, remaining - 1)) {
            return false;
        }
    }
    transmitted.normalSpeedMetersPerSecond *= 1. + reflection;
    transmitted.pressureChangePascals *= 1. - reflection;
    // Keep the arrival time and pulse duration at the interface. The transmitted
    // thickness is c2/c1 times the incident thickness. Rebase the ray at the wall.
    const double ratio = target.soundSpeedMetersPerSecond / transmitted.soundSpeedMetersPerSecond;
    transmitted.soundSpeedMetersPerSecond = target.soundSpeedMetersPerSecond;
    transmitted.originMeters =
        world::addVectors(transmitted.originMeters, world::scaleVector(normal, wall * (1. - ratio)));
    transmitted.innerMeters *= ratio;
    transmitted.outerMeters *= ratio;
    transmitted.reachMeters *= ratio;
    for (auto& plane : transmitted.planes) {
        const double change = (1. / ratio - 1.) * world::computeDotProduct(plane.normal, normal);
        const auto mapped = world::addVectors(plane.normal, world::scaleVector(normal, change));
        const double length = world::computeVectorLength(mapped);
        plane.normal = world::scaleVector(mapped, 1. / length);
        plane.distanceMeters /= length;
    }
    // A spherical aperture is carried at the incident slice's midpoint.
    // Its variation through one slice is unresolved in normal acoustics.
    const double shift = .5 * (transmitted.innerMeters + transmitted.outerMeters) * (1. - 1. / ratio);
    for (auto& cut : transmitted.cuts) {
        cut = world::positionedCut(
            cut, {world::scaleVector(normal, shift), {{{1., 0., 0.}, {0., 1., 0.}, {0., 0., 1.}}}}, {});
    }
    if (receiver.cut && !supportedPath(receiver, transmitted)) {
        return false;
    }
    pulses.push_back(std::move(transmitted));
    return true;
}

bool contactPulse(Pulses& pulses, world::FacePulse pulse, const InsertSystem& system, const InsertBody& body,
                  std::size_t host, double wall, unsigned remaining) {
    if (body.cut) {
        std::optional<world::FacePulse> first;
        std::optional<world::FacePulse> second;
        return receiverAperture(body, pulse, first, second) &&
               (!first || scatter(pulses, std::move(*first), system, body.contacts.front(), body, wall, remaining)) &&
               (!second || scatter(pulses, std::move(*second), system, body.contacts.back(), body, wall, remaining));
    }
    const auto contact = std::ranges::find(body.contacts, host, &InsertContact::host);
    return contact != body.contacts.end() && scatter(pulses, std::move(pulse), system, *contact, body, wall, remaining);
}

bool encounter(Pulses& pulses, world::FacePulse pulse, const InsertSystem& system, std::size_t host, double start,
               unsigned remaining) {
    // All insert edges are a voxel wide. The fine propagation distance is at
    // most half that width. A normally incident ray cannot exit the far face.
    Pulses travelling;
    travelling.push_back(std::move(pulse));
    for (const auto& body : system.bodies) {
        if (travelling.empty()) {
            return true;
        }
        const auto& incoming = travelling.front();
        const auto& cube = body.cube;
        const auto offset = world::subtractVectors(cube.centerMeters, incoming.originMeters);
        const double wall = world::computeDotProduct(offset, incoming.normal) - .5 * cube.edgeMeters;
        if (wall <= 0. || (wall <= start && (!body.cut || wall + cube.edgeMeters <= start)) ||
            wall >= incoming.reachMeters ||
            world::computeVectorLength(offset) > 2. * incoming.reachMeters + cube.edgeMeters) {
            continue;
        }
        Pulses retained;
        for (auto& piece : travelling) {
            if (piece.outerMeters <= wall) {
                retained.push_back(std::move(piece));
                continue;
            }
            std::optional<world::FacePulse> crossing;
            if (wall <= start) {
                Pulses outside;
                if (!world::splitPulse(piece, cube, outside, crossing) ||
                    (crossing && !supportedPath(body, *crossing))) {
                    return false;
                }
                retained.push_back(std::move(piece));
                continue;
            }
            if (!world::splitPulse(std::move(piece), cube, retained, crossing)) {
                return false;
            }
            if (crossing) {
                const auto aligned = [&](world::Vector3Double axis) {
                    return world::computeVectorLength(world::computeCrossProduct(axis, crossing->normal)) <=
                           world::projectionRoundoff;
                };
                if (!std::ranges::any_of(cube.axes, aligned) ||
                    !contactPulse(pulses, std::move(*crossing), system, body, host, wall, remaining)) {
                    return false;
                }
            }
        }
        travelling = std::move(retained);
    }
    for (auto& piece : travelling) {
        pulses.push_back(std::move(piece));
    }
    return true;
}
} // namespace

bool travel(Pulses& pulses, world::FacePulse pulse, double seconds, const InsertSystem& system, std::size_t host,
            PulseStage stage) {
    const double distance = pulse.soundSpeedMetersPerSecond * seconds;
    const double start = pulse.innerMeters;
    if (!(pulse.outerMeters > start)) {
        return true;
    }
    // A fresh slab can start flush with the receiving wall. Only a
    // continuing slab has already crossed the wall at its trailing edge.
    const double crossedThrough = stage == PulseStage::Emission ? 0. : start;
    // A long observation cannot erase a second contact by coarsening
    // the front before checking the last fully resolved incident slice.
    if (pulse.outerMeters + distance > pulse.reachMeters && std::ranges::any_of(system.bodies, [](const auto& body) {
            return body.cut.has_value();
        })) {
        auto terminal = pulse;
        world::translatePulse(terminal, std::max(0., pulse.reachMeters - pulse.outerMeters));
        Pulses discarded;
        if (!encounter(discarded, std::move(terminal), system, host, crossedThrough, 64)) {
            return false;
        }
    }
    if (start + distance >= pulse.reachMeters) {
        return true;
    }
    // Preserve each characteristic up to one half-width beyond its emitting
    // face. Attribute a partially departed slice by volume, including any
    // oblique bounds left by extraction.
    if (pulse.outerMeters + distance > pulse.reachMeters) {
        const auto total = world::pulseVolumeCubicMeters(pulse);
        pulse.outerMeters = pulse.reachMeters - distance;
        const double remaining = world::pulseVolumeCubicMeters(pulse);
        if (!(total > 0. && remaining >= 0. && remaining <= total * (1. + 1.e-9))) {
            return false;
        }
        if (!remaining) {
            return true;
        }
        pulse = world::pulseShare(pulse, std::min(1., remaining / total));
    }
    world::translatePulse(pulse, distance);
    pulse.outerMeters = std::min(pulse.reachMeters, pulse.outerMeters);
    const auto prior = pulses.size();
    if (!encounter(pulses, std::move(pulse), system, host, crossedThrough, 64)) {
        pulses.resize(prior);
        return false;
    }
    return true;
}
} // namespace derivean::simulation::magma::inserts
