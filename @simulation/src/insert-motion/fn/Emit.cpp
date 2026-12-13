#include "insert-motion/fn/FaceMotion.hpp"
#include "silicate-motion/fn/ConservativeFlux.hpp"
#include "world-grid/fn/Panel.hpp"
#include "world-layout/fn/MaterialWindow.hpp"
#include "world-layout/fn/PulseSupport.hpp"
#include <algorithm>
#include <cmath>

namespace derivean::simulation::magma::inserts {
namespace {

bool aperture(world::FacePulse& pulse, const world::MetricCube& cube, unsigned axis,
              const world::ContactWindow* window) {
    for (unsigned tangent = 0; tangent < 3; ++tangent) {
        if (tangent == axis) {
            continue;
        }
        for (double sign : {-1., 1.}) {
            pulse.planes.push_back({world::scaleVector(cube.axes[tangent], sign), .5 * cube.edgeMeters});
        }
    }
    if (!window) {
        return true;
    }
    // A cross-root dilation sees different face areas on each owner. Keep
    // the actual wall polynomial, including a tilted sphere at a seam.
    for (const auto& plane : window->planes) {
        // The window includes the six cube walls. Keep only the actual
        // owner constraints cutting across the emitting square.
        const auto squareBound = [&](const auto& tangent) {
            return std::abs(world::computeDotProduct(plane.normal, tangent));
        };
        const double extent = .5 * cube.edgeMeters *
                              (world::computeDotProduct(plane.normal, pulse.normal) +
                               squareBound(cube.axes[(axis + 1) % 3]) + squareBound(cube.axes[(axis + 2) % 3]));
        if (plane.distanceMeters < extent - world::projectionRoundoff * cube.edgeMeters) {
            pulse.planes.push_back(plane);
        }
    }
    for (bool upper : {false, true}) {
        const auto& wall = upper ? window->upper : window->lower;
        if (wall && (wall->sphereMeters || wall->planeMeters)) {
            if (wall->planeMeters) {
                return false;
            }
            pulse.cuts.push_back({wall->center, wall->squaredRadiusResidual, upper});
        }
    }
    return true;
}

bool launch(std::vector<world::FacePulse>& pulses, const InsertBody& body, const InsertBody& updated,
            const InsertContact& contact, const InsertSystem& midpoint, const world::MaterialInventory& inventory,
            double seconds, double remaining) {
    const auto& host = midpoint.portions[contact.host];
    const double velocity = body.faceSpeedMetersPerSecond;
    const double edge = updated.cube.edgeMeters;
    const double speed = host.state.soundSpeedMetersPerSecond;
    if (std::abs(velocity) >= speed) {
        return false;
    }
    if (speed * remaining >= .5 * edge && std::ranges::none_of(midpoint.bodies, [&](const auto& other) {
            return &body != &other && other.cut.has_value();
        })) {
        return true;
    }
    double sweep = 0.;
    for (const auto& moved : updated.contacts) {
        if (contact.host == moved.host) {
            sweep += moved.sweepCubicMeters;
        }
    }
    if (!sweep) {
        return true;
    }
    const auto& cube = body.cube;
    std::optional<world::ContactWindow> window;
    if (!body.cut && body.contacts.size() > 1) {
        window = world::materialWindow(inventory, cube, std::get<world::VolumeAddress>(host.address.owner));
    }
    std::array<double, 6> areas{};
    double total = 0.;
    const auto normal = [&](unsigned side) {
        return world::scaleVector(cube.axes[side / 2], side % 2 ? 1. : -1.);
    };
    for (unsigned side = 0; side < areas.size(); ++side) {
        areas[side] = window ? world::intersection::planeArea(*window, cube, {normal(side), .5 * cube.edgeMeters}).area
                             : cube.edgeMeters * cube.edgeMeters;
        total += areas[side];
    }
    if (!(total > 0. && std::isfinite(total))) {
        return false;
    }
    const double pressure = speed * host.state.densityKilogramsPerCubicMeter * velocity;
    // Pierce §1-11. Split the actual swept work over the midpoint face areas.
    // The pulse impulse is p' A dt, with A dt taken from the same signed sweep.
    for (unsigned side = 0; side < areas.size(); ++side) {
        if (!(areas[side] > 0.)) {
            continue;
        }
        const auto direction = normal(side);
        const double work = pressure * sweep * (areas[side] / total);
        const auto packet = motion::fluxPacket(0., .5 * work, world::scaleVector(direction, work / velocity));
        if (!packet || packet->internalEnergy < 0) {
            return false;
        }
        const double inner = .5 * edge;
        world::FacePulse pulse{inner,
                               inner + (speed - velocity) * seconds,
                               speed,
                               velocity,
                               pressure,
                               packet->internalEnergy,
                               packet->momentum,
                               cube.centerMeters,
                               direction,
                               edge};
        if (!aperture(pulse, cube, side / 2, window ? &*window : nullptr) ||
            !travel(pulses, std::move(pulse), remaining, midpoint, contact.host, PulseStage::Emission)) {
            return false;
        }
    }
    return true;
}
} // namespace

bool emit(Outgoing& outgoing, const InsertSystem& midpoint, const InsertSystem& result,
          const world::MaterialInventory& inventory, double seconds, double remaining) {
    for (std::size_t index = 0; index < result.bodies.size(); ++index) {
        const auto& body = midpoint.bodies[index];
        for (const auto& contact : body.contacts) {
            if (!contact.otherSide && body.faceSpeedMetersPerSecond != 0. &&
                !launch(outgoing.at({contact.host, contact.layoutIndex}), body, result.bodies[index], contact, midpoint,
                        inventory, seconds, remaining)) {
                return false;
            }
        }
    }
    return true;
}
} // namespace derivean::simulation::magma::inserts
