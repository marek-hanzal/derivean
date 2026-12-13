#include "insert-motion/fn/AdvanceInserts.hpp"

#include "insert-motion/fn/FaceMotion.hpp"
#include "silicate-motion/fn/Acoustics.hpp"
#include "silicate-motion/fn/ConservativeFlux.hpp"
#include "silicate-stock/fn/LocalState.hpp"
#include "world-layout/fn/MaterialWindow.hpp"

#include <algorithm>
#include <cmath>
#include <limits>

namespace derivean::simulation::magma {
namespace {
using namespace inserts;

double impedance(const SilicateState& state) {
    return state.densityKilogramsPerCubicMeter * state.soundSpeedMetersPerSecond;
}

// Derivative of occupied volume with respect to the outward normal displacement.
// A carried cut scales with the parcel. A stationary grid wall does not.
double sweptArea(const world::MaterialInventory& inventory, const InsertBody& body, const InsertPortion& portion) {
    const auto& cube = body.cube;
    if (body.cut || body.contacts.size() == 1) {
        return 6. * portion.supportCubicMeters / cube.edgeMeters;
    }
    const auto window = world::materialWindow(inventory, cube, std::get<world::VolumeAddress>(portion.address.owner));
    double area = 0.;
    for (const auto& axis : cube.axes) {
        for (double direction : {-1., 1.}) {
            area += world::intersection::planeArea(window, cube,
                                                   {world::scaleVector(axis, direction), .5 * cube.edgeMeters})
                        .area;
        }
    }
    return area;
}

std::optional<double> evaluate(InsertSystem& system, const world::MaterialInventory& inventory, bool midpoint = false) {
    for (auto& portion : system.portions) {
        const auto state =
            localState(portion.balance, portion.supportCubicMeters, portion.formationJoulesPerKilogram, *portion.shell);
        if (!state) {
            return {};
        }
        portion.state = *state;
    }
    double limit = std::numeric_limits<double>::infinity();
    for (auto& body : system.bodies) {
        double resistance = 0.;
        double drivingForce = 0.;
        double stiffness = 0.;
        double fastestSound = 0.;
        for (auto& contact : body.contacts) {
            const auto& inner = system.portions[contact.stock];
            const auto& outer = system.portions[contact.host];
            const double area = sweptArea(inventory, body, inner);
            const auto& inside = inner.state;
            const auto& outside = outer.state;
            // Ketcheson, LeVeque & del Razo, heterogeneous acoustics, middle state.
            // Opposite faces cancel translation. Only the symmetric mode changes volume.
            const double innerImpedance = impedance(inside);
            const double outerImpedance = impedance(outside);
            const double total = innerImpedance + outerImpedance;
            const auto response = motion::acousticContact(inside.pressurePascals, 0., innerImpedance,
                                                          outside.pressurePascals, 0., outerImpedance);
            contact.pressurePascals = response.pressureDeviation;
            resistance += area * total;
            drivingForce += area * total * response.normalVelocity;
            stiffness += area * (innerImpedance * inside.soundSpeedMetersPerSecond +
                                 outerImpedance * outside.soundSpeedMetersPerSecond);
            fastestSound =
                std::max({fastestSound, inside.soundSpeedMetersPerSecond, outside.soundSpeedMetersPerSecond});
        }
        if (!(resistance > 0. && fastestSound > 0. && std::isfinite(drivingForce) && std::isfinite(stiffness))) {
            return {};
        }
        // The inverse state resolves relative volume to 128 eps. Below the
        // combined pressure uncertainty repeated work would amplify roundoff.
        const double uncertainty = 256. * std::numeric_limits<double>::epsilon() * stiffness;
        // A predictor crossing the accuracy limit still has to finish its correction.
        const bool correcting = midpoint && body.faceSpeedMetersPerSecond != 0.;
        const bool atRest = !correcting && std::abs(drivingForce) <= uncertainty;
        body.faceSpeedMetersPerSecond = atRest ? 0. : drivingForce / resistance;
        if (body.faceSpeedMetersPerSecond != 0.) {
            const double volumePerArea = body.cube.edgeMeters / 6.;
            // One eighth of the acoustic time, at most 1/256 relative volume change.
            limit = std::min({limit, volumePerArea / (8. * fastestSound),
                              volumePerArea / (256. * std::abs(body.faceSpeedMetersPerSecond))});
        }
    }
    return limit;
}

bool transferWork(InsertPortion& stock, InsertPortion& host, double volume, double pressure) {
    // Pressure work (Manolopoulos, B1). The small insert resolves the
    // displacement even when it is below the host's volume precision.
    const double change = volume - stock.supportCubicMeters;
    const double work = pressure * change;
    stock.supportCubicMeters = volume;
    host.supportCubicMeters -= change;
    if (!(volume > 0. && host.supportCubicMeters > 0.)) {
        return false;
    }
    const auto amount = motion::fluxPacket(0., work);
    return amount &&
           !__builtin_sub_overflow(stock.balance.internalEnergy, amount->internalEnergy,
                                   &stock.balance.internalEnergy) &&
           !__builtin_add_overflow(host.balance.internalEnergy, amount->internalEnergy, &host.balance.internalEnergy);
}

bool update(InsertSystem& result, const InsertSystem& rates, const world::MaterialInventory& inventory,
            double seconds) {
    for (std::size_t index = 0; index < result.bodies.size(); ++index) {
        auto& body = result.bodies[index];
        auto& edge = body.cube.edgeMeters;
        const auto& rate = rates.bodies[index];
        const double next = edge + 2. * seconds * rate.faceSpeedMetersPerSecond;
        if (!(next > 0.)) {
            return false;
        }
        for (auto& contact : body.contacts) {
            contact.sweepCubicMeters = 0.;
        }
        if (next == edge) {
            continue;
        }
        if (body.cut) {
            const double ratio = next / edge;
            body.cut->center = world::scaleVector(body.cut->center, ratio);
            body.cut->residual *= ratio * ratio;
        }
        edge = next;
        for (std::size_t entry = 0; entry < rate.contacts.size(); ++entry) {
            const auto& contact = rate.contacts[entry];
            auto& stock = result.portions[contact.stock];
            const auto volume = clippedVolume(inventory, body, stock, contact);
            body.contacts[entry].sweepCubicMeters = volume.value_or(0.) - stock.supportCubicMeters;
            if (!volume || !transferWork(stock, result.portions[contact.host], *volume, contact.pressurePascals)) {
                return false;
            }
        }
    }
    return true;
}
} // namespace

bool advanceInserts(world::MaterialInventory& inventory, const MagmaOcean& ocean, double seconds,
                    double* recoilWorkJoules) {
    if (!inventory.grid || !(seconds >= 0. && std::isfinite(seconds))) {
        return false;
    }
    if (seconds == 0. || inventory.layouts.empty()) {
        if (recoilWorkJoules) {
            *recoilWorkJoules = 0.;
        }
        return true;
    }
    auto system = collect(inventory, ocean);
    if (!system || !compatible(inventory, *system)) {
        return false;
    }
    auto limit = evaluate(*system, inventory);
    Outgoing outgoing;
    if (!propagate(outgoing, *system, inventory, seconds)) {
        return false;
    }
    // A nonconvergent interval fails as a whole, including earlier substeps.
    for (unsigned iteration = 0; iteration < 4096 && seconds > 0.; ++iteration) {
        if (!limit || !(*limit > 0.)) {
            return false;
        }
        if (std::isinf(*limit)) {
            seconds = 0.;
            break;
        }
        const double step = std::min(seconds, *limit);
        auto midpoint = *system;
        if (!update(midpoint, *system, inventory, .5 * step) || !evaluate(midpoint, inventory, true) ||
            !update(*system, midpoint, inventory, step)) {
            return false;
        }
        limit = evaluate(*system, inventory);
        if (!emit(outgoing, midpoint, *system, inventory, step, seconds - step)) {
            return false;
        }
        seconds -= step;
    }
    if (!limit || seconds > 0. || !compatible(inventory, *system)) {
        return false;
    }
    double work = 0.;
    if (!settle(outgoing, *system, inventory, work)) {
        return false;
    }
    publish(inventory, *system);
    if (recoilWorkJoules) {
        *recoilWorkJoules = work;
    }
    return true;
}

std::optional<double> insertFaceSpeedMetersPerSecond(const world::MaterialInventory& inventory, const MagmaOcean& ocean,
                                                     const world::PortionAddress& address) {
    if (!inventory.grid || inventory.layouts.empty()) {
        return {};
    }
    auto system = collect(inventory, ocean);
    if (!system || !evaluate(*system, inventory)) {
        return {};
    }
    for (const auto& body : system->bodies) {
        for (const auto& contact : body.contacts) {
            if (system->portions[contact.stock].address == address) {
                return body.faceSpeedMetersPerSecond;
            }
        }
    }
    return {};
}
} // namespace derivean::simulation::magma
