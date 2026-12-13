#include "insert-motion/fn/FaceMotion.hpp"
#include "silicate-motion/fn/ConservativeFlux.hpp"
#include "world-transfer/fn/Parcel.hpp"
#include <algorithm>
#include <cmath>

namespace derivean::simulation::magma::inserts {
namespace {
// Keep planar characteristics up to one half-width beyond a face. Further
// out, edge diffraction is unresolved and the parent recovers the energy.
void append(std::vector<world::FacePulse>& pulses, world::FacePulse pulse, double reach) {
    if (pulse.innerMeters >= reach || !(pulse.outerMeters > pulse.innerMeters)) {
        return;
    }
    if (pulse.outerMeters > reach) {
        const double fraction = (reach - pulse.innerMeters) / (pulse.outerMeters - pulse.innerMeters);
        pulse.kineticEnergy = static_cast<world::QuantityCount>(static_cast<double>(pulse.kineticEnergy) * fraction);
        pulse.outerMeters = reach;
    }
    pulses.push_back(pulse);
}

// Even an interval ending after a pulse left the fine region must respect
// any intervening contact. Reflection from a second body is unresolved.
bool freePath(const InsertSystem& system, const InsertBody& body, double outer) {
    auto envelope = body.cube;
    envelope.edgeMeters = 2. * std::min(body.cube.edgeMeters, outer);
    return std::ranges::none_of(system.bodies, [&](const InsertBody& other) {
        return &body != &other && world::transfer::overlaps(other.cube, envelope);
    });
}

const auto& address(const InsertPortion& host) {
    return std::get<world::VolumeAddress>(host.address.owner);
}
} // namespace

bool propagate(Outgoing& outgoing, InsertSystem& system, const world::MaterialInventory& inventory, double seconds) {
    for (const auto& body : system.bodies) {
        for (const auto& contact : body.contacts) {
            if (contact.otherSide) {
                continue;
            }
            auto& host = system.portions[contact.host];
            auto& result = outgoing[{contact.host, contact.layoutIndex}];
            for (auto pulse : inventory.layouts.at(address(host)).inserts.at(contact.layoutIndex).outgoing) {
                if (__builtin_add_overflow(host.balance.internalEnergy, pulse.kineticEnergy,
                                           &host.balance.internalEnergy)) {
                    return false;
                }
                const double distance = pulse.soundSpeedMetersPerSecond * seconds;
                pulse.innerMeters += distance;
                pulse.outerMeters += distance;
                if (!freePath(system, body, pulse.outerMeters)) {
                    return false;
                }
                append(result, pulse, body.cube.edgeMeters);
            }
        }
    }
    return true;
}

bool emit(Outgoing& outgoing, const InsertSystem& midpoint, const InsertSystem& result, double seconds,
          double remaining) {
    for (std::size_t index = 0; index < result.bodies.size(); ++index) {
        const auto& body = midpoint.bodies[index];
        const double velocity = body.faceSpeedMetersPerSecond;
        const double edge = result.bodies[index].cube.edgeMeters;
        for (const auto& contact : body.contacts) {
            if (contact.otherSide || velocity == 0.) {
                continue;
            }
            const auto& host = midpoint.portions[contact.host];
            const double speed = host.state.soundSpeedMetersPerSecond;
            const double inner = .5 * edge + speed * remaining;
            const double outer = inner + (speed - velocity) * seconds;
            if (std::abs(velocity) >= speed || !freePath(result, result.bodies[index], outer)) {
                return false;
            }
            if (inner >= edge) {
                continue;
            }
            const double pressure = speed * host.state.densityKilogramsPerCubicMeter * velocity;
            // Pierce §1-11. Kinetic and compressive halves of the outgoing
            // work are equal. The host already received the full pressure work.
            double sweep = 0.;
            for (const auto& moved : result.bodies[index].contacts) {
                if (contact.host == moved.host) {
                    sweep += moved.sweepCubicMeters;
                }
            }
            const auto packet = motion::fluxPacket(0., .5 * pressure * sweep);
            if (!packet || packet->internalEnergy < 0) {
                return false;
            }
            append(outgoing.at({contact.host, contact.layoutIndex}),
                   {inner, outer, speed, velocity, pressure, packet->internalEnergy}, edge);
        }
    }
    return true;
}

bool settle(Outgoing& outgoing, InsertSystem& system, world::MaterialInventory& inventory) {
    for (const auto& [key, pulses] : outgoing) {
        auto& balance = system.portions[key.first].balance;
        for (const auto& pulse : pulses) {
            if (__builtin_sub_overflow(balance.internalEnergy, pulse.kineticEnergy, &balance.internalEnergy)) {
                return false;
            }
        }
    }
    for (auto& [key, pulses] : outgoing) {
        const auto& host = system.portions[key.first];
        inventory.layouts.at(address(host)).inserts.at(key.second).outgoing = std::move(pulses);
    }
    return true;
}

const world::FacePulse* pulseAt(const world::MaterialInsert& insert, world::Vector3Double position,
                                world::Vector3Double& normal) {
    const auto offset = world::subtractVectors(position, insert.cube.centerMeters);
    const double half = .5 * insert.cube.edgeMeters;
    double distance = 0.;
    for (const auto& axis : insert.cube.axes) {
        const double coordinate = world::computeDotProduct(offset, axis);
        if (std::abs(coordinate) >= half) {
            if (distance > 0.) {
                return nullptr; // Outside the projection of all six faces.
            }
            normal = world::scaleVector(axis, std::copysign(1., coordinate));
            distance = std::abs(coordinate);
        }
    }
    for (const auto& pulse : insert.outgoing) {
        if (distance >= pulse.innerMeters && distance < pulse.outerMeters) {
            return &pulse;
        }
    }
    return nullptr;
}

double kineticJoules(const world::MaterialInventory& inventory) {
    double kinetic = 0.;
    for (const auto& [root, layout] : inventory.layouts) {
        for (const auto& insert : layout.inserts) {
            for (const auto& pulse : insert.outgoing) {
                kinetic += world::internalEnergyJoules({0, pulse.kineticEnergy});
            }
        }
    }
    return kinetic;
}
} // namespace derivean::simulation::magma::inserts
