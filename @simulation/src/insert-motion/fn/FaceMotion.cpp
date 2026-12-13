#include "insert-motion/fn/FaceMotion.hpp"
#include "silicate-motion/fn/ConservativeFlux.hpp"
#include "world-body/fn/Ownership.hpp"
#include <algorithm>
#include <cmath>

namespace derivean::simulation::magma::inserts {
namespace {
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
            for (const auto& pulse : inventory.layouts.at(address(host)).inserts.at(contact.layoutIndex).outgoing) {
                if (!motion::postChange(host.balance, {0, pulse.kineticEnergy, pulse.momentum}) ||
                    !travel(result, pulse, seconds, system, contact.host)) {
                    return false;
                }
            }
        }
    }
    return true;
}

bool settle(Outgoing& outgoing, InsertSystem& system, world::MaterialInventory& inventory, double& recoilWorkJoules) {
    for (const auto& [key, pulses] : outgoing) {
        auto& balance = system.portions[key.first].balance;
        for (const auto& pulse : pulses) {
            if (!motion::postChange(balance, {0, pulse.kineticEnergy, pulse.momentum}, true)) {
                return false;
            }
        }
    }
    // A clipped pair can leave one owner with a net impulse. Compute the
    // change of bulk kinetic energy once per owner, after every incident
    // packet, retaining the exact impulse even on a planet-sized stock.
    for (auto& stock : system.portions) {
        const auto& before = world::portionAt(inventory, stock.address).balance;
        auto& after = stock.balance;
        if (before.momentum == after.momentum) {
            continue;
        }
        world::MaterialBalance impulse{};
        for (std::size_t axis = 0; axis < 3; ++axis) {
            if (__builtin_sub_overflow(after.momentum[axis], before.momentum[axis], &impulse.momentum[axis])) {
                return false;
            }
        }
        const auto sum = world::addVectors(world::momentumKilogramMetersPerSecond(before),
                                           world::momentumKilogramMetersPerSecond(after));
        const double work = -.5 * world::computeDotProduct(sum, world::momentumKilogramMetersPerSecond(impulse)) /
                            world::massKilograms(before);
        const auto packet = motion::fluxPacket(0., work);
        if (!packet || !motion::postChange(after, *packet)) {
            return false;
        }
        recoilWorkJoules += world::internalEnergyJoules(*packet);
    }
    for (auto& [key, pulses] : outgoing) {
        const auto& host = system.portions[key.first];
        inventory.layouts.at(address(host)).inserts.at(key.second).outgoing = std::move(pulses);
    }
    return true;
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
