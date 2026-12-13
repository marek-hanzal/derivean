#include "silicate-motion/fn/ConservativeFlux.hpp"
#include "silicate-motion/fn/Acoustics.hpp"
#include <algorithm>
#include <cmath>

namespace derivean::simulation::motion {

namespace {
std::optional<world::MaterialBalance> advect(Transport& transport, FlowCell& donor, FlowCell& receiver, double mass,
                                             unsigned exitSide, unsigned entrySide) {
    world::MaterialBalance moved{};
    if (!mass) {
        return moved;
    }
    auto& batch = transport.batches[entrySide >= 4 ? receiver.radialBatch : receiver.depth];
    auto& first = entrySide >= 4 ? receiver.firstRadialDelivery : receiver.firstDelivery;
    auto& tails = batch.massResiduals;
    const auto route = std::pair{donor.address, receiver.address};
    auto found = tails.empty() ? tails.end() : tails.find(route);
    const auto residual = found == tails.end() ? 0. : found->second;
    auto amount = fluxPacket(mass, 0.);
    if (!amount) {
        return {};
    }
    // A previous sub-quantum tail can disappear in a direct addition to
    // a macroscopic flux. Carry in units of mass only after quantization.
    double difference = (mass - world::massKilograms(*amount)) + residual;
    constexpr double quantum = 1. / (std::uint64_t{1} << static_cast<unsigned>(world::massFractionBits));
    if (std::abs(difference) > .5 * quantum || (std::abs(difference) == .5 * quantum && amount->mass % 2 != 0)) {
        const int carry = difference > 0. ? 1 : -1;
        if (__builtin_add_overflow(amount->mass, carry, &amount->mass)) {
            return {};
        }
        difference -= carry * quantum;
    }
    if (difference) {
        tails[route] = difference;
    } else if (found != tails.end()) {
        tails.erase(found);
    }
    if (amount->mass && !world::dispatch(donor.stock, donor.address, receiver.address, exitSide, entrySide,
                                         amount->mass, batch.deliveries, first, moved)) {
        return {};
    }
    return moved;
}
} // namespace

// The two cells read the same old state and post the very same integer packet.
// The energy here includes transport of kinetic energy. Convert back to U only
// after every face of the destination has contributed its impulse.
bool transportAcross(Transport& transport, FlowCell& left, FlowCell& right, world::Vector3Double normal,
                     double areaSeconds, double separation, double referencePressure, double potentialDrop,
                     double sweptCubicMeters, double leftWallSeconds, double rightWallSeconds, unsigned leftSide,
                     unsigned rightSide) {
    const auto contact =
        acousticContact(left.pressureDeviation, world::computeDotProduct(left.velocity, normal), left.impedance,
                        right.pressureDeviation, world::computeDotProduct(right.velocity, normal), right.impedance);
    // Springel (2010), equation 10. Only advection is relative to the moving face.
    const double volume = areaSeconds * contact.normalVelocity;
    const double relativeVolume = volume - sweptCubicMeters;
    auto& donor = relativeVolume >= 0. ? left : right;
    const double mass = relativeVolume * donor.density;
    // Harmonic face viscosity, pairwise backward drag. Six incident faces
    // share each cell's available momentum so stiff pairs cannot overshoot.
    const double resistance = separation * .5 * (1. / left.viscosity + 1. / right.viscosity);
    // When one side meets several layers, split its drag budget by overlap area.
    const double budget =
        std::max(leftWallSeconds, areaSeconds) / left.mass + std::max(rightWallSeconds, areaSeconds) / right.mass;
    const double conductance = areaSeconds / (resistance + 6. * budget);
    const auto shear = world::scaleVector(world::subtractVectors(left.velocity, right.velocity), conductance);
    const auto impulse = world::addVectors(world::scaleVector(normal, areaSeconds * contact.pressureDeviation), shear);
    const bool forward = mass >= 0.;
    const auto moved = forward ? advect(transport, left, right, mass, leftSide, rightSide)
                               : advect(transport, right, left, -mass, rightSide, leftSide);
    if (!moved) {
        return false;
    }
    const double transferred = (forward ? 1. : -1.) * world::massKilograms(*moved);
    const double energy = .5 * transferred * world::computeVectorLengthSquared(donor.velocity) +
                          volume * (referencePressure + contact.pressureDeviation) +
                          .5 * world::computeDotProduct(shear, world::addVectors(left.velocity, right.velocity));
    auto packet = fluxPacket(0., energy, impulse);
    if (!packet || !postChange(*packet, *moved, !forward) || !postChange(left.change, *packet, true) ||
        !postChange(right.change, *packet)) {
        return false;
    }
    // Total (internal + kinetic + potential) energy is conserved in a fixed gravity field.
    const double work = .5 * transferred * potentialDrop;
    left.mechanicalWork += work;
    right.mechanicalWork += work;
    return true;
}
} // namespace derivean::simulation::motion
