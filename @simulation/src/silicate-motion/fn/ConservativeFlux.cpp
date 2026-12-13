#include "silicate-motion/fn/ConservativeFlux.hpp"
#include "silicate-motion/fn/Acoustics.hpp"
#include <algorithm>
#include <cmath>

namespace derivean::simulation::motion {

bool postChange(world::MaterialBalance& balance, world::MaterialBalance quantity, bool subtract) {
    const auto change = [subtract](auto& amount, auto delta) {
        return subtract ? !__builtin_sub_overflow(amount, delta, &amount)
                        : !__builtin_add_overflow(amount, delta, &amount);
    };
    return change(balance.mass, quantity.mass) && change(balance.internalEnergy, quantity.internalEnergy) &&
           change(balance.momentum[0], quantity.momentum[0]) && change(balance.momentum[1], quantity.momentum[1]) &&
           change(balance.momentum[2], quantity.momentum[2]);
}

namespace {
void receive(Transport& transport, FlowCell& receiver, const FlowCell& donor, double mass) {
    if (mass == 0. || receiver.portion->composition == donor.portion->composition) {
        return;
    }
    if (!receiver.mixture) {
        transport.incomingDifferences.emplace_back();
        receiver.mixture = transport.incomingDifferences.size();
    }
    auto& differences = transport.incomingDifferences[receiver.mixture - 1];
    const auto& incoming = transport.fractions[donor.portion->composition];
    const auto& existing = transport.fractions[receiver.portion->composition];
    for (std::size_t index = 0; index < differences.size(); ++index) {
        differences[index] += mass * (incoming[index] - existing[index]);
    }
}
} // namespace

// The two cells read the same old state and post the very same integer packet.
// The energy here includes transport of kinetic energy. Convert back to U only
// after every face of the destination has contributed its impulse.
bool transportAcross(Transport& transport, FlowCell& left, FlowCell& right, world::Vector3Double normal,
                     double areaSeconds, double separation, double referencePressure, double potentialDrop,
                     double sweptCubicMeters, double leftWallSeconds, double rightWallSeconds) {
    const auto contact =
        acousticContact(left.pressureDeviation, world::computeDotProduct(left.velocity, normal), left.impedance,
                        right.pressureDeviation, world::computeDotProduct(right.velocity, normal), right.impedance);
    // Springel (2010), equation 10. Only advection is relative to the moving face.
    const double volume = areaSeconds * contact.normalVelocity;
    const double relativeVolume = volume - sweptCubicMeters;
    const auto& donor = relativeVolume >= 0. ? left : right;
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
    const auto momentum = world::addVectors(world::scaleVector(donor.velocity, mass), impulse);
    const double energy = mass * donor.specificTotalEnergy + volume * (referencePressure + contact.pressureDeviation) +
                          .5 * world::computeDotProduct(shear, world::addVectors(left.velocity, right.velocity));
    const auto packet = fluxPacket(mass, energy, momentum);
    if (!packet || !postChange(left.change, *packet, true) || !postChange(right.change, *packet)) {
        return false;
    }
    const double transferred = world::massKilograms(*packet);
    if (transferred >= 0.) {
        receive(transport, right, left, transferred);
    } else {
        receive(transport, left, right, -transferred);
    }
    // Total (internal + kinetic + potential) energy is conserved in a fixed gravity field.
    const double work = .5 * transferred * potentialDrop;
    left.mechanicalWork += work;
    right.mechanicalWork += work;
    return true;
}
} // namespace derivean::simulation::motion
