#pragma once
#include "silicate-motion/schema/Transport.hpp"
#include "world-balance/fn/PostChange.hpp"
#include "world-balance/fn/Quantities.hpp"
#include "world-vector/fn/Vector3DoubleOperations.hpp"

namespace derivean::simulation::motion {

// An interface increment can round to zero even while other components
// resolve. Round each component to nearest, ties to even, before posting the
// identical packet to both owners. Stock construction remains strict.
inline std::optional<world::MaterialBalance> fluxPacket(double mass, double energy,
                                                        world::Vector3Double momentum = {}) {
    const auto resolved = [](double value, int bits) {
        return std::abs(value) <= std::ldexp(.5, -bits) ? 0. : value;
    };
    return world::makeBalance(resolved(mass, world::massFractionBits),
                              resolved(energy, world::internalEnergyFractionBits),
                              {resolved(momentum.coordinateX, world::momentumFractionBits),
                               resolved(momentum.coordinateY, world::momentumFractionBits),
                               resolved(momentum.coordinateZ, world::momentumFractionBits)});
}

using world::postChange;
bool transportAcross(Transport& transport, FlowCell& left, FlowCell& right, world::Vector3Double normal,
                     double areaSeconds, double separation, double referencePressure, double potentialDrop,
                     double sweptCubicMeters = 0., double leftWallSeconds = 0., double rightWallSeconds = 0.,
                     unsigned leftSide = 4, unsigned rightSide = 5);

inline double kineticEnergy(double mass, world::Vector3Double momentum) {
    return world::computeVectorLengthSquared(momentum) / (2. * mass);
}
} // namespace derivean::simulation::motion
