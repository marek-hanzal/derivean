#pragma once

#include "matter/fn/MaterialTotals.hpp"

namespace derivean::simulation::columnImpacts {

struct ColumnBolideBatchAccumulator {
    world::CompensatedSum incomingMass{};
    world::CompensatedSum accretedCoreMass{};
    world::CompensatedSum accretedIronMass{};
    world::CompensatedSum accretedSilicateMass{};
    world::CompensatedSum accretedVolatileMass{};
    world::CompensatedSum escapedMass{};
    world::CompensatedSum atmosphericEscapeMass{};
    world::CompensatedSum deliveredKineticEnergy{};
    world::CompensatedSum incomingEnthalpy{};
    world::CompensatedSum atmosphericHeatingEnergy{};
    world::CompensatedSum shockThermalEnergy{};
    world::CompensatedSum impactMeltVolume{};
    world::CompensatedSum seismicEnergy{};
    world::CompensatedSum ejectaEnergy{};
    world::CompensatedSum escapedEnergy{};
    world::CompensatedSum atmosphericEscapeKineticEnergy{};
    world::CompensatedSum excavatedCrustMass{};
    world::CompensatedSum incomingLinearMomentumCoordinateX{};
    world::CompensatedSum incomingLinearMomentumCoordinateY{};
    world::CompensatedSum incomingLinearMomentumCoordinateZ{};
    world::CompensatedSum deliveredLinearMomentumCoordinateX{};
    world::CompensatedSum deliveredLinearMomentumCoordinateY{};
    world::CompensatedSum deliveredLinearMomentumCoordinateZ{};
    world::CompensatedSum escapedLinearMomentumCoordinateX{};
    world::CompensatedSum escapedLinearMomentumCoordinateY{};
    world::CompensatedSum escapedLinearMomentumCoordinateZ{};
    world::CompensatedSum escapedLinearMomentumBound{};
    world::CompensatedSum incomingAngularMomentumCoordinateX{};
    world::CompensatedSum incomingAngularMomentumCoordinateY{};
    world::CompensatedSum incomingAngularMomentumCoordinateZ{};
    world::CompensatedSum deliveredAngularMomentumCoordinateX{};
    world::CompensatedSum deliveredAngularMomentumCoordinateY{};
    world::CompensatedSum deliveredAngularMomentumCoordinateZ{};
    world::CompensatedSum escapedAngularMomentumCoordinateX{};
    world::CompensatedSum escapedAngularMomentumCoordinateY{};
    world::CompensatedSum escapedAngularMomentumCoordinateZ{};
};

} // namespace derivean::simulation::columnImpacts
