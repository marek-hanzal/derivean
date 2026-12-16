#pragma once

#include "crustal-tectonics/fn/EvaluateLithosphericStress.hpp"
#include "crustal-tectonics/schema/CrustalTectonicsConfiguration.hpp"
#include "matter/schema/MaterialFields.hpp"
#include "thermodynamics/schema/ThermodynamicState.hpp"

#include <cstdint>
#include <span>
#include <vector>

namespace derivean::simulation::crustalTectonics {

struct CrustalTransportEdge {
    std::uint32_t firstColumn = 0U;
    std::uint32_t secondColumn = 0U;
    double unloadedBasalFluxCubicMetersPerSecond = 0.0;
    double edgeDrivingStressPascals = 0.0;
    double surfaceGravityStressFactorPascalsPerMeter = 0.0;
    double edgeYieldStressPascals = 0.0;
    double spreadingMobilityCubicMetersPerPascalSecond = 0.0;
};

struct CrustalTransportNetwork {
    std::vector<CrustalTransportEdge> edges;
    bool hasAnyDrivingFlux = false;
};

// Assembles lateral surface-layer Voronoi edges coupling basal convective shortening/extension
// with thin-plate Bingham critical-taper gravitational spreading (Rey et al. 2001; Bird 1991).
[[nodiscard]] CrustalTransportNetwork buildCrustalTransportNetwork(
    const world::MaterialFields& fields, std::span<const thermodynamics::ThermodynamicState> states,
    std::span<const double> upperMantleEdgeVelocitiesMetersPerSecond,
    std::span<const double> cellCreepingViscositiesPascalSeconds, const LithosphericStressField& stressField,
    const CrustalTectonicsConfiguration& configuration);

// Evaluates net lateral volumetric flux [m^3/s] across a crustal edge including uphill gravitational potential
// energy opposition on basal thrusting and downhill Bingham Poiseuille collapse above yield.
[[nodiscard]] double computeNetCrustalEdgeFluxCubicMetersPerSecond(const CrustalTransportEdge& edge,
                                                                   double radiusDifferenceMeters) noexcept;

// Conservatively transfers donorFraction of every species in donorCell to receiverCell using start-of-substep masses.
void transferSurfaceSpeciesPair(world::MaterialFields& workingFields, std::span<const double> snapshotMasses,
                                std::uint32_t donorCell, std::uint32_t receiverCell, double donorFraction,
                                double& donorTotalMassOut, double& transferredMassOut) noexcept;

} // namespace derivean::simulation::crustalTectonics
