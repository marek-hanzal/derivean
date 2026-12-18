#pragma once

#include "crustal-tectonics/fn/EvaluateLithosphericStress.hpp"
#include "crustal-tectonics/schema/CrustalTectonicsConfiguration.hpp"
#include "matter/schema/MaterialFields.hpp"
#include "thermodynamics/schema/ThermodynamicState.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <span>
#include <vector>

namespace derivean::simulation::crustalTectonics {

struct CrustalTransportEdge {
    std::uint32_t gridEdgeIndex = 0U;
    std::uint32_t firstColumn = 0U;
    std::uint32_t secondColumn = 0U;
    double unloadedBasalFluxCubicMetersPerSecond = 0.0;
    double edgeDrivingStressPascals = 0.0;
    double inverseEdgeDrivingStressPerPascal = 0.0;
    double surfaceGravityStressFactorPascalsPerMeter = 0.0;
    double edgeYieldStressPascals = 0.0;
    // Exact Bingham Poiseuille slot yield pressure difference (2 * L / b) * tau_y [Pa] so wall shear stress
    // tau_w = (b / 2) * |dp/dx| reaches tau_y at |Delta h|_y = 2 * L * tau_y / (rho * g * b) (Derksen 2013 App. A.1).
    double spreadingYieldPressurePascals = 0.0;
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

// Evaluates basal mantle-driven lateral volumetric flux [m^3/s] across a crustal edge including uphill gravitational
// potential energy opposition on basal thrusting.
[[nodiscard]] inline double computeBasalCrustalEdgeFluxCubicMetersPerSecond(const CrustalTransportEdge& edge,
                                                                            double radiusDifferenceMeters) noexcept {
    const double topographicStress = edge.surfaceGravityStressFactorPascalsPerMeter * std::abs(radiusDifferenceMeters);
    const bool pushingUphill = (edge.unloadedBasalFluxCubicMetersPerSecond > 0.0 && radiusDifferenceMeters < 0.0) ||
                               (edge.unloadedBasalFluxCubicMetersPerSecond < 0.0 && radiusDifferenceMeters > 0.0);
    const double basalResistance =
        pushingUphill ? (edge.edgeYieldStressPascals + topographicStress) : edge.edgeYieldStressPascals;
    const double basalPlasticFactor =
        (edge.edgeDrivingStressPascals > basalResistance && edge.edgeDrivingStressPascals > 0.0)
            ? (1.0 - basalResistance * edge.inverseEdgeDrivingStressPerPascal)
            : 0.0;
    return basalPlasticFactor * edge.unloadedBasalFluxCubicMetersPerSecond;
}

// Evaluates net lateral volumetric flux [m^3/s] across a crustal edge including uphill gravitational potential
// energy opposition on basal thrusting and downhill Bingham Poiseuille collapse above yield.
[[nodiscard]] inline double computeNetCrustalEdgeFluxCubicMetersPerSecond(const CrustalTransportEdge& edge,
                                                                          double radiusDifferenceMeters) noexcept {
    const double basalFlux = computeBasalCrustalEdgeFluxCubicMetersPerSecond(edge, radiusDifferenceMeters);
    const double topographicStress = edge.surfaceGravityStressFactorPascalsPerMeter * std::abs(radiusDifferenceMeters);
    const double spreadingYieldPressure =
        edge.spreadingYieldPressurePascals > 0.0 ? edge.spreadingYieldPressurePascals : edge.edgeYieldStressPascals;
    const double excessTopographicStress = std::max(0.0, topographicStress - spreadingYieldPressure);
    double spreadingFlux = 0.0;
    if (excessTopographicStress > 0.0 && edge.spreadingMobilityCubicMetersPerPascalSecond > 0.0) {
        const double directionSign = radiusDifferenceMeters >= 0.0 ? 1.0 : -1.0;
        spreadingFlux = directionSign * edge.spreadingMobilityCubicMetersPerPascalSecond * excessTopographicStress;
    }
    return basalFlux + spreadingFlux;
}

// Conservatively transfers donorFraction of every species in donorCell to receiverCell using start-of-substep masses.
void transferSurfaceSpeciesPair(world::MaterialFields& workingFields, std::span<const double> snapshotMasses,
                                std::uint32_t donorCell, std::uint32_t receiverCell, double donorFraction,
                                double& donorTotalMassOut, double& transferredMassOut) noexcept;

} // namespace derivean::simulation::crustalTectonics
