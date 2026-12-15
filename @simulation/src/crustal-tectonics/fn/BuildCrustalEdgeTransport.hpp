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
    double basalAdvectionFluxCubicMetersPerSecond = 0.0;
    double flexuralConductanceSquareMetersPerSecond = 0.0;
};

struct CrustalTransportNetwork {
    std::vector<CrustalTransportEdge> edges;
    bool hasAnyDrivingFlux = false;
};

// Assembles lateral surface-layer Voronoi edges coupling basal convective shortening/extension
// with thin-plate gravitational flexural spreading diffusivity (Turcotte & Schubert 2014 Ch. 3 & 6).
[[nodiscard]] CrustalTransportNetwork buildCrustalTransportNetwork(
    const world::MaterialFields& fields, std::span<const thermodynamics::ThermodynamicState> states,
    std::span<const double> upperMantleEdgeVelocitiesMetersPerSecond,
    std::span<const double> cellCreepingViscositiesPascalSeconds, const LithosphericStressField& stressField,
    const CrustalTectonicsConfiguration& configuration);

} // namespace derivean::simulation::crustalTectonics
