#pragma once

#include "planet/atmosphere/type/AtmosphereContrastColumn.hpp"
#include "planet/atmosphere/type/AtmosphereEdgeContrastRatios.hpp"
#include "sphere/type/VoronoiSphereGrid.hpp"

#include <vector>

namespace derivean::simulation::planet {

// Computes hydrostatic exponential decay weight exp(-max(0, deltaPhi) / (R_d * T_scale)) clamped to [exp(-60), 1].
double computeAtmosphereHydrostaticDecayWeight(
    double positiveGeopotentialJumpJoulesPerKilogram,
    double specificGasConstantJoulesPerKilogramKelvin,
    double scaleTemperatureKelvin
) noexcept;

// Evaluates pairwise Audusse et al. (2004) hydrostatically reconstructed pressure ratios across SCVT edges
// matching PlanetAtmosphereEdgeFlux.comp.slang with uncapped DeltaPhi_12 = R_d * T_1 * ln(1 + m_1 / m_2).
AtmosphereEdgeContrastRatios computeAtmosphereEdgeHydrostaticContrastRatios(
    const sphere::VoronoiSphereGrid& grid,
    const std::vector<AtmosphereContrastColumn>& columns,
    double specificGasConstantJoulesPerKilogramKelvin,
    double minimumAtmosphereTemperatureKelvin
) noexcept;

} // namespace derivean::simulation::planet
