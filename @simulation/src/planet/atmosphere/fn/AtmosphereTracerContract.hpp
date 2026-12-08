#pragma once

#include "planet/type/PlanetAtmosphereConfiguration.hpp"
#include "planet/type/PlanetConfiguration.hpp"
#include "planet/type/PlanetState.hpp"
#include "sphere/type/VoronoiSphereGrid.hpp"

#include <cstdint>

namespace derivean::simulation::planet {

// Instantaneous combined broadband shortwave optical depth tau_tracer = kappa_lower * m_lower + kappa_upper * m_upper
// (Robock 2000; Timmreck 2012; docs/world-authority.md volcanic carrier contract).
double computeAtmosphereTracerOpticalDepth(
    const PlanetAtmosphereConfiguration& configuration,
    double lowerLayerSuspendedTracerMassKilogramsPerSquareMeter,
    double upperLayerSuspendedTracerMassKilogramsPerSquareMeter
) noexcept;

// Direct Beer-Lambert shortwave transmittance exp(-min(tau, maxTau)), returning exact 1.0 when tau <= 0.
double computeBeerLambertSolarTransmittance(
    double opticalDepth,
    double maximumOpticalDepth
) noexcept;

// Time-averaged Beer-Lambert shortwave transmittance over [0, intervalDurationSeconds] for exponentially
// settling/removing lower tephra and upper stratospheric aerosol via paneled 8-point Gauss-Legendre quadrature
// (exact 1.0 at zero loading, exact exp(-tau_0) when removal timescales <= 0, < 1e-7 accuracy from 1 s to 100 ky).
double computeTimeAveragedBeerLambertSolarTransmittance(
    const PlanetAtmosphereConfiguration& configuration,
    double initialLowerLayerSuspendedTracerMassKilogramsPerSquareMeter,
    double initialUpperLayerSuspendedTracerMassKilogramsPerSquareMeter,
    double intervalDurationSeconds
) noexcept;

// Shared 48-bit global tracer budget conservation residual:
//   (currentTotal - initialTotal - cumulativeSource) / max(initialTotal + cumulativeSource, 1.0)
// where currentTotal = lowerSuspended + upperSuspended + lowerDeposited + upperRemoved (mass or enthalpy).
double computeRelativeAtmosphereTracerBudgetDrift(
    double currentTotalTracerQuantity,
    double initialTotalTracerQuantity,
    double cumulativeSourceTracerQuantity
) noexcept;

// Resizes and zeroes all 16 per-cell atmospheric tracer vectors and scalar initial baselines on PlanetState.
void resetPlanetAtmosphereTracerStateVectors(
    PlanetState& state,
    std::uint32_t totalCellCount
) noexcept;

// Pure initial-state seeder establishing exact uniform tracer mixing ratios q_k = m_tracer_k / m_air_k
// across every cell with positive layer air mass (leaving airless cells strictly at zero tracer mass).
void initializeUniformAtmosphereTracerMixingRatio(
    const sphere::VoronoiSphereGrid& grid,
    const PlanetConfiguration& configuration,
    double lowerLayerMixingRatio,
    double upperLayerMixingRatio,
    double specificEnthalpyJoulesPerKilogram,
    PlanetState& state
) noexcept;

} // namespace derivean::simulation::planet
