#pragma once

#include "crust-evolution/schema/CrustEdgeTransportPlan.hpp"
#include "crust-evolution/schema/CrustPlanetState.hpp"
#include "math/schema/Vector3Double.hpp"
#include "sphere/schema/VoronoiSphereGrid.hpp"
#include "tectonic-plates/schema/TectonicPlatePlanetState.hpp"

#include <cstdint>
#include <span>
#include <vector>

namespace derivean::simulation::crustEvolution {

// Precompute exact spherical Stokes rigid-plate edge area-flux rates and non-interior boundary edge indices once per
// outer step (both remain constant across all crustal advection subcycles within the step).
void precomputeCrustEdgeStokesFluxRates(const sphere::VoronoiSphereGrid& grid,
                                        const tectonicPlates::TectonicPlatePlanetState& plateState,
                                        std::span<const math::Vector3Double> cellAngularVelocities,
                                        std::vector<double>& edgeFirstStokesFluxRatesOut,
                                        std::vector<double>& edgeSecondStokesFluxRatesOut,
                                        std::vector<std::uint32_t>& activeBoundaryEdgeIndicesOut);

// Upper bound on per-cell outward Stokes area-export fraction per second across all incident edges so subcycle
// selection guarantees exact donorScales == 1.0 (unclipped Stokes rigid-body invariance on irregular polygons).
[[nodiscard]] double computeMaximumCellOutwardStokesRatePerSecond(
    const sphere::VoronoiSphereGrid& grid, const tectonicPlates::TectonicPlatePlanetState& plateState,
    std::span<const double> edgeFirstStokesFluxRates, std::span<const double> edgeSecondStokesFluxRates,
    std::vector<double>& scratchCellOutflowRates);

// Plan exact spherical Stokes plate-velocity fluxes, boundary opening/subduction areas, and
// positivity-preserving per-cell donor outflow scale factors for one crustal advection subcycle.
void planCrustEdgeTransport(const sphere::VoronoiSphereGrid& grid,
                            const tectonicPlates::TectonicPlatePlanetState& plateState,
                            const CrustPlanetState& crustState, std::span<const double> edgeFirstStokesFluxRates,
                            std::span<const double> edgeSecondStokesFluxRates, double subcycleDeltaSeconds,
                            std::vector<CrustEdgeTransportPlan>& edgePlans, std::vector<double>& cellTotalOutflowArea,
                            std::vector<double>& donorScales);

} // namespace derivean::simulation::crustEvolution
