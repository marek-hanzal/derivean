#pragma once

#include "column-climate/constant/ColumnClimateConstants.hpp"
#include "column-climate/schema/LateralClimateHeatTransportInputs.hpp"
#include "column-climate/schema/LateralClimateHeatTransportWorkspace.hpp"
#include "column-climate/schema/LateralClimateThermalForcing.hpp"
#include "column-climate/schema/PlanetaryOceanCirculationField.hpp"
#include "column-climate/schema/TwoDimensionalSurfaceWindField.hpp"
#include "column-hydrosphere/constant/ColumnHydrosphereConstants.hpp"
#include "planet-columns/schema/PlanetColumns.hpp"

#include <algorithm>
#include <cmath>
#include <span>
#include <vector>

namespace derivean::core {
class WorkQueue;
} // namespace derivean::core

namespace derivean::simulation::columnClimate {

// Maps active-ocean horizontal + upwelling heat convergence [W/m^2] to ocean-to-sea-ice basal heat flux [W/m^2]
// (warm western boundary currents melt sea ice poleward; cold eastern/subpolar divergence permits sea ice equatorward).
[[nodiscard]] inline double computeOceanBasalHeatFluxWattsPerSquareMeter(
    double oceanHeatConvergenceWattsPerSquareMeter) noexcept {
    if (!std::isfinite(oceanHeatConvergenceWattsPerSquareMeter)) {
        return columnHydrosphere::temperatePolarOceanHeatFluxWattsPerSquareMeter;
    }
    return std::clamp(columnHydrosphere::temperatePolarOceanHeatFluxWattsPerSquareMeter +
                          oceanBasalHeatFluxConvergenceWeight * oceanHeatConvergenceWattsPerSquareMeter,
                      oceanBasalHeatFluxMinimumWattsPerSquareMeter, oceanBasalHeatFluxMaximumWattsPerSquareMeter);
}

// Evaluates per-column terrestrial snow cover fraction [0, 1] strictly on subaerial, sub-boiling, non-molten land when
// condensed surface water is present, and returns the exact insolation-weighted global mean bare Bond albedo.
[[nodiscard]] double evaluateTerrestrialSnowCoverAndMeanBareAlbedo(
    const planetColumns::PlanetColumns& columns, std::span<const double> latitudeInsolationFactors,
    bool atmosphereActive, double totalSpatialSurfaceWaterMassKilograms,
    std::vector<double>& terrestrialSnowCoverFractionOut, core::WorkQueue* workQueue = nullptr,
    LateralClimateSurfaceScan* surfaceScanOut = nullptr, double precomputedMeanSurfaceTemperatureKelvin = 0.0);

// Solves the steady-state 2D coupled ocean+atmosphere nonlinear surface energy balance for potential temperature
// theta = T + Delta T_lapse via damped Newton-BiCGSTAB over strictly diagonally dominant M-matrix Jacobians.
// Emits exact skew-symmetric edge-flux lateral heat convergence (sum_i A_i F_lat[i] == 0 to < 1e-14 relative),
// elevation-attenuated greenhouse factors, terrestrial snow cover, and ocean basal heat flux (bitwise 1T == NT).
// Allocation-reusing overload populating forcingOut in place while retaining existing vector capacities.
void evaluateLateralClimateHeatTransportInto(const planetColumns::PlanetColumns& columns,
                                             const TwoDimensionalSurfaceWindField& surfaceWindField,
                                             const PlanetaryOceanCirculationField& oceanCirculationField,
                                             const LateralClimateHeatTransportInputs& inputs,
                                             LateralClimateThermalForcing& forcingOut,
                                             core::WorkQueue* workQueue = nullptr,
                                             LateralClimateHeatTransportWorkspace* workspace = nullptr);

[[nodiscard]] LateralClimateThermalForcing evaluateLateralClimateHeatTransport(
    const planetColumns::PlanetColumns& columns, const TwoDimensionalSurfaceWindField& surfaceWindField,
    const PlanetaryOceanCirculationField& oceanCirculationField, const LateralClimateHeatTransportInputs& inputs,
    core::WorkQueue* workQueue = nullptr, LateralClimateHeatTransportWorkspace* workspace = nullptr);

} // namespace derivean::simulation::columnClimate
