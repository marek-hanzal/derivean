#pragma once

#include "surface-flow-patch/constant/SurfaceFlowPatchSettings.hpp"
#include "surface-flow-patch/fn/EvaluateConvectivePlateField.hpp"
#include "surface-flow-patch/schema/LocalSurfaceFlowPatch.hpp"

#include <array>
#include <cstddef>
#include <span>

namespace derivean::engine::surfaceFlowPatch {

struct ConvectiveCrustStepResult {
    double effectiveConductiveLayerMeters = defaultRadiativeConductiveBoundaryLayerMeters;
    double convectiveRenewalRatePerSecond = 0.0;
};

inline constexpr std::size_t activeTileConvectiveProfileBins = 33U;

struct ActiveTileConvectiveThermalSummary {
    bool valid = false;
    double minimumProfileTemperatureKelvin = 0.0;
    double maximumProfileTemperatureKelvin = 0.0;
    std::array<double, activeTileConvectiveProfileBins> profileTemperaturesKelvin{};
};

// Returns true when a wet molten-silicate cell's surface skin has formed a coherent viscoelastic chilled crust
// (>= 6 cm conductive boundary layer per Hon et al. 1994) or crystallized below the melt percolation threshold
// (Costa, Caricchi & Bagdassarov 2009; Solomatov 2000).
[[nodiscard]] bool isWetSilicateCellSkinCrystalLocked(const simulation::surfaceFlow::SurfaceFlowCellState& cell,
                                                      double skinTemperatureKelvin,
                                                      double crustThicknessMeters = 0.0) noexcept;

// Evaluates uniform domain-wide crustal-lid advection mobility in [0, 1] from 2D solid-plate percolation jamming
// (Costa, Caricchi & Bagdassarov 2009; Solomatov 2000). Preserves residual flow mobility on small localized lava
// lakes (< 50% of one tile) while mechanically locking spanning basaltic crustal mosaics on global magma oceans.
[[nodiscard]] double evaluateDomainCrustalLidAdvectionMobility(std::size_t wetSilicateCellCount,
                                                               std::size_t crystalLockedWetCellCount) noexcept;

// Advances one fluid cell's conductive chilled-crust boundary-layer thickness [m], triggers cyclic Rayleigh-Taylor
// slab foundering delamination pulses once h >= h_crit (Turcotte & Schubert 2014, Ch. 4 & 6; Hon et al. 1994;
// Solomatov 2000), and evaluates its convective upwelling renewal rate [1/s]. Modulates strictly internal bulk-to-skin
// heat exchange conductance so mass, volume, and First-Law thermal energy remain conserved to machine precision.
[[nodiscard]] ConvectiveCrustStepResult advanceCellConvectiveCrustThicknessMeters(
    const simulation::surfaceFlow::SurfaceFlowCellState& cell, double skinTemperatureKelvin,
    double surfaceGravityMetersPerSecondSquared, double thermalExpansivityPerKelvin,
    double kinematicRenewalRatePerSecond, float convectiveRiftWeight, float criticalCrustFactor,
    double runningElapsedSeconds, double substepSeconds, bool enableConvectiveCrustFoundering,
    double& crustThicknessMetersInOut) noexcept;

// Summarizes live chilled-plate, rift-flank, and incandescent-rift skin temperatures directly from committed tile
// cell arrays binned by riftWeight in [0, 1] for open-boundary inflow and unvisited wet apron continuity.
[[nodiscard]] ActiveTileConvectiveThermalSummary summarizeTileConvectiveTemperatures(
    const LocalSurfaceFlowPatch& tile, std::span<const simulation::surfaceFlow::SurfaceFlowCellState> tileCells,
    std::span<const double> tileSkinTemperaturesKelvin, double elapsedSeconds) noexcept;

[[nodiscard]] double evaluateConvectiveSummaryTemperatureKelvin(const ActiveTileConvectiveThermalSummary& summary,
                                                                double riftWeight) noexcept;

} // namespace derivean::engine::surfaceFlowPatch
