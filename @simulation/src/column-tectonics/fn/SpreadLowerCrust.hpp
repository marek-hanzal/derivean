#pragma once

#include "column-tectonics/constant/ColumnTectonicsConstants.hpp"
#include "column-tectonics/schema/ColumnLowerCrustSpreadingProperties.hpp"
#include "column-tectonics/schema/LowerCrustalSpreadingWorkspace.hpp"
#include "planet-chronology/constant/PlanetGenerationTime.hpp"
#include "planet-columns/fn/CompactColumnGridGeometry.hpp"
#include "planet-columns/schema/PlanetColumns.hpp"

#include <cstdint>
#include <span>
#include <vector>

namespace derivean::core {
class WorkQueue;
} // namespace derivean::core

namespace derivean::simulation::columnTectonics {

// Evaluates Moho temperature (exact 1D Dirichlet radiogenic boundary condition), integrated lithospheric brittle +
// olivine support, and Bird (1991) Arrhenian Poiseuille lower-crustal collapse properties for one continental column.
[[nodiscard]] ColumnLowerCrustSpreadingProperties computeColumnLowerCrustSpreadingProperties(
    const planetColumns::PlanetColumns& columns, std::uint32_t columnIndex, double gravity,
    double felsicBuoyancyDensity, double felsicFactor,
    double elapsedSeconds = chronology::planetGenerationEnd.epochSeconds,
    double planetaryHydrationFraction = -1.0) noexcept;

// Evaluates raw signed Bird (1991) ductile lower-crustal spreading mass transfer (+ = first -> second) across one edge.
[[nodiscard]] double evaluateEdgeRawLowerCrustSpreadingMassKilograms(
    const planetColumns::PlanetColumns& columns, const planetColumns::CompactEdgeMetrics& edgeMetrics,
    std::span<const double> cellLowerCrustExcessMeters,
    std::span<const double> cellLowerCrustDiffusivitySquareMetersPerSecond, double substepDuration) noexcept;

// Evaluates the maximum discrete explicit parabolic lower-crustal diffusion rate max_i[(D_lc(i)/A_i)*sum(L_e/d_e)]
// [s^-1] across all columns so coupled crustal advection substeps respect the Bird (1991) diffusion CFL bound.
[[nodiscard]] double computeMaximumLowerCrustDiffusionRatePerSecond(
    const planetColumns::PlanetColumns& columns, const planetColumns::CompactColumnGridGeometry& compactGeometry,
    core::WorkQueue* workQueue = nullptr, double elapsedSeconds = chronology::planetGenerationEnd.epochSeconds);

// Standalone parallel bitwise-deterministic (1T == NT) Bird (1991) lower-crustal Poiseuille spreading solver.
void computeLowerCrustalSpreadingEdgeTransfers(const planetColumns::PlanetColumns& columns, double substepDuration,
                                               LowerCrustalSpreadingWorkspace& workspace,
                                               core::WorkQueue* workQueue = nullptr,
                                               double elapsedSeconds = chronology::planetGenerationEnd.epochSeconds);

// Compatibility helper for unit tests verifying isolated lower-crustal spreading fluxes, keel transport, and
// conservation.
void accumulateLowerCrustalSpreadingFluxes(
    const planetColumns::PlanetColumns& columns, double substepDuration, std::vector<double>& edgeRawSpreadMass,
    std::vector<double>& cellOutgoingSpreadMass, std::vector<double>& cellIncomingSpreadMass,
    std::span<double> felsicDelta, std::span<double> mantleDelta, std::span<double> crustEnergyDelta,
    std::span<double> mantleEnergyDelta, std::span<double> cratonicKeelVolumeDelta = {},
    std::span<double> coarseSiliciclasticDelta = {}, std::span<double> fineSiliciclasticDelta = {},
    std::span<double> crustCarbonateDelta = {}, double elapsedSeconds = chronology::planetGenerationEnd.epochSeconds);

} // namespace derivean::simulation::columnTectonics
