#pragma once

#include "column-tectonics/constant/ColumnTectonicsConstants.hpp"
#include "column-tectonics/schema/ColumnLowerCrustSpreadingProperties.hpp"
#include "column-tectonics/schema/LowerCrustalSpreadingWorkspace.hpp"
#include "planet-chronology/constant/PlanetGenerationTime.hpp"
#include "planet-columns/fn/CompactColumnGridGeometry.hpp"
#include "planet-columns/schema/PlanetColumns.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <cstdint>
#include <span>
#include <vector>

namespace derivean::simulation::columnTectonics {

// Evaluates Moho temperature (exact 1D Dirichlet radiogenic boundary condition), brittle support, and separate
// atmosphere-gated subaerial denudation vs. Bird (1991) Arrhenian Poiseuille lower-crustal collapse properties for one
// continental column. Separating the two channels guarantees exact 0.0 denudation in vacuum and C^infinity continuity
// as surface pressure P -> 0+.
[[nodiscard]] ColumnLowerCrustSpreadingProperties computeColumnLowerCrustSpreadingProperties(
    const planetColumns::PlanetColumns& columns, std::uint32_t columnIndex, double gravity,
    double felsicBuoyancyDensity, double felsicFactor,
    double elapsedSeconds = chronology::planetGenerationEnd.epochSeconds,
    double planetaryHydrationFraction = -1.0) noexcept;

// Evaluates a C^1-continuous continental enclosure weight in [0, 1] for intermontane/foreland pockets: smoothly 1.0
// when <= 1 neighbor is non-continental (enclosed suture pocket) and smoothly 0.0 when >= 1.8 neighbors are open
// (open passive margins and 2-open-side coastal fjords), with smooth neighbor continental ramping across [6, 12] km.
[[nodiscard]] double computeColumnContinentalEnclosureWeight(
    const planetColumns::PlanetColumns& columns, const planetColumns::CompactColumnGridGeometry& compactGeometry,
    std::uint32_t columnIndex) noexcept;

// Evaluates raw signed spreading mass transfer (+ = first -> second) across one edge, driving subaerial denudation
// and Bird (1991) ductile lower-crustal collapse strictly with their own physical excess thicknesses for C^infinity
// continuity as surface pressure P -> 0+.
[[nodiscard]] double evaluateEdgeRawLowerCrustSpreadingMassKilograms(
    const planetColumns::PlanetColumns& columns, const planetColumns::CompactEdgeMetrics& edgeMetrics,
    std::span<const double> cellDenudationExcessMeters,
    std::span<const double> cellDenudationDiffusivitySquareMetersPerSecond,
    std::span<const double> cellLowerCrustExcessMeters,
    std::span<const double> cellLowerCrustDiffusivitySquareMetersPerSecond, double substepDuration,
    std::span<const double> cellTrappedBasinEnclosureWeight = {},
    const planetColumns::CompactColumnGridGeometry* compactGeometryForLazyEnclosure = nullptr) noexcept;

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
