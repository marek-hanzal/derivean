#pragma once

#include "crustal-surface/fn/CrustalStratigraphyHelpers.hpp"
#include "crustal-surface/schema/CrustalProvenanceState.hpp"
#include "crustal-surface/schema/CrustalSurfaceState.hpp"
#include "voronoi-sphere/schema/VoronoiSphereGrid.hpp"

#include <array>
#include <cstddef>
#include <cstdint>
#include <span>

namespace derivean::core {
class WorkQueue;
} // namespace derivean::core

namespace derivean::simulation::crustalSurface {

inline constexpr std::size_t maximumProvenanceArcTargets = 32U;

struct ProvenanceIncomingCellFlux {
    std::uint32_t donorCellIndex = 0U;
    double massKilograms = 0.0;
};

struct ProvenanceSubductionArcTransfer {
    std::uint32_t sourceCellIndex = 0U;
    double recycledToMantleMassKilograms = 0.0;
    std::uint8_t arcTargetCount = 0U;
    std::array<std::uint32_t, maximumProvenanceArcTargets> arcTargetCells{};
    std::array<double, maximumProvenanceArcTargets> arcTargetMassesKilograms{};
};

struct ProvenanceCellPetrologyEvent {
    std::uint32_t cellIndex = 0U;
    double delaminatedMassKilograms = 0.0;
    double ablatedMassKilograms = 0.0;
    double anatecticMeltMassKilograms = 0.0;
    double convertedNonBuoyantMassKilograms = 0.0;
};

[[nodiscard]] bool isCrustalProvenanceActive(const CrustalProvenanceState& provenance,
                                             std::uint32_t expectedCellCount) noexcept;

[[nodiscard]] CrustalProvenanceState initializeCrustalProvenanceState(
    const world::voronoiSphere::VoronoiSphereGrid& surfaceGrid, const SpeciesPropertyLookup& lookup,
    const CrustalSurfaceState& state, double initialElapsedSeconds = 0.0);

[[nodiscard]] std::uint32_t registerProvenanceCohort(CrustalProvenanceState& provenanceInOut,
                                                     std::span<const double> initialCellCohortMassesKilograms);

// Exact stable reference-epoch shift: S1' = S1 - d * M, S2' = S2 - 2 * d * S1 + d^2 * M.
void shiftCrustalProvenanceReferenceEpoch(CrustalProvenanceState& provenanceInOut, double newReferenceEpochSeconds,
                                          core::WorkQueue* workQueue = nullptr) noexcept;

void injectMantleExtractionProvenance(CrustalProvenanceState& provenanceInOut, std::uint32_t cellIndex,
                                      double addedMassKilograms, double eventTimeSeconds,
                                      bool updateExposureTime = true) noexcept;

// Conservative flux transport q_ij * Z_i / M_i using approved horizontal advection or channel-flow fluxes.
void transportProvenanceAlongApprovedFluxes(CrustalProvenanceState& provenanceInOut,
                                            std::span<const double> donorRequestedOutflowMassesKilograms,
                                            std::span<const std::uint8_t> incomingFluxCounts,
                                            std::span<const ProvenanceIncomingCellFlux> incomingFluxes,
                                            std::size_t maximumIncomingPerCell, core::WorkQueue* workQueue = nullptr);

void applyProvenanceSubductionAndArcTransfers(CrustalProvenanceState& provenanceInOut,
                                              std::span<const ProvenanceSubductionArcTransfer> transfers,
                                              double eventTimeSeconds);

void applyProvenancePetrologyEvents(CrustalProvenanceState& provenanceInOut,
                                    std::span<const ProvenanceCellPetrologyEvent> events, double eventTimeSeconds);

[[nodiscard]] double computeCellMeanExtractionAgeSeconds(const CrustalProvenanceState& provenance,
                                                         std::uint32_t cellIndex) noexcept;

[[nodiscard]] double computeCellExtractionAgeVarianceSecondsSquared(const CrustalProvenanceState& provenance,
                                                                    std::uint32_t cellIndex) noexcept;

[[nodiscard]] double computeCellMeanCrystallizationAgeSeconds(const CrustalProvenanceState& provenance,
                                                              std::uint32_t cellIndex) noexcept;

[[nodiscard]] double computeCohortTotalAccountedMassKilograms(const CrustalProvenanceState& provenance,
                                                              std::uint32_t cohortIndex) noexcept;

} // namespace derivean::simulation::crustalSurface
