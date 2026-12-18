#pragma once

#include "crustal-surface/fn/CrustalStratigraphyHelpers.hpp"
#include "crustal-surface/schema/CrustalProvenanceState.hpp"
#include "crustal-surface/schema/CrustalSurfaceState.hpp"
#include "voronoi-sphere/schema/VoronoiSphereGrid.hpp"

#include <array>
#include <cstddef>
#include <cstdint>
#include <span>
#include <vector>

namespace derivean::core {
class WorkQueue;
} // namespace derivean::core

namespace derivean::simulation::history {
class ScratchArena;
} // namespace derivean::simulation::history

namespace derivean::simulation::crustalSurface {

inline constexpr std::size_t maximumProvenanceArcTargets = 32U;
// Minimum fractional mass share of a reservoir required for incoming or newly injected material to overwrite
// that reservoir's surface exposure timestamp (prevents trace 1e-8 kg admixture from resetting surface age).
inline constexpr double significantSurfaceExposureMassFraction = 1.0e-3;

struct ProvenanceIncomingCellFlux {
    std::uint32_t donorCellIndex = 0U;
    double massKilograms = 0.0;
};

struct ProvenanceSubductionArcTransfer {
    std::uint32_t sourceCellIndex = 0U;
    double sourceLowerMassKilograms = 0.0;
    double sourceSurfaceCapMassKilograms = 0.0;
    double recycledToMantleMassKilograms = 0.0;
    std::uint8_t arcTargetCount = 0U;
    std::array<std::uint32_t, maximumProvenanceArcTargets> arcTargetCells{};
    std::array<double, maximumProvenanceArcTargets> arcTargetLowerMassesKilograms{};
    std::array<double, maximumProvenanceArcTargets> arcTargetUpperMassesKilograms{};
};

struct ProvenanceCellPetrologyEvent {
    std::uint32_t cellIndex = 0U;
    double upperAblatedMassKilograms = 0.0;
    double upperConvertedNonBuoyantMassKilograms = 0.0;
    double lowerDelaminatedMassKilograms = 0.0;
    double lowerAblatedMassKilograms = 0.0;
    double lowerConvertedNonBuoyantMassKilograms = 0.0;
    double anatecticLowerToUpperMassKilograms = 0.0;
};

// Portable extensive provenance parcel for conservative multi-cell redistribution (crater excavation -> rim ejecta,
// impact melt sheet emplacement, and pending mobile surface-fluid carry-over).
struct ProvenanceMassParcel {
    double massKilograms = 0.0;
    double extractionFirstTimeMomentKilogramSeconds = 0.0;
    double extractionSecondTimeMomentKilogramSecondsSquared = 0.0;
    double crystallizationFirstTimeMomentKilogramSeconds = 0.0;
    double crystallizationSecondTimeMomentKilogramSecondsSquared = 0.0;
    double exposureWeightedTimeSumKilogramSeconds = 0.0;
    std::vector<double> cohortMassesKilograms{};
};

[[nodiscard]] bool isCrustalProvenanceActive(const CrustalProvenanceState& provenance,
                                             std::uint32_t expectedCellCount) noexcept;

[[nodiscard]] CrustalProvenanceState initializeCrustalProvenanceState(
    const world::voronoiSphere::VoronoiSphereGrid& surfaceGrid, const SpeciesPropertyLookup& lookup,
    const CrustalSurfaceState& state, double initialElapsedSeconds = 0.0);

// Synchronizes a cell's column-total extractionMassKilograms and topmost exposed layer's lastExposureTimeSeconds.
void synchronizeProvenanceCellSummary(CrustalProvenanceState& provenanceInOut, std::uint32_t cellIndex) noexcept;

// Whole-column cohort registration distributing each cell's mass proportionally across active solid reservoirs [0..2].
[[nodiscard]] std::uint32_t registerProvenanceCohort(CrustalProvenanceState& provenanceInOut,
                                                     std::span<const double> initialCellCohortMassesKilograms);

// Layer-isolated cohort registration tagging strictly one physical crustal reservoir (lowerCrust/upperCrust/
// surfaceCap/mobileSurfaceFluid).
[[nodiscard]] std::uint32_t registerProvenanceCohortForReservoir(
    CrustalProvenanceState& provenanceInOut, std::uint32_t reservoirIndex,
    std::span<const double> initialCellCohortMassesKilograms);

// Explicit per-reservoir cohort registration assigning distinct cell masses across all physical reservoirs at once.
[[nodiscard]] std::uint32_t registerProvenanceCohortByReservoirs(
    CrustalProvenanceState& provenanceInOut,
    const std::array<std::span<const double>, provenanceReservoirCount>& perReservoirCellCohortMassesKilograms);

// Exact stable reference-epoch shift across all reservoirs: S1' = S1 - d * M, S2' = S2 - 2 * d * S1 + d^2 * M.
void shiftCrustalProvenanceReferenceEpoch(CrustalProvenanceState& provenanceInOut, double newReferenceEpochSeconds,
                                          core::WorkQueue* workQueue = nullptr) noexcept;

void injectMantleExtractionProvenance(CrustalProvenanceState& provenanceInOut, std::uint32_t reservoirIndex,
                                      std::uint32_t cellIndex, double addedMassKilograms, double eventTimeSeconds,
                                      bool updateExposureTime = true) noexcept;

// Conservatively scales one reservoir in a single cell (e.g. basal lower-crust return to mantle) and credits the
// removed cohort mass to ablated (or delaminated) crustal exit ledgers.
void scaleProvenanceReservoirCellAndCreditExit(CrustalProvenanceState& provenanceInOut, std::uint32_t reservoirIndex,
                                               std::uint32_t cellIndex, double retentionFraction,
                                               bool creditToAblatedExit = true) noexcept;

// Conservatively compacts surfaceCap provenance in one cell into lowerCrust and upperCrust in one atomic pass
// without zeroing ages or cohorts (thread-safe per cellIndex).
void splitProvenanceSurfaceCapCompactionInCell(CrustalProvenanceState& provenanceInOut, std::uint32_t cellIndex,
                                               double toLowerFraction, double toUpperFraction) noexcept;

// Withdraws a fraction in [0, 1] of one reservoir cell into an accumulator parcel (conserving moments & cohorts).
void withdrawProvenanceFractionIntoParcel(CrustalProvenanceState& provenanceInOut, std::uint32_t reservoirIndex,
                                          std::uint32_t cellIndex, double withdrawFraction,
                                          ProvenanceMassParcel& parcelInOut);

// Deposits shareFraction of a parcel into a target reservoir cell, optionally resetting crystallization time.
void depositProvenanceParcelIntoReservoir(CrustalProvenanceState& provenanceInOut, std::uint32_t reservoirIndex,
                                          std::uint32_t cellIndex, const ProvenanceMassParcel& parcel,
                                          double shareFraction, bool resetCrystallizationTime = false,
                                          double eventTimeSeconds = 0.0, bool updateExposureTime = false) noexcept;

// Resets crystallization time of meltedFraction of a reservoir cell in place (e.g., impact melt sheet on surfaceCap).
void resetReservoirCrystallizationTimeFractionInCell(CrustalProvenanceState& provenanceInOut,
                                                     std::uint32_t reservoirIndex, std::uint32_t cellIndex,
                                                     double meltedFraction, double eventTimeSeconds,
                                                     bool updateExposureTime = true) noexcept;

// Credits all cohort mass held in an unredeposited parcel to ablatedMassKilograms so cohort accounting stays closed.
void creditProvenanceParcelToAblatedExit(CrustalProvenanceState& provenanceInOut,
                                         const ProvenanceMassParcel& parcel) noexcept;

// Conservative per-reservoir flux transport q_ij * Z_i / M_i using approved horizontal advection or channel-flow fluxes
// backed by a reusable ScratchArena donor snapshot (zero per-substep heap churn, zero cross-layer tag jumping).
void transportProvenanceReservoirAlongApprovedFluxes(
    CrustalProvenanceState& provenanceInOut, std::uint32_t reservoirIndex,
    std::span<const double> donorRequestedOutflowMassesKilograms, std::span<const std::uint8_t> incomingFluxCounts,
    std::span<const ProvenanceIncomingCellFlux> incomingFluxes, std::size_t maximumIncomingPerCell,
    core::WorkQueue* workQueue = nullptr, history::ScratchArena* scratchArena = nullptr);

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

[[nodiscard]] double computeReservoirCellCohortMassKilograms(const CrustalProvenanceState& provenance,
                                                             std::uint32_t reservoirIndex, std::uint32_t cohortIndex,
                                                             std::uint32_t cellIndex) noexcept;

[[nodiscard]] double computeCellTotalCohortMassKilograms(const CrustalProvenanceState& provenance,
                                                         std::uint32_t cohortIndex, std::uint32_t cellIndex) noexcept;

[[nodiscard]] double computeCohortTotalAccountedMassKilograms(const CrustalProvenanceState& provenance,
                                                              std::uint32_t cohortIndex) noexcept;

} // namespace derivean::simulation::crustalSurface
