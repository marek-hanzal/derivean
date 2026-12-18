#pragma once

#include <array>
#include <cstdint>
#include <vector>

namespace derivean::simulation::crustalSurface {

inline constexpr std::uint32_t provenanceLowerCrustReservoirIndex = 0U;
inline constexpr std::uint32_t provenanceUpperCrustReservoirIndex = 1U;
inline constexpr std::uint32_t provenanceSurfaceCapReservoirIndex = 2U;
inline constexpr std::uint32_t provenanceMobileSurfaceFluidReservoirIndex = 3U;
inline constexpr std::uint32_t provenanceSolidLayerReservoirCount = 3U;
inline constexpr std::uint32_t provenanceReservoirCount = 4U;

// Maps a crustal stratigraphy layer index (lowerCrust=1, upperCrust=2, surfaceCap=3) to its
// disjoint provenance reservoir index (0, 1, 2). Returns provenanceReservoirCount for basement or invalid layers.
[[nodiscard]] inline constexpr std::uint32_t provenanceReservoirIndexForStratigraphyLayer(
    std::uint32_t stratigraphyLayerIndex) noexcept {
    if (stratigraphyLayerIndex >= 1U && stratigraphyLayerIndex <= 3U) {
        return stratigraphyLayerIndex - 1U;
    }
    return provenanceReservoirCount;
}

// Per-reservoir continuous-matter provenance storage for one physically disjoint crustal reservoir
// (lowerCrust, upperCrust, surfaceCap, or pending mobileSurfaceFluid).
struct CrustalProvenanceReservoirState {
    // Per-cell extensive reservoir mass [kg] and centered first/second formation time moments.
    std::vector<double> extractionMassKilograms;
    std::vector<double> extractionFirstTimeMomentKilogramSeconds;
    std::vector<double> extractionSecondTimeMomentKilogramSecondsSquared;
    std::vector<double> crystallizationFirstTimeMomentKilogramSeconds;
    std::vector<double> crystallizationSecondTimeMomentKilogramSecondsSquared;
    // Per-cell exposure timestamp [s] for material hosted in this reservoir.
    std::vector<double> lastExposureTimeSeconds;
    // Dynamic forward cohort tracking: contiguous SoA layout [cohortIndex * cellCount + cellIndex].
    std::vector<double> cohortMassesKilograms;

    bool operator==(const CrustalProvenanceReservoirState&) const = default;
};

// First-class continuous-matter provenance state embedded in CrustalSurfaceState.
// Tracks exact extensive mass, centered time moments (relative to referenceEpochSeconds), and passive forward cohorts
// separately per physical crustal reservoir (lowerCrust, upperCrust, surfaceCap, mobileSurfaceFluid) so tags never
// jump between physically separate layers:
//   meanTime = referenceEpochSeconds + firstTimeMoment / extractionMass
//   variance = max(0, secondTimeMoment / extractionMass - (firstTimeMoment / extractionMass)^2)
// Zero feedback onto physical evolution.
struct CrustalProvenanceState {
    std::uint32_t cellCount = 0U;
    double referenceEpochSeconds = 0.0;
    double currentElapsedSeconds = 0.0;

    // Authoritative per-reservoir provenance state:
    // [0] lowerCrust, [1] upperCrust, [2] surfaceCap, [3] mobileSurfaceFluid.
    std::array<CrustalProvenanceReservoirState, provenanceReservoirCount> reservoirs{};

    // Synchronized column-total extensive solid crustal mass [kg] across reservoirs [0..2].
    std::vector<double> extractionMassKilograms;
    // Synchronized surface exposure timestamp [s] of the actual topmost exposed solid crustal layer per cell.
    std::vector<double> lastExposureTimeSeconds;
    // Cumulative provenance mass [kg] truncated by donor-balance clamping (must stay 0.0 under exact parity).
    double truncatedTransferMassKilograms = 0.0;

    // Dynamic forward cohort count and per-cohort cumulative mass ledgers [kg] (each length == cohortCount).
    std::uint32_t cohortCount = 0U;
    // True crustal exits (sum_reservoirs(inCrust) + subducted + delaminated + ablated == initialCohortMass):
    std::vector<double> subductedToMantleMassKilograms;
    std::vector<double> delaminatedToMantleMassKilograms;
    std::vector<double> ablatedMassKilograms;
    // Cumulative in-crust petrologic conversion diagnostic (buoyant crust converted to dense eclogite/restite).
    // Strictly 0.0 at cohort birth and increments only upon actual petrologic conversion; never counted as an exit.
    std::vector<double> petrologyConvertedNonBuoyantMassKilograms;

    bool operator==(const CrustalProvenanceState&) const = default;
};

} // namespace derivean::simulation::crustalSurface
