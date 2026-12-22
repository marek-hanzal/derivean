#include "crustal-impacts/fn/MaterialCoordinateMapping.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>

namespace derivean::simulation::crustalImpacts {
namespace {

[[nodiscard]] double convertOpticalDepthToDegradationFraction(double postArrivalOpticalDepth) noexcept {
    if (!(postArrivalOpticalDepth > 0.0)) {
        return 0.0;
    }
    if (postArrivalOpticalDepth >= 40.0) {
        return 1.0;
    }
    return std::clamp(-std::expm1(-postArrivalOpticalDepth), 0.0, 1.0);
}

} // namespace

std::uint32_t readCellSurfaceGenerationId(const ImpactCraterCatalog& catalog, std::uint32_t cellIndex) noexcept {
    return cellIndex < catalog.cellSurfaceGenerationId.size() ? catalog.cellSurfaceGenerationId[cellIndex] : 0U;
}

// Returns true when per-band mesoscale fluence and history arrays are present and synchronized with the cell's scalar
// cellImpactFluencePerSquareKilometer (detects external manual scalar overrides in tests so fallback stays exact).
bool hasCellSynchronizedMesoscaleBandData(const ImpactCraterCatalog& catalog, std::uint32_t cellIndex) noexcept {
    return cellIndex < catalog.cellImpactFluencePerSquareKilometer.size() &&
           cellIndex < catalog.cellMesoscaleBandFluencePerSquareKilometer.size() &&
           cellIndex < catalog.cellMesoscaleBandReferenceFluencePerSquareKilometer.size() &&
           catalog.cellImpactFluencePerSquareKilometer[cellIndex] ==
               catalog.cellMesoscaleBandReferenceFluencePerSquareKilometer[cellIndex];
}

// Reads the authoritative transmitted fluence [N(>=1 km)/km^2 equivalent] for a single mesoscale diameter band
// (falling back cleanly to scalar cellImpactFluencePerSquareKilometer on legacy or manually overridden catalogs).
double readCellMesoscaleBandFluence(const ImpactCraterCatalog& catalog, std::uint32_t cellIndex,
                                    std::uint32_t bandIndex) noexcept {
    if (bandIndex < mesoscaleBandCount && hasCellSynchronizedMesoscaleBandData(catalog, cellIndex)) {
        return std::max(static_cast<double>(catalog.cellMesoscaleBandFluencePerSquareKilometer[cellIndex][bandIndex]),
                        0.0);
    }
    return cellIndex < catalog.cellImpactFluencePerSquareKilometer.size()
               ? std::max(static_cast<double>(catalog.cellImpactFluencePerSquareKilometer[cellIndex]), 0.0)
               : 0.0;
}

// Returns the maximum active fluence across the scalar reference channel and all 5 mesoscale bands at cellIndex.
double readCellMaximumActiveFluence(const ImpactCraterCatalog& catalog, std::uint32_t cellIndex) noexcept {
    double maximumFluence =
        cellIndex < catalog.cellImpactFluencePerSquareKilometer.size()
            ? std::max(static_cast<double>(catalog.cellImpactFluencePerSquareKilometer[cellIndex]), 0.0)
            : 0.0;
    if (hasCellSynchronizedMesoscaleBandData(catalog, cellIndex)) {
        for (std::uint32_t bandIndex = 0U; bandIndex < mesoscaleBandCount; ++bandIndex) {
            maximumFluence = std::max(
                maximumFluence,
                std::max(static_cast<double>(catalog.cellMesoscaleBandFluencePerSquareKilometer[cellIndex][bandIndex]),
                         0.0));
        }
    }
    return maximumFluence;
}

// Continuous monotonic burial ramp B_now - B(F_arrival) from the cell's arrival-fluence cohort history (falls back to
// legacy scalar floor/ceiling only when a caller manually constructs a catalog without cohort tracks).
double evaluateBurialFillForArrivalFluence(const ImpactCraterCatalog& catalog, std::uint32_t cellIndex,
                                           double arrivalFluence) noexcept {
    if (cellIndex < catalog.cellImpactHistoryTracks.size() &&
        catalog.cellImpactHistoryTracks[cellIndex].knotCount >= 1U) {
        double postArrivalBurialMeters = 0.0;
        double postArrivalOpticalDepth = 0.0;
        evaluateCellImpactHistoryTrackAtArrival(catalog.cellImpactHistoryTracks[cellIndex], arrivalFluence,
                                                postArrivalBurialMeters, postArrivalOpticalDepth);
        return postArrivalBurialMeters;
    }
    if (cellIndex >= catalog.cellImpactBurialDepthMeters.size()) {
        return 0.0;
    }
    const double burialDepthMeters = static_cast<double>(catalog.cellImpactBurialDepthMeters[cellIndex]);
    if (!(burialDepthMeters > 0.0)) {
        return 0.0;
    }
    const double ceilingFluence = cellIndex < catalog.cellImpactBurialFluenceCeiling.size()
                                      ? static_cast<double>(catalog.cellImpactBurialFluenceCeiling[cellIndex])
                                      : 0.0;
    const double floorFluence = cellIndex < catalog.cellImpactBurialFluenceFloor.size()
                                    ? static_cast<double>(catalog.cellImpactBurialFluenceFloor[cellIndex])
                                    : 0.0;
    if (arrivalFluence <= floorFluence) {
        return std::min(burialDepthMeters, maximumCumulativeBurialDepthMeters);
    }
    if (arrivalFluence >= ceilingFluence || !(ceilingFluence > floorFluence)) {
        return 0.0;
    }
    const double fraction = (ceilingFluence - arrivalFluence) / (ceilingFluence - floorFluence);
    return std::min(burialDepthMeters * std::clamp(fraction, 0.0, 1.0), maximumCumulativeBurialDepthMeters);
}

// Cohort post-arrival degradation fraction D(F_arrival) = 1 - exp(-Lambda_post(F_arrival)) in [0, 1]: newly arriving
// craters retain full fresh depth even when older crust on the same cell has saturated to D = 1.0 (K1).
double evaluateDegradationForArrivalFluence(const ImpactCraterCatalog& catalog, std::uint32_t cellIndex,
                                            double arrivalFluence) noexcept {
    if (cellIndex < catalog.cellImpactHistoryTracks.size() &&
        catalog.cellImpactHistoryTracks[cellIndex].knotCount >= 1U) {
        double postArrivalBurialMeters = 0.0;
        double postArrivalOpticalDepth = 0.0;
        evaluateCellImpactHistoryTrackAtArrival(catalog.cellImpactHistoryTracks[cellIndex], arrivalFluence,
                                                postArrivalBurialMeters, postArrivalOpticalDepth);
        return convertOpticalDepthToDegradationFraction(postArrivalOpticalDepth);
    }
    return cellIndex < catalog.cellImpactDegradation.size()
               ? std::clamp(static_cast<double>(catalog.cellImpactDegradation[cellIndex]), 0.0, 1.0)
               : 0.0;
}

// Combined single-lookup cohort burial [m] and degradation fraction D(F_arrival) in [0, 1] (halves knot scans).
void evaluateBurialAndDegradationForArrivalFluence(const ImpactCraterCatalog& catalog, std::uint32_t cellIndex,
                                                   double arrivalFluence, double& burialFillMetersOut,
                                                   double& degradationFractionOut) noexcept {
    if (cellIndex < catalog.cellImpactHistoryTracks.size() &&
        catalog.cellImpactHistoryTracks[cellIndex].knotCount >= 1U) {
        double postArrivalOpticalDepth = 0.0;
        evaluateCellImpactHistoryTrackAtArrival(catalog.cellImpactHistoryTracks[cellIndex], arrivalFluence,
                                                burialFillMetersOut, postArrivalOpticalDepth);
        degradationFractionOut = convertOpticalDepthToDegradationFraction(postArrivalOpticalDepth);
        return;
    }
    burialFillMetersOut = evaluateBurialFillForArrivalFluence(catalog, cellIndex, arrivalFluence);
    degradationFractionOut = evaluateDegradationForArrivalFluence(catalog, cellIndex, arrivalFluence);
}

// Per-band cohort burial [m] and degradation fraction D(F_arrival) in [0, 1] reflecting band-radius-scaled aeolian
// abrasion and viscoelastic relaxation, falling back seamlessly to overall cellImpactHistoryTracks when unsynchronized.
void evaluateBurialAndDegradationForBandArrivalFluence(const ImpactCraterCatalog& catalog, std::uint32_t cellIndex,
                                                       std::uint32_t bandIndex, double arrivalFluence,
                                                       double& burialFillMetersOut,
                                                       double& degradationFractionOut) noexcept {
    if (bandIndex < mesoscaleBandCount && hasCellSynchronizedMesoscaleBandData(catalog, cellIndex) &&
        cellIndex < catalog.cellMesoscaleBandHistoryTracks.size() &&
        catalog.cellMesoscaleBandHistoryTracks[cellIndex][bandIndex].knotCount >= 1U) {
        double postArrivalOpticalDepth = 0.0;
        evaluateCellImpactHistoryTrackAtArrival(catalog.cellMesoscaleBandHistoryTracks[cellIndex][bandIndex],
                                                arrivalFluence, burialFillMetersOut, postArrivalOpticalDepth);
        degradationFractionOut = convertOpticalDepthToDegradationFraction(postArrivalOpticalDepth);
        return;
    }
    evaluateBurialAndDegradationForArrivalFluence(catalog, cellIndex, arrivalFluence, burialFillMetersOut,
                                                  degradationFractionOut);
}

// Smooth C^1 equilibrium impact-gardening retention (Melosh 1989 Ch. 8): fresh craters (elapsedFluence <= 0.5 * F_sat)
// keep 100% fresh depth, aging craters decay smoothly to exact 0.0 at 2.0 * F_sat so fluence-bin retirement is seam-
// and pop-free at any planetary age (K1).
double evaluateMesoscaleImpactGardeningRetention(double elapsedFluenceSinceArrival, double saturationFluence) noexcept {
    if (!(elapsedFluenceSinceArrival > 0.0) || !(saturationFluence > 0.0)) {
        return 0.0;
    }
    const double fadeStartFluence = mesoscaleGardeningFadeStartSaturationMultiple * saturationFluence;
    const double horizonFluence = mesoscaleGardeningHorizonSaturationMultiple * saturationFluence;
    if (elapsedFluenceSinceArrival <= fadeStartFluence) {
        return 1.0;
    }
    if (elapsedFluenceSinceArrival >= horizonFluence) {
        return 0.0;
    }
    const double normalized = (elapsedFluenceSinceArrival - fadeStartFluence) / (horizonFluence - fadeStartFluence);
    return 1.0 - normalized * normalized * (3.0 - 2.0 * normalized);
}

} // namespace derivean::simulation::crustalImpacts
