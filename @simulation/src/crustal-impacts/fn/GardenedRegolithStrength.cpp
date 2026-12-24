#include "crustal-impacts/fn/EvaluateImpactGardenedRegolith.hpp"
#include "crustal-impacts/fn/GardenedRegolithInternal.hpp"

#include "crustal-impacts/fn/EvaluateFreshCraterShape.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>

namespace derivean::simulation::crustalImpacts::detail {

// Evaluates surviving impact-gardened regolith fluence for a single Voronoi vertex across monotonic
// CellImpactHistoryTrack knots accounting for per-band atmospheric entry screening (Band 4: 40-130 m smallest craters),
// burial attenuation (15.0 m unflooded, 0.08 m submerged beneath a flooded crater floor), and cumulative degradation
// optical depth (aeolian abrasion scaling as R_band^-2, tectonic strain, and resurfacing).
double computeVertexGardenedRegolithStrengthForBurialScale(const ImpactCraterCatalog& catalog, std::uint32_t cellIndex,
                                                           double burialAttenuationDepthMeters) noexcept {
    if (cellIndex >= catalog.cellImpactFluencePerSquareKilometer.size() || !(burialAttenuationDepthMeters > 0.0)) {
        return 0.0;
    }
    constexpr std::uint32_t fineMesoscaleBandIndex = mesoscaleBandCount - 1U;
    const bool useSynchronizedFineBand = hasCellSynchronizedMesoscaleBandData(catalog, cellIndex);
    const double cellFluence =
        useSynchronizedFineBand
            ? readCellMesoscaleBandFluence(catalog, cellIndex, fineMesoscaleBandIndex)
            : std::max(0.0, static_cast<double>(catalog.cellImpactFluencePerSquareKilometer[cellIndex]));
    if (!(cellFluence > 0.0)) {
        return 0.0;
    }

    const CellImpactHistoryTrack* activeTrack = nullptr;
    if (useSynchronizedFineBand && cellIndex < catalog.cellMesoscaleBandHistoryTracks.size()) {
        activeTrack = &catalog.cellMesoscaleBandHistoryTracks[cellIndex][fineMesoscaleBandIndex];
    } else if (cellIndex < catalog.cellImpactHistoryTracks.size()) {
        activeTrack = &catalog.cellImpactHistoryTracks[cellIndex];
    }

    double survivingFluence = 0.0;
    if (activeTrack != nullptr && activeTrack->knotCount >= 2U) {
        const auto& track = *activeTrack;
        const double finalBurial =
            std::max(0.0, static_cast<double>(track.knots[track.knotCount - 1U].cumulativeBurialDepthMeters));
        const double finalOpticalDepth =
            std::max(0.0, static_cast<double>(track.knots[track.knotCount - 1U].cumulativeDegradationOpticalDepth));
        const double initialFluence = std::max(0.0, static_cast<double>(track.knots[0U].fluencePerSquareKilometer));
        if (initialFluence > 0.0) {
            // Consistent with evaluateCellImpactHistoryTrackAtArrival (MaterialCoordinateMapping.hpp) and the
            // knotCount <= 1 fallback: arrival fluence strictly preceding knots[0] accumulated full burial & erosion.
            const double initialAttenuation =
                std::min(finalBurial / burialAttenuationDepthMeters + finalOpticalDepth, 40.0);
            survivingFluence += initialFluence * std::exp(-initialAttenuation);
        }
        for (std::uint8_t knotIndex = 0U; knotIndex + 1U < track.knotCount; ++knotIndex) {
            const double leftFluence =
                std::max(0.0, static_cast<double>(track.knots[knotIndex].fluencePerSquareKilometer));
            const double rightFluence =
                std::max(leftFluence, static_cast<double>(track.knots[knotIndex + 1U].fluencePerSquareKilometer));
            const double segmentFluenceWidth = rightFluence - leftFluence;
            if (!(segmentFluenceWidth > 0.0)) {
                continue;
            }
            const double leftBurial =
                std::max(0.0, static_cast<double>(track.knots[knotIndex].cumulativeBurialDepthMeters));
            const double rightBurial =
                std::max(leftBurial, static_cast<double>(track.knots[knotIndex + 1U].cumulativeBurialDepthMeters));
            const double leftOpticalDepth =
                std::max(0.0, static_cast<double>(track.knots[knotIndex].cumulativeDegradationOpticalDepth));
            const double rightOpticalDepth = std::max(
                leftOpticalDepth, static_cast<double>(track.knots[knotIndex + 1U].cumulativeDegradationOpticalDepth));
            const double rightTotalAttenuation =
                std::max(0.0, finalBurial - rightBurial) / burialAttenuationDepthMeters +
                std::max(0.0, finalOpticalDepth - rightOpticalDepth);
            if (rightTotalAttenuation >= 40.0) {
                continue;
            }
            const double totalAttenuationSpan =
                (rightBurial - leftBurial) / burialAttenuationDepthMeters + (rightOpticalDepth - leftOpticalDepth);
            const double averageFactor =
                totalAttenuationSpan > 1.0e-6
                    ? (-std::expm1(-std::min(totalAttenuationSpan, 40.0)) / totalAttenuationSpan)
                    : (1.0 - 0.5 * totalAttenuationSpan + (totalAttenuationSpan * totalAttenuationSpan) / 6.0);
            survivingFluence += segmentFluenceWidth * std::exp(-rightTotalAttenuation) * averageFactor;
        }
    } else {
        double scalarBurialMeters =
            cellIndex < catalog.cellImpactBurialDepthMeters.size()
                ? std::max(0.0, static_cast<double>(catalog.cellImpactBurialDepthMeters[cellIndex]))
                : 0.0;
        double degradationSurvival =
            cellIndex < catalog.cellImpactDegradation.size()
                ? std::clamp(1.0 - static_cast<double>(catalog.cellImpactDegradation[cellIndex]), 0.0, 1.0)
                : 1.0;
        if (activeTrack != nullptr && activeTrack->knotCount == 1U) {
            scalarBurialMeters =
                std::max(scalarBurialMeters,
                         std::max(0.0, static_cast<double>(activeTrack->knots[0U].cumulativeBurialDepthMeters)));
            const double knotOpticalDepth =
                std::max(0.0, static_cast<double>(activeTrack->knots[0U].cumulativeDegradationOpticalDepth));
            degradationSurvival = std::exp(-std::min(knotOpticalDepth, 40.0));
        }
        const double burialExposure = scalarBurialMeters > 0.0
                                          ? std::exp(-std::min(scalarBurialMeters / burialAttenuationDepthMeters, 40.0))
                                          : 1.0;
        survivingFluence = cellFluence * burialExposure * degradationSurvival;
    }

    if (!(survivingFluence > 0.0)) {
        return 0.0;
    }
    return std::clamp(
        -std::expm1(-std::min(survivingFluence / gardenedRegolithSaturationFluencePerSquareKilometer, 32.0)), 0.0, 1.0);
}

// Computes bounded [0, 1] gardened-regolith strength at a single Voronoi vertex BEFORE barycentric interpolation so
// high-fluence crust cannot bleed 100%-saturated regolith across boundary triangles into unbombarded/molten cells.
double computeVertexGardenedRegolithStrength(const ImpactCraterCatalog& catalog, std::uint32_t cellIndex) noexcept {
    return computeVertexGardenedRegolithStrengthForBurialScale(catalog, cellIndex,
                                                               gardenedRegolithBurialAttenuationDepthMeters);
}

// Computes the fraction of surviving gardened regolith formed strictly AFTER a surface flood of floodBurialDepthMeters.
// Smoothly gates by whether corner cellIndex actually recorded the flood burial so unburied Delaunay neighbor corners
// route into pre-flood topography inside a locally flooded crater bowl instead of leaking dips through the flood
// surface.
double computeVertexPostFloodGardenedRegolithStrength(const ImpactCraterCatalog& catalog, std::uint32_t cellIndex,
                                                      double floodBurialDepthMeters) noexcept {
    if (!(floodBurialDepthMeters > 0.0)) {
        return computeVertexGardenedRegolithStrength(catalog, cellIndex);
    }
    constexpr std::uint32_t fineMesoscaleBandIndex = mesoscaleBandCount - 1U;
    double cornerFinalBurialMeters = 0.0;
    if (hasCellSynchronizedMesoscaleBandData(catalog, cellIndex) &&
        cellIndex < catalog.cellMesoscaleBandHistoryTracks.size() &&
        catalog.cellMesoscaleBandHistoryTracks[cellIndex][fineMesoscaleBandIndex].knotCount > 0U) {
        const auto& track = catalog.cellMesoscaleBandHistoryTracks[cellIndex][fineMesoscaleBandIndex];
        cornerFinalBurialMeters =
            std::max(0.0, static_cast<double>(track.knots[track.knotCount - 1U].cumulativeBurialDepthMeters));
    } else if (cellIndex < catalog.cellImpactHistoryTracks.size() &&
               catalog.cellImpactHistoryTracks[cellIndex].knotCount > 0U) {
        const auto& track = catalog.cellImpactHistoryTracks[cellIndex];
        cornerFinalBurialMeters =
            std::max(0.0, static_cast<double>(track.knots[track.knotCount - 1U].cumulativeBurialDepthMeters));
    } else if (cellIndex < catalog.cellImpactBurialDepthMeters.size()) {
        cornerFinalBurialMeters = std::max(0.0, static_cast<double>(catalog.cellImpactBurialDepthMeters[cellIndex]));
    }
    const double burialParticipation =
        evaluateQuinticSmoothstep(0.05, 0.50, cornerFinalBurialMeters / floodBurialDepthMeters);
    if (!(burialParticipation > 0.0)) {
        return 0.0;
    }
    const double postFloodBlanketingDepthMeters = std::clamp(0.05 * floodBurialDepthMeters, 1.0e-4, 0.08);
    return burialParticipation *
           computeVertexGardenedRegolithStrengthForBurialScale(catalog, cellIndex, postFloodBlanketingDepthMeters);
}

} // namespace derivean::simulation::crustalImpacts::detail
