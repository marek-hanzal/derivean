#include "crustal-impacts/fn/EvaluateImpactGardenedRegolith.hpp"
#include "crustal-impacts/fn/GardenedRegolithInternal.hpp"

#include "crustal-impacts/fn/EvaluateFreshCraterShape.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>

namespace derivean::simulation::crustalImpacts::detail {
namespace {

template <bool includeAtmosphereAndDegradationScreening>
[[nodiscard]] double computeGardenedRegolithStrengthForBurialScaleWithScreening(
    const ImpactCraterCatalog& catalog, std::uint32_t cellIndex, double burialAttenuationDepthMeters) noexcept {
    if (cellIndex >= catalog.cellImpactFluencePerSquareKilometer.size() || !(burialAttenuationDepthMeters > 0.0)) {
        return 0.0;
    }

    double cellFluence = 0.0;
    const CellImpactHistoryTrack* activeTrack = nullptr;
    if constexpr (includeAtmosphereAndDegradationScreening) {
        constexpr std::uint32_t fineMesoscaleBandIndex = mesoscaleBandCount - 1U;
        const bool useSynchronizedFineBand = hasCellSynchronizedMesoscaleBandData(catalog, cellIndex);
        cellFluence = useSynchronizedFineBand
                          ? readCellMesoscaleBandFluence(catalog, cellIndex, fineMesoscaleBandIndex)
                          : std::max(0.0, static_cast<double>(catalog.cellImpactFluencePerSquareKilometer[cellIndex]));
        if (useSynchronizedFineBand && cellIndex < catalog.cellMesoscaleBandHistoryTracks.size()) {
            activeTrack = &catalog.cellMesoscaleBandHistoryTracks[cellIndex][fineMesoscaleBandIndex];
        } else if (cellIndex < catalog.cellImpactHistoryTracks.size()) {
            activeTrack = &catalog.cellImpactHistoryTracks[cellIndex];
        }
    } else {
        cellFluence = static_cast<double>(catalog.cellImpactFluencePerSquareKilometer[cellIndex]);
        if (cellIndex < catalog.cellImpactHistoryTracks.size()) {
            activeTrack = &catalog.cellImpactHistoryTracks[cellIndex];
        }
    }
    if (!(cellFluence > 0.0)) {
        return 0.0;
    }

    double survivingFluence = 0.0;
    if (activeTrack != nullptr && activeTrack->knotCount >= 2U) {
        const auto& track = *activeTrack;
        const double finalBurial =
            std::max(0.0, static_cast<double>(track.knots[track.knotCount - 1U].cumulativeBurialDepthMeters));
        const double finalOpticalDepth =
            includeAtmosphereAndDegradationScreening
                ? std::max(0.0,
                           static_cast<double>(track.knots[track.knotCount - 1U].cumulativeDegradationOpticalDepth))
                : 0.0;
        const double initialFluence = std::max(0.0, static_cast<double>(track.knots[0U].fluencePerSquareKilometer));
        if (initialFluence > 0.0) {
            // Consistent with evaluateCellImpactHistoryTrackAtArrival (MaterialCoordinateMapping.hpp) and the
            // knotCount <= 1 fallback: arrival fluence strictly preceding knots[0] accumulated full burial & erosion.
            double initialAttenuation = 0.0;
            if constexpr (includeAtmosphereAndDegradationScreening) {
                initialAttenuation = std::min(finalBurial / burialAttenuationDepthMeters + finalOpticalDepth, 40.0);
            } else {
                initialAttenuation = std::min(finalBurial / burialAttenuationDepthMeters, 40.0);
            }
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
            double rightTotalAttenuation = 0.0;
            double totalAttenuationSpan = 0.0;
            if constexpr (includeAtmosphereAndDegradationScreening) {
                const double leftOpticalDepth =
                    std::max(0.0, static_cast<double>(track.knots[knotIndex].cumulativeDegradationOpticalDepth));
                const double rightOpticalDepth =
                    std::max(leftOpticalDepth,
                             static_cast<double>(track.knots[knotIndex + 1U].cumulativeDegradationOpticalDepth));
                rightTotalAttenuation = std::max(0.0, finalBurial - rightBurial) / burialAttenuationDepthMeters +
                                        std::max(0.0, finalOpticalDepth - rightOpticalDepth);
                totalAttenuationSpan =
                    (rightBurial - leftBurial) / burialAttenuationDepthMeters + (rightOpticalDepth - leftOpticalDepth);
            } else {
                rightTotalAttenuation = std::max(0.0, finalBurial - rightBurial) / burialAttenuationDepthMeters;
                totalAttenuationSpan = (rightBurial - leftBurial) / burialAttenuationDepthMeters;
            }
            if (rightTotalAttenuation >= 40.0) {
                continue;
            }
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
        if constexpr (includeAtmosphereAndDegradationScreening) {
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
            const double burialExposure =
                scalarBurialMeters > 0.0 ? std::exp(-std::min(scalarBurialMeters / burialAttenuationDepthMeters, 40.0))
                                         : 1.0;
            survivingFluence = cellFluence * burialExposure * degradationSurvival;
        } else {
            const double burialExposure =
                scalarBurialMeters > 0.0 ? std::exp(-std::min(scalarBurialMeters / burialAttenuationDepthMeters, 40.0))
                                         : 1.0;
            survivingFluence = cellFluence * burialExposure;
        }
    }

    if (!(survivingFluence > 0.0)) {
        return 0.0;
    }
    return std::clamp(
        -std::expm1(-std::min(survivingFluence / gardenedRegolithSaturationFluencePerSquareKilometer, 32.0)), 0.0, 1.0);
}

} // namespace

// Evaluates surviving bulk (>= 1 km) impact-gardened regolith fluence for a single Voronoi vertex across monotonic
// CellImpactHistoryTrack knots using a specified burial attenuation depth scale (used by Deep-Time aeolian transport).
double computeVertexGardenedRegolithStrengthForBurialScale(const ImpactCraterCatalog& catalog, std::uint32_t cellIndex,
                                                           double burialAttenuationDepthMeters) noexcept {
    return computeGardenedRegolithStrengthForBurialScaleWithScreening<false>(catalog, cellIndex,
                                                                             burialAttenuationDepthMeters);
}

// Computes bounded [0, 1] bulk (>= 1 km) gardened-regolith strength at a single Voronoi vertex BEFORE barycentric
// interpolation (Deep-Time aeolian erodibility; bitwise-preserved from pre-T0 planetary baseline).
double computeVertexGardenedRegolithStrength(const ImpactCraterCatalog& catalog, std::uint32_t cellIndex) noexcept {
    return computeVertexGardenedRegolithStrengthForBurialScale(catalog, cellIndex,
                                                               gardenedRegolithBurialAttenuationDepthMeters);
}

// Evaluates surviving sub-40 m 3D surface regolith fluence (micro-craters & field boulders) accounting for Band-4
// atmospheric entry screening, burial attenuation (15.0 m unflooded, 0.08 m submerged beneath a flooded crater floor),
// and cumulative degradation optical depth (aeolian abrasion scaling as R_band^-2, tectonic strain, and resurfacing).
double computeSubFortyMeterGardenedRegolithStrengthForBurialScale(const ImpactCraterCatalog& catalog,
                                                                  std::uint32_t cellIndex,
                                                                  double burialAttenuationDepthMeters) noexcept {
    return computeGardenedRegolithStrengthForBurialScaleWithScreening<true>(catalog, cellIndex,
                                                                            burialAttenuationDepthMeters);
}

// Computes bounded [0, 1] atmospherically screened and erosion-degraded sub-40 m 3D surface regolith strength.
double computeSubFortyMeterGardenedRegolithStrength(const ImpactCraterCatalog& catalog,
                                                    std::uint32_t cellIndex) noexcept {
    return computeSubFortyMeterGardenedRegolithStrengthForBurialScale(catalog, cellIndex,
                                                                      gardenedRegolithBurialAttenuationDepthMeters);
}

// Computes the fraction of surviving sub-40 m gardened regolith formed strictly AFTER a surface flood of
// floodBurialDepthMeters. Smoothly gates by whether corner cellIndex actually recorded the flood burial so unburied
// Delaunay neighbor corners route into pre-flood topography inside a locally flooded crater bowl instead of leaking
// dips through the flood surface.
double computeSubFortyMeterPostFloodGardenedRegolithStrength(const ImpactCraterCatalog& catalog,
                                                             std::uint32_t cellIndex,
                                                             double floodBurialDepthMeters) noexcept {
    if (!(floodBurialDepthMeters > 0.0)) {
        return computeSubFortyMeterGardenedRegolithStrength(catalog, cellIndex);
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
    return burialParticipation * computeSubFortyMeterGardenedRegolithStrengthForBurialScale(
                                     catalog, cellIndex, postFloodBlanketingDepthMeters);
}

} // namespace derivean::simulation::crustalImpacts::detail
