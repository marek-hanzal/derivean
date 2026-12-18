#include "SimulationTestSupport.hpp"
#include "crustal-surface/RealPlanetTectonicPlatesTests.hpp"

#include "work-queue/service/WorkQueue.hpp"

#include <cstdio>

namespace derivean::simulation::test {

int runCrustalSurfaceIntegrationTests() {
    int failures = 0;
    core::WorkQueue eightThreadQueue{8U};

    // Full 0 -> 200 Myr Seed 42 L=3/L=5 evolution verifying:
    //  1. Zero 2*dt peak oscillation / spike (maxElev <= 13,000 m, maxStepToStepPeakJump <= 2,500 m)
    //  2. Active emergent subduction + offset arc magmatism + ductile plateau channel flow + all 4 tectonic regimes
    //  3. Rigid cold craton interiors (craton interior mean strain << active boundary mean strain)
    //  4. Smooth continental interiors without coarse L_mantle parent-column honeycomb seams
    //  5. Exact conservation (<1e-13 mass, <1e-10 energy) and 1T == 8T bitwise determinism
    const auto metrics = evolveSeed42RealPlanet(3U, 200U, true, true, eightThreadQueue, failures);
    requireSimulationCondition(failures, metrics.has_value(), "Seed 42 L=3/L=5 200 Myr evolution completes");
    if (!metrics) {
        return failures;
    }

    char cratonSummaryBuffer[64]{};
    char boundarySummaryBuffer[64]{};
    char seamSummaryBuffer[64]{};
    formatOptionalMetricSummary("craton", metrics->cratonInteriorCellCount,
                                metrics->cratonInteriorMeanStrainRatePerSecond, "%.2e", cratonSummaryBuffer);
    formatOptionalMetricSummary("bnd", metrics->activeBoundaryCellCount, metrics->activeBoundaryMeanStrainRatePerSecond,
                                "%.2e", boundarySummaryBuffer);
    formatSeamRoughnessSummary(metrics->continentalCrossParentEdgeCount, metrics->continentalSameParentEdgeCount,
                               metrics->continentalParentSeamRoughnessRatio, seamSummaryBuffer);

    std::printf("[Seed 42 L=3/L=5 %.2f Myr Summary] maxElevRun=%.0f m | maxStepJump=%.0f m (@step %u) | "
                "max2dtPingPong=%.0f m | spd=%.2f(mean=%.2f p95=%.2f p99=%.2f >18=%.2f%%) | "
                "subMass=%.2e kg | arcMass=%.2e kg | arcA50/90=%.2f%%/%.2f%% | "
                "chVol=%.2e m^3 | pol/tor=%.2f/%.2f rotRMS=%.3f(A=%.1f%%) | %s %s | "
                "%s | reg(sub=%u col=%u rift=%u trf=%u)\n",
                metrics->finalElapsedAgeMillionYears, metrics->maximumElevationAcrossRunMeters,
                metrics->maximumStepToStepPeakElevationJumpMeters, metrics->peakJumpStepIndex,
                metrics->maximumTwoStepPingPongAmplitudeMeters, metrics->maximumPlateSpeedCentimetersPerYear,
                metrics->meanPlateSpeedCentimetersPerYear, metrics->percentile95PlateSpeedCentimetersPerYear,
                metrics->percentile99PlateSpeedCentimetersPerYear, 100.0 * metrics->plateSpeedExceeding18AreaFraction,
                metrics->cumulativeSubductedCrustMassKilograms, metrics->cumulativeArcEmplacedCrustMassKilograms,
                100.0 * metrics->arcFluxFiftyPercentAreaFraction, 100.0 * metrics->arcFluxNinetyPercentAreaFraction,
                metrics->cumulativeChannelFlowVolumeCubicMeters, metrics->poloidalVelocityEnergyFraction,
                metrics->toroidalVelocityEnergyFraction, metrics->largestQuietPlateRigidRotationRmsError,
                100.0 * metrics->largestQuietPlateAreaFraction, cratonSummaryBuffer, boundarySummaryBuffer,
                seamSummaryBuffer, metrics->activeSubductionCellCount, metrics->collisionalOrogenCellCount,
                metrics->divergentRiftCellCount, metrics->strikeSlipTransformCellCount);
    std::fflush(stdout);

    // Verify optional diagnostic metrics never substitute vacuous numeric defaults for empty samples.
    requireSimulationCondition(
        failures,
        (metrics->cratonInteriorCellCount > 0U) == metrics->cratonInteriorMeanStrainRatePerSecond.has_value() &&
            (metrics->activeBoundaryCellCount > 0U) == metrics->activeBoundaryMeanStrainRatePerSecond.has_value() &&
            ((metrics->continentalCrossParentEdgeCount > 0U && metrics->continentalSameParentEdgeCount > 0U) ||
             !metrics->continentalParentSeamRoughnessRatio.has_value()),
        "Craton, boundary, and continental seam metrics report explicit N/A when their samples are empty");

    // Coarse 224 km L=3/L=5 cells with unified local rheology prior to Krok 2 slab pull reach ~2.6 km peak relief,
    // ~26.9% felsic area, maxStepJump ~227 m, max2dtPingPong ~7 m, plateness ~0.52, rigid ~0.43, and 13.9x boundary
    // vs craton interior strain localization.
    requireSimulationCondition(
        failures,
        metrics->maximumElevationAcrossRunMeters <= 13000.0 && metrics->maximumElevationAcrossRunMeters >= 2200.0 &&
            metrics->maximumStepToStepPeakElevationJumpMeters <= 2500.0 &&
            metrics->maximumTwoStepPingPongAmplitudeMeters <= 2000.0,
        "Seed 42 L=3/L=5 0->200 Myr remains bounded (2.2-13 km coarse peak) with zero 2*dt oscillation spike "
        "(maxStepJump <= 2,500 m, maxPingPong <= 2,000 m)");

    requireSimulationCondition(
        failures,
        metrics->cumulativeSubductedCrustMassKilograms > 1.0e18 &&
            metrics->cumulativeArcEmplacedCrustMassKilograms > 1.0e17 && metrics->divergentRiftCellCount > 0U &&
            metrics->strikeSlipTransformCellCount > 0U &&
            (metrics->activeSubductionCellCount > 0U || metrics->collisionalOrogenCellCount > 0U),
        "Seed 42 L=3/L=5 0->200 Myr develops emergent subduction, offset arc magmatism, rifts, and transforms");

    requireSimulationCondition(
        failures,
        metrics->platenessMetric >= 0.48 && metrics->rigidInteriorAreaFraction >= 0.32 &&
            metrics->meanPlateSpeedCentimetersPerYear >= 1.0 &&
            metrics->activeBoundaryMeanStrainRatePerSecond.has_value() &&
            *metrics->activeBoundaryMeanStrainRatePerSecond > 0.0,
        "Seed 42 L=3/L=5 0->200 Myr preserves mobile rigid plates (plateness >= 0.48, rigid >= 0.32, vMean >= 1.0 "
        "cm/yr, active boundaries present)");

    if (metrics->cratonInteriorMeanStrainRatePerSecond.has_value()) {
        requireSimulationCondition(
            failures,
            metrics->activeBoundaryMeanStrainRatePerSecond.has_value() &&
                *metrics->activeBoundaryMeanStrainRatePerSecond > 5.0 * *metrics->cratonInteriorMeanStrainRatePerSecond,
            "Seed 42 L=3/L=5 0->200 Myr localizes strain at boundaries (> 5x mature >12 km craton interior)");
    } else {
        std::printf("  [Note] Mature >12 km craton strain-ratio assertion skipped (N/A: 0 craton cells, "
                    "maxUpperCrust=%.0f m)\n",
                    metrics->maximumUpperCrustThicknessMeters);
    }

    if (metrics->continentalParentSeamRoughnessRatio.has_value()) {
        requireSimulationCondition(
            failures, *metrics->continentalParentSeamRoughnessRatio < 1.35,
            "Seed 42 L=3/L=5 0->200 Myr shows smooth continental interiors without coarse L_mantle honeycomb seams");
    } else {
        std::printf("  [Note] Continental >5 km parent-seam roughness assertion skipped (N/A: crossEdges=%zu, "
                    "sameEdges=%zu, maxUpperCrust=%.0f m)\n",
                    metrics->continentalCrossParentEdgeCount, metrics->continentalSameParentEdgeCount,
                    metrics->maximumUpperCrustThicknessMeters);
    }

    requireSimulationCondition(
        failures,
        metrics->maximumSpeciesMassRelativeError < 1.0e-13 && metrics->maximumEnergyBalanceRelativeError < 1.0e-10 &&
            metrics->stepOnePentagonRingJumpMeters < 2000.0 && metrics->singleMatchesEightThreadBitwise,
        "Seed 42 L=3/L=5 0->200 Myr preserves exact conservation (<1e-13 mass, <1e-10 energy) and 1T == 8T parity");

    return failures;
}

} // namespace derivean::simulation::test
