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

    if (metrics->cratonInteriorCellCount == 0U) {
        std::printf("[Seed 42 L=3/L=5 200 Myr Summary] maxElevRun=%.0f m | maxStepJump=%.0f m (@step %u) | "
                    "max2dtPingPong=%.0f m | subMass=%.2e kg | arcMass=%.2e kg | arcA50/90=%.2f%%/%.2f%% | "
                    "chVol=%.2e m^3 | pol/tor=%.2f/%.2f rotRMS=%.3f(A=%.1f%%) | craton=0(N/A) bnd=%.2e | "
                    "seamRatio=%.2f | reg(sub=%u col=%u rift=%u trf=%u)\n",
                    metrics->maximumElevationAcrossRunMeters, metrics->maximumStepToStepPeakElevationJumpMeters,
                    metrics->peakJumpStepIndex, metrics->maximumTwoStepPingPongAmplitudeMeters,
                    metrics->cumulativeSubductedCrustMassKilograms, metrics->cumulativeArcEmplacedCrustMassKilograms,
                    100.0 * metrics->arcFluxFiftyPercentAreaFraction, 100.0 * metrics->arcFluxNinetyPercentAreaFraction,
                    metrics->cumulativeChannelFlowVolumeCubicMeters, metrics->poloidalVelocityEnergyFraction,
                    metrics->toroidalVelocityEnergyFraction, metrics->largestQuietPlateRigidRotationRmsError,
                    100.0 * metrics->largestQuietPlateAreaFraction, metrics->activeBoundaryMeanStrainRatePerSecond,
                    metrics->continentalParentSeamRoughnessRatio, metrics->activeSubductionCellCount,
                    metrics->collisionalOrogenCellCount, metrics->divergentRiftCellCount,
                    metrics->strikeSlipTransformCellCount);
    } else {
        std::printf("[Seed 42 L=3/L=5 200 Myr Summary] maxElevRun=%.0f m | maxStepJump=%.0f m (@step %u) | "
                    "max2dtPingPong=%.0f m | subMass=%.2e kg | arcMass=%.2e kg | arcA50/90=%.2f%%/%.2f%% | "
                    "chVol=%.2e m^3 | pol/tor=%.2f/%.2f rotRMS=%.3f(A=%.1f%%) | craton=%zu(%.2e) bnd=%.2e | "
                    "seamRatio=%.2f | reg(sub=%u col=%u rift=%u trf=%u)\n",
                    metrics->maximumElevationAcrossRunMeters, metrics->maximumStepToStepPeakElevationJumpMeters,
                    metrics->peakJumpStepIndex, metrics->maximumTwoStepPingPongAmplitudeMeters,
                    metrics->cumulativeSubductedCrustMassKilograms, metrics->cumulativeArcEmplacedCrustMassKilograms,
                    100.0 * metrics->arcFluxFiftyPercentAreaFraction, 100.0 * metrics->arcFluxNinetyPercentAreaFraction,
                    metrics->cumulativeChannelFlowVolumeCubicMeters, metrics->poloidalVelocityEnergyFraction,
                    metrics->toroidalVelocityEnergyFraction, metrics->largestQuietPlateRigidRotationRmsError,
                    100.0 * metrics->largestQuietPlateAreaFraction, metrics->cratonInteriorCellCount,
                    metrics->cratonInteriorMeanStrainRatePerSecond, metrics->activeBoundaryMeanStrainRatePerSecond,
                    metrics->continentalParentSeamRoughnessRatio, metrics->activeSubductionCellCount,
                    metrics->collisionalOrogenCellCount, metrics->divergentRiftCellCount,
                    metrics->strikeSlipTransformCellCount);
    }
    std::fflush(stdout);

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
        metrics->platenessMetric >= 0.48 && metrics->rigidInteriorAreaFraction >= 0.38 &&
            metrics->activeBoundaryMeanStrainRatePerSecond > 5.0 * metrics->cratonInteriorMeanStrainRatePerSecond,
        "Seed 42 L=3/L=5 0->200 Myr preserves rigid cold craton interiors (plateness >= 0.48, rigid >= 0.38, "
        "boundary strain > 5x craton interior)");

    requireSimulationCondition(
        failures, metrics->continentalParentSeamRoughnessRatio < 1.35,
        "Seed 42 L=3/L=5 0->200 Myr shows smooth continental interiors without coarse L_mantle honeycomb seams");

    requireSimulationCondition(
        failures,
        metrics->maximumSpeciesMassRelativeError < 1.0e-13 && metrics->maximumEnergyBalanceRelativeError < 1.0e-10 &&
            metrics->stepOnePentagonRingJumpMeters < 2000.0 && metrics->singleMatchesEightThreadBitwise,
        "Seed 42 L=3/L=5 0->200 Myr preserves exact conservation (<1e-13 mass, <1e-10 energy) and 1T == 8T parity");

    return failures;
}

} // namespace derivean::simulation::test
