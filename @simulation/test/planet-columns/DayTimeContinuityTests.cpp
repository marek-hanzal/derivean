// Cohesive Day-Time jump continuity and finite-duration phase/relaxation regression suite (~590 lines): verifies
// mature 500 Myr L4 +900 s / +1h / +6h / +1d continuity, 1T == 4T bitwise parity, 18 d vs 20 d smooth Pratt+flexure
// asthenospheric relaxation across the flexure fast-path horizon, zero-flexure solid-planet continuity, Stefan/Hibler
// open-water sea-ice freeze-up refinement convergence (1x1d vs 24x1h vs 96x15m vs 1440x1m) and temperature
// monotonicity, 4000 K magma quench preservation, and Day-Time bolide arrival conservation.
#include "SimulationTestSupport.hpp"
#include "chronology/constant/JulianTime.hpp"
#include "column-hydrosphere/constant/ColumnHydrosphereConstants.hpp"
#include "column-hydrosphere/fn/EvaluateColumnSeaIceInternal.hpp"
#include "column-hydrosphere/fn/EvolveColumnHydrosphere.hpp"
#include "column-impacts/fn/EvolveColumnImpacts.hpp"
#include "planet-columns/fn/ColumnIsostasy.hpp"
#include "planet-columns/fn/PlanetColumnBalance.hpp"
#include "planet-evolution/fn/AdvancePlanetColumns.hpp"
#include "planet-evolution/fn/InitializePlanetEvolution.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <bit>
#include <chrono>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <utility>
#include <vector>

namespace derivean::simulation::test {
namespace {

struct PlanetColumnJumpDeltas {
    double maximumElevationDeltaMeters = 0.0;
    double maximumFlexuralDeflectionDeltaMeters = 0.0;
    double maximumSlabPullForceDeltaNewtonsPerMeter = 0.0;
    double maximumPlateVelocityDeltaMetersPerSecond = 0.0;
    double maximumStrainRateDeltaPerSecond = 0.0;
    double maximumWaterMassDeltaKilograms = 0.0;
    double maximumSurfaceTemperatureDeltaKelvin = 0.0;
    double maximumSurfaceIceFractionDelta = 0.0;
    double maximumSurfaceIceMassDeltaKilograms = 0.0;
    double maximumMantleVelocityDeltaMetersPerSecond = 0.0;
};

[[nodiscard]] PlanetColumnJumpDeltas measurePlanetColumnJumpDeltas(const planetColumns::PlanetColumns& before,
                                                                   const planetColumns::PlanetColumns& after) noexcept {
    PlanetColumnJumpDeltas deltas{};
    const std::uint32_t cellCount = before.columnCount();
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        deltas.maximumElevationDeltaMeters =
            std::max(deltas.maximumElevationDeltaMeters,
                     std::abs(after.elevationMeters[cellIndex] - before.elevationMeters[cellIndex]));
        deltas.maximumFlexuralDeflectionDeltaMeters =
            std::max(deltas.maximumFlexuralDeflectionDeltaMeters,
                     std::abs(after.flexuralDeflectionMeters[cellIndex] - before.flexuralDeflectionMeters[cellIndex]));
        deltas.maximumSlabPullForceDeltaNewtonsPerMeter = std::max(
            deltas.maximumSlabPullForceDeltaNewtonsPerMeter,
            std::abs(after.slabPullForceNewtonsPerMeter[cellIndex] - before.slabPullForceNewtonsPerMeter[cellIndex]));
        const double deltaPlateEast =
            after.plateVelocityEastMetersPerSecond[cellIndex] - before.plateVelocityEastMetersPerSecond[cellIndex];
        const double deltaPlateNorth =
            after.plateVelocityNorthMetersPerSecond[cellIndex] - before.plateVelocityNorthMetersPerSecond[cellIndex];
        deltas.maximumPlateVelocityDeltaMetersPerSecond =
            std::max(deltas.maximumPlateVelocityDeltaMetersPerSecond, std::hypot(deltaPlateEast, deltaPlateNorth));
        deltas.maximumStrainRateDeltaPerSecond =
            std::max(deltas.maximumStrainRateDeltaPerSecond,
                     std::abs(after.strainRatePerSecond[cellIndex] - before.strainRatePerSecond[cellIndex]));
        deltas.maximumWaterMassDeltaKilograms =
            std::max(deltas.maximumWaterMassDeltaKilograms,
                     std::abs(after.waterMassKilograms[cellIndex] - before.waterMassKilograms[cellIndex]));
        deltas.maximumSurfaceTemperatureDeltaKelvin =
            std::max(deltas.maximumSurfaceTemperatureDeltaKelvin,
                     std::abs(after.surfaceTemperatureKelvin[cellIndex] - before.surfaceTemperatureKelvin[cellIndex]));
        deltas.maximumSurfaceIceFractionDelta =
            std::max(deltas.maximumSurfaceIceFractionDelta,
                     std::abs(after.surfaceIceFraction[cellIndex] - before.surfaceIceFraction[cellIndex]));
        deltas.maximumSurfaceIceMassDeltaKilograms =
            std::max(deltas.maximumSurfaceIceMassDeltaKilograms,
                     std::abs(after.surfaceIceMassKilograms[cellIndex] - before.surfaceIceMassKilograms[cellIndex]));
        const double deltaMantleEast =
            after.mantleVelocityEastMetersPerSecond[cellIndex] - before.mantleVelocityEastMetersPerSecond[cellIndex];
        const double deltaMantleNorth =
            after.mantleVelocityNorthMetersPerSecond[cellIndex] - before.mantleVelocityNorthMetersPerSecond[cellIndex];
        deltas.maximumMantleVelocityDeltaMetersPerSecond =
            std::max(deltas.maximumMantleVelocityDeltaMetersPerSecond, std::hypot(deltaMantleEast, deltaMantleNorth));
    }
    return deltas;
}

template <typename Element>
[[nodiscard]] bool vectorsBitwiseEqual(const std::vector<Element>& left, const std::vector<Element>& right) noexcept {
    if (left.size() != right.size()) {
        return false;
    }
    if (left.empty()) {
        return true;
    }
    return std::memcmp(left.data(), right.data(), left.size() * sizeof(Element)) == 0;
}

[[nodiscard]] bool planetColumnBitwiseParityMatches(const planetColumns::PlanetColumns& singleThread,
                                                    const planetColumns::PlanetColumns& multiThread) noexcept {
    return vectorsBitwiseEqual(singleThread.elevationMeters, multiThread.elevationMeters) &&
           vectorsBitwiseEqual(singleThread.flexuralDeflectionMeters, multiThread.flexuralDeflectionMeters) &&
           vectorsBitwiseEqual(singleThread.plateVelocityEastMetersPerSecond,
                               multiThread.plateVelocityEastMetersPerSecond) &&
           vectorsBitwiseEqual(singleThread.plateVelocityNorthMetersPerSecond,
                               multiThread.plateVelocityNorthMetersPerSecond) &&
           vectorsBitwiseEqual(singleThread.strainRatePerSecond, multiThread.strainRatePerSecond) &&
           vectorsBitwiseEqual(singleThread.slabPullForceNewtonsPerMeter, multiThread.slabPullForceNewtonsPerMeter) &&
           vectorsBitwiseEqual(singleThread.waterMassKilograms, multiThread.waterMassKilograms) &&
           vectorsBitwiseEqual(singleThread.surfaceTemperatureKelvin, multiThread.surfaceTemperatureKelvin) &&
           vectorsBitwiseEqual(singleThread.surfaceIceMassKilograms, multiThread.surfaceIceMassKilograms) &&
           vectorsBitwiseEqual(singleThread.surfaceIceFraction, multiThread.surfaceIceFraction) &&
           vectorsBitwiseEqual(singleThread.crustInternalEnergyJoules, multiThread.crustInternalEnergyJoules) &&
           vectorsBitwiseEqual(singleThread.mantleInternalEnergyJoules, multiThread.mantleInternalEnergyJoules) &&
           std::bit_cast<std::uint64_t>(singleThread.atmosphere.volatileAndAtmosphereInternalEnergyJoules) ==
               std::bit_cast<std::uint64_t>(multiThread.atmosphere.volatileAndAtmosphereInternalEnergyJoules);
}

[[nodiscard]] std::expected<planetColumns::PlanetColumns, std::string> advanceMaturePlanetToAge(
    std::uint32_t subdivisionLevel, std::uint64_t seed, double targetMillionYears, core::WorkQueue* workQueue,
    std::int64_t& elapsedSecondsOutput) {
    planetColumns::PlanetParameters parameters{};
    parameters.seed = seed;
    parameters.subdivisionLevel = subdivisionLevel;
    parameters.enableAtmosphere = true;
    parameters.enableBiosphere = true;
    parameters.enableBolideBombardment = true;
    auto initialized = planetEvolution::initializePlanetColumns(parameters);
    if (!initialized) {
        return std::unexpected(initialized.error());
    }
    planetColumns::PlanetColumns state = std::move(*initialized);
    planetEvolution::PlanetStepInputs stepInputs{.workQueue = workQueue};

    const std::int64_t stepMillionYearsSeconds = static_cast<std::int64_t>(25.0e6 * chronology::secondsPerJulianYear);
    const std::int64_t targetSeconds =
        static_cast<std::int64_t>(targetMillionYears * 1.0e6 * chronology::secondsPerJulianYear);
    std::int64_t cursorSeconds = 0;
    while (cursorSeconds < targetSeconds) {
        const std::int64_t stepDuration = std::min(stepMillionYearsSeconds, targetSeconds - cursorSeconds);
        auto stepped = planetEvolution::advancePlanetColumns(state,
                                                             time::PhysicalInterval{
                                                                 .beginSeconds = time::ExactSeconds{cursorSeconds},
                                                                 .durationSeconds = time::ExactSeconds{stepDuration},
                                                             },
                                                             stepInputs);
        if (!stepped) {
            return std::unexpected(stepped.error());
        }
        state = std::move(stepped->columns);
        cursorSeconds += stepDuration;
    }
    elapsedSecondsOutput = cursorSeconds;
    return state;
}

void checkMatureFiveHundredMillionYearDayTimeContinuity(int& failures) {
    core::WorkQueue workQueue(4U);
    std::int64_t elapsedSeconds = 0;
    auto maturePlanet = advanceMaturePlanetToAge(4U, 42ULL, 500.0, &workQueue, elapsedSeconds);
    requireSimulationCondition(failures, maturePlanet.has_value(),
                               "500 Myr L4 mature planet evolves cleanly before Day-Time jumps");
    if (!maturePlanet) {
        return;
    }

    planetEvolution::PlanetStepInputs parallelInputs{.workQueue = &workQueue};
    planetColumns::PlanetColumns currentState = *maturePlanet;

    // 1. Three consecutive +900 s (+15m) Day-Time jumps: verify terrain, flexure, tectonics, and sea-ice continuity.
    for (int jumpIndex = 0; jumpIndex < 3; ++jumpIndex) {
        const planetColumns::PlanetColumns beforeJump = currentState;
        const auto startedAt = std::chrono::steady_clock::now();
        auto jumpResult = planetEvolution::advancePlanetColumns(beforeJump,
                                                                time::PhysicalInterval{
                                                                    .beginSeconds = time::ExactSeconds{elapsedSeconds},
                                                                    .durationSeconds = time::ExactSeconds{900},
                                                                },
                                                                parallelInputs);
        const double elapsedMilliseconds =
            std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - startedAt).count();
        requireSimulationCondition(failures, jumpResult.has_value(), "Mature planet +900 s Day-Time jump succeeds");
        if (!jumpResult) {
            return;
        }
        const auto deltas = measurePlanetColumnJumpDeltas(beforeJump, jumpResult->columns);
        const auto verified = planetColumns::verifyPlanetColumnStep(beforeJump, jumpResult->columns, &workQueue);
        if (currentTest.verbose) {
            std::printf("  [L4 500Myr jump #%d +900s] %.2f ms | dElev=%.6e m | dFlex=%.6e m | dSlab=%.3e N/m | "
                        "dVp=%.3e m/s | dStrain=%.3e /s | dWater=%.3e kg | dTs=%.4f K | dIce=%.6f | dMantleV=%.3e "
                        "m/s | bolides=%llu\n",
                        jumpIndex + 1, elapsedMilliseconds, deltas.maximumElevationDeltaMeters,
                        deltas.maximumFlexuralDeflectionDeltaMeters, deltas.maximumSlabPullForceDeltaNewtonsPerMeter,
                        deltas.maximumPlateVelocityDeltaMetersPerSecond, deltas.maximumStrainRateDeltaPerSecond,
                        deltas.maximumWaterMassDeltaKilograms, deltas.maximumSurfaceTemperatureDeltaKelvin,
                        deltas.maximumSurfaceIceFractionDelta, deltas.maximumMantleVelocityDeltaMetersPerSecond,
                        static_cast<unsigned long long>(jumpResult->impacts.incomingBolideCount));
        }
        requireSimulationCondition(failures, verified.has_value(),
                                   "Mature planet +900 s Day-Time jump satisfies exact mass and energy closure");
        requireSimulationCondition(failures, deltas.maximumElevationDeltaMeters < 1.0e-3,
                                   "Mature planet +900 s Day-Time jump keeps max |dElev| < 1e-3 m");
        requireSimulationCondition(failures, deltas.maximumFlexuralDeflectionDeltaMeters < 1.0e-3,
                                   "Mature planet +900 s Day-Time jump keeps max |dFlex| < 1e-3 m");
        requireSimulationCondition(
            failures, deltas.maximumPlateVelocityDeltaMetersPerSecond < 1.0e-12,
            "Mature planet +900 s Day-Time jump keeps plateVelocity continuous (no Picard jump)");
        requireSimulationCondition(failures, deltas.maximumStrainRateDeltaPerSecond < 1.0e-18,
                                   "Mature planet +900 s Day-Time jump keeps strainRate continuous (no Picard jump)");
        requireSimulationCondition(failures, deltas.maximumSlabPullForceDeltaNewtonsPerMeter < 1.0e3,
                                   "Mature planet +900 s Day-Time jump keeps slabPullForce continuous");
        // Hibler (1979) / Maykut-Untersteiner Stefan melt/freeze rate on thin marginal ice (h >= 0.20 m) or open polar
        // leads (h_0 = 1.0 m) under combined western boundary current basal flux (F_base <= 60 W/m^2), seasonal surface
        // ablation (3.9 W/m^2), and air-sea turbulent transfer (h_air = 25 W/(m^2*K) * |dT|): <= 8.4e-4 per 900 s for
        // +2 K warm-margin melt or -10 K open-lead freeze, strictly O(dt) with zero equilibrium jump (~0.5).
        requireSimulationCondition(failures, deltas.maximumSurfaceIceFractionDelta < 1.0e-3,
                                   "Mature planet +900 s Day-Time jump bounds sea-ice fraction change by Stefan rate");
        currentState = std::move(jumpResult->columns);
        elapsedSeconds += 900;
    }

    // 2. +3600 s (+1h), +21600 s (+6h), and +86400 s (+1d) Day-Time jumps: continuous O(dt) evolution with closure.
    constexpr std::int64_t longerDurationsSeconds[]{3600, 21600, 86400};
    for (const std::int64_t durationSeconds : longerDurationsSeconds) {
        const planetColumns::PlanetColumns beforeJump = currentState;
        auto jumpResult =
            planetEvolution::advancePlanetColumns(beforeJump,
                                                  time::PhysicalInterval{
                                                      .beginSeconds = time::ExactSeconds{elapsedSeconds},
                                                      .durationSeconds = time::ExactSeconds{durationSeconds},
                                                  },
                                                  parallelInputs);
        requireSimulationCondition(failures, jumpResult.has_value(), "Mature planet longer Day-Time jump succeeds");
        if (!jumpResult) {
            return;
        }
        const auto deltas = measurePlanetColumnJumpDeltas(beforeJump, jumpResult->columns);
        const auto verified = planetColumns::verifyPlanetColumnStep(beforeJump, jumpResult->columns, &workQueue);
        const double elevationBoundMeters = 1.0e-3 * (static_cast<double>(durationSeconds) / 900.0);
        const double iceFractionBound = 1.0e-3 * (static_cast<double>(durationSeconds) / 900.0);
        if (currentTest.verbose) {
            std::printf("  [L4 500Myr +%lld s] dElev=%.6e m | dFlex=%.6e m | dSlab=%.3e N/m | dVp=%.3e m/s | "
                        "dStrain=%.3e /s | dWater=%.3e kg | dTs=%.4f K | dIce=%.6f\n",
                        static_cast<long long>(durationSeconds), deltas.maximumElevationDeltaMeters,
                        deltas.maximumFlexuralDeflectionDeltaMeters, deltas.maximumSlabPullForceDeltaNewtonsPerMeter,
                        deltas.maximumPlateVelocityDeltaMetersPerSecond, deltas.maximumStrainRateDeltaPerSecond,
                        deltas.maximumWaterMassDeltaKilograms, deltas.maximumSurfaceTemperatureDeltaKelvin,
                        deltas.maximumSurfaceIceFractionDelta);
        }
        requireSimulationCondition(failures, verified.has_value(),
                                   "Longer Day-Time jump satisfies exact mass and energy closure");
        requireSimulationCondition(failures,
                                   deltas.maximumElevationDeltaMeters < elevationBoundMeters &&
                                       deltas.maximumFlexuralDeflectionDeltaMeters < elevationBoundMeters,
                                   "Longer Day-Time jump keeps elevation and flexure continuity proportional to dt");
        requireSimulationCondition(failures,
                                   deltas.maximumPlateVelocityDeltaMetersPerSecond < 1.0e-12 &&
                                       deltas.maximumStrainRateDeltaPerSecond < 1.0e-18 &&
                                       deltas.maximumSlabPullForceDeltaNewtonsPerMeter < 1.0e3,
                                   "Longer Day-Time jump keeps tectonic velocity, strain rate, and slab pull smooth");
        requireSimulationCondition(failures, deltas.maximumSurfaceIceFractionDelta < iceFractionBound,
                                   "Longer Day-Time jump keeps sea-ice evolution bounded by Stefan conduction");
        currentState = std::move(jumpResult->columns);
        elapsedSeconds += durationSeconds;
    }

    // 3. Exact 1T == 4T bitwise parity on +900 s Day-Time jump.
    const time::PhysicalInterval parityInterval{
        .beginSeconds = time::ExactSeconds{elapsedSeconds},
        .durationSeconds = time::ExactSeconds{900},
    };
    auto singleThreadResult =
        planetEvolution::advancePlanetColumns(currentState, parityInterval, planetEvolution::PlanetStepInputs{});
    auto multiThreadResult = planetEvolution::advancePlanetColumns(currentState, parityInterval, parallelInputs);
    requireSimulationCondition(
        failures,
        singleThreadResult.has_value() && multiThreadResult.has_value() &&
            planetColumnBitwiseParityMatches(singleThreadResult->columns, multiThreadResult->columns),
        "Day-Time +900 s jump achieves exact 1T == 4T bitwise parity");

    // 4. Smooth asthenospheric Pratt + flexure continuity across the 18.26 d flexure fast-path horizon (18 d vs 20 d).
    auto eighteenDayResult =
        planetEvolution::advancePlanetColumns(currentState,
                                              time::PhysicalInterval{
                                                  .beginSeconds = time::ExactSeconds{elapsedSeconds},
                                                  .durationSeconds = time::ExactSeconds{18 * 86400},
                                              },
                                              parallelInputs);
    auto twentyDayResult = planetEvolution::advancePlanetColumns(currentState,
                                                                 time::PhysicalInterval{
                                                                     .beginSeconds = time::ExactSeconds{elapsedSeconds},
                                                                     .durationSeconds = time::ExactSeconds{20 * 86400},
                                                                 },
                                                                 parallelInputs);
    requireSimulationCondition(failures, eighteenDayResult.has_value() && twentyDayResult.has_value(),
                               "18 d and 20 d intermediate steps succeed cleanly across flexure fast-path horizon");
    if (eighteenDayResult && twentyDayResult) {
        const auto horizonDeltas = measurePlanetColumnJumpDeltas(eighteenDayResult->columns, twentyDayResult->columns);
        if (currentTest.verbose) {
            std::printf("  [L4 500Myr 18d vs 20d] dElev=%.6e m | dFlex=%.6e m\n",
                        horizonDeltas.maximumElevationDeltaMeters, horizonDeltas.maximumFlexuralDeflectionDeltaMeters);
        }
        requireSimulationCondition(
            failures,
            horizonDeltas.maximumElevationDeltaMeters < 0.05 &&
                horizonDeltas.maximumFlexuralDeflectionDeltaMeters < 0.05,
            "18 d vs 20 d steps transition smoothly across the 18.26 d flexure horizon with zero Pratt cliff");
    }

    // 5. Zero-flexure solid planet +900 s continuity (decoupled from hasNonZeroFlexure).
    //    Re-level surface basins on the unflexed bedrock so the starting state is hydrostatically valid with zero
    //    flexure before measuring the +900 s Day-Time jump.
    planetColumns::PlanetColumns zeroFlexureSolidState = currentState;
    planetColumns::computeColumnIsostasy(zeroFlexureSolidState, &workQueue);
    const auto leveledZeroFlexure =
        columnHydrosphere::evolveColumnHydrosphere(zeroFlexureSolidState,
                                                   time::PhysicalInterval{
                                                       .beginSeconds = time::ExactSeconds{elapsedSeconds},
                                                       .durationSeconds = time::ExactSeconds{0},
                                                   },
                                                   {}, &workQueue, false);
    requireSimulationCondition(failures, leveledZeroFlexure.has_value(),
                               "Zero-flexure solid planet fixture hydrostatically levels surface basins");
    auto zeroFlexureJump = planetEvolution::advancePlanetColumns(zeroFlexureSolidState, parityInterval, parallelInputs);
    requireSimulationCondition(failures, zeroFlexureJump.has_value(),
                               "Zero-flexure solid planet +900 s Day-Time jump succeeds");
    if (zeroFlexureJump) {
        const auto zeroFlexureDeltas = measurePlanetColumnJumpDeltas(zeroFlexureSolidState, zeroFlexureJump->columns);
        const auto zeroFlexureVerified =
            planetColumns::verifyPlanetColumnStep(zeroFlexureSolidState, zeroFlexureJump->columns, &workQueue);
        if (currentTest.verbose) {
            std::printf("  [L4 500Myr zero-flexure +900s] dElev=%.6e m | dFlex=%.6e m\n",
                        zeroFlexureDeltas.maximumElevationDeltaMeters,
                        zeroFlexureDeltas.maximumFlexuralDeflectionDeltaMeters);
        }
        requireSimulationCondition(
            failures,
            zeroFlexureVerified.has_value() && zeroFlexureDeltas.maximumElevationDeltaMeters < 1.0e-3 &&
                zeroFlexureDeltas.maximumFlexuralDeflectionDeltaMeters < 1.0e-3,
            "Zero-flexure solid planet +900 s Day-Time jump preserves < 1e-3 m elevation and flexure continuity");
    }
}

void checkSeaIceFiniteDurationRefinementAndMonotonicity(int& failures) {
    using namespace columnHydrosphere;
    constexpr double cellAreaSquareMeters = 1.0e10;
    constexpr double waterMassKilograms =
        1000.0 * referenceSeawaterDensityKilogramsPerCubicMeter * cellAreaSquareMeters;
    constexpr double surfaceTemperatureKelvin = 250.0;
    constexpr double basalHeatFluxWattsPerSquareMeter = 0.06;
    constexpr double temperateOceanCirculation = 1.0;
    constexpr double oceanBasalHeatFluxWattsPerSquareMeter = temperatePolarOceanHeatFluxWattsPerSquareMeter;
    constexpr double oneDaySeconds = 86'400.0;

    const auto integrateOpenWaterFreezeUp = [&](int substepCount) noexcept -> ColumnSeaIceSample {
        ColumnSeaIceSample state{};
        const double substepDurationSeconds = oneDaySeconds / static_cast<double>(substepCount);
        for (int stepIndex = 0; stepIndex < substepCount; ++stepIndex) {
            state = detail::evaluateColumnSeaIceOverDuration(
                waterMassKilograms, cellAreaSquareMeters, false, surfaceTemperatureKelvin,
                basalHeatFluxWattsPerSquareMeter, temperateOceanCirculation, oceanBasalHeatFluxWattsPerSquareMeter,
                state.iceMassKilograms, state.iceFraction, substepDurationSeconds);
        }
        return state;
    };

    const auto oneDaySingle = integrateOpenWaterFreezeUp(1);
    const auto oneDayHourly = integrateOpenWaterFreezeUp(24);
    const auto oneDayQuarterHour = integrateOpenWaterFreezeUp(96);
    const auto oneDayPerMinute = integrateOpenWaterFreezeUp(1440);
    const double iceMassPerMeter = cellAreaSquareMeters * seaIceDensityKilogramsPerCubicMeter;
    const double singleAverageThicknessMeters = oneDaySingle.iceMassKilograms / iceMassPerMeter;
    const double fineAverageThicknessMeters = oneDayPerMinute.iceMassKilograms / iceMassPerMeter;
    const double massRefinementRelativeDifference =
        std::abs(oneDayPerMinute.iceMassKilograms - oneDaySingle.iceMassKilograms) /
        std::max(oneDayPerMinute.iceMassKilograms, 1.0);
    const double fractionRefinementDifference = std::abs(oneDayPerMinute.iceFraction - oneDaySingle.iceFraction);
    if (currentTest.verbose) {
        std::printf("  [SeaIce 250K 1d refinement] 1x1d=%.4f m (A=%.5f) | 24x1h=%.4f m | 96x15m=%.4f m | "
                    "1440x1m=%.4f m (A=%.5f) | relDiff=%.3e\n",
                    singleAverageThicknessMeters, oneDaySingle.iceFraction,
                    oneDayHourly.iceMassKilograms / iceMassPerMeter,
                    oneDayQuarterHour.iceMassKilograms / iceMassPerMeter, fineAverageThicknessMeters,
                    oneDayPerMinute.iceFraction, massRefinementRelativeDifference);
    }
    requireSimulationCondition(
        failures,
        singleAverageThicknessMeters > 0.12 && singleAverageThicknessMeters < 0.18 &&
            massRefinementRelativeDifference < 0.02 && fractionRefinementDifference < 1.0e-6,
        "Open-water 250 K sea-ice freeze-up converges across 1x1d..1440x1m step refinement (< 2% mass, < 1e-6 area)");

    // Deep-Time 1 Myr step from open water recovers exact Maykut-Untersteiner equilibrium.
    const auto equilibrium = detail::evaluateColumnSeaIceAtTemperature(
        waterMassKilograms, cellAreaSquareMeters, false, surfaceTemperatureKelvin, basalHeatFluxWattsPerSquareMeter,
        temperateOceanCirculation, oceanBasalHeatFluxWattsPerSquareMeter);
    const auto deepTimeFreeze = detail::evaluateColumnSeaIceOverDuration(
        waterMassKilograms, cellAreaSquareMeters, false, surfaceTemperatureKelvin, basalHeatFluxWattsPerSquareMeter,
        temperateOceanCirculation, oceanBasalHeatFluxWattsPerSquareMeter, 0.0, 0.0,
        1.0e6 * chronology::secondsPerJulianYear);
    requireSimulationCondition(failures,
                               std::abs(deepTimeFreeze.iceMassKilograms - equilibrium.iceMassKilograms) <=
                                       1.0e-12 * equilibrium.iceMassKilograms &&
                                   std::abs(deepTimeFreeze.iceFraction - equilibrium.iceFraction) <= 1.0e-12,
                               "Deep-Time 1 Myr sea-ice step from open water recovers exact conductive equilibrium");

    // Partial-cover sea-ice melting (Hibler 1979 Section 4, Eq. 6): verify exact semigroup refinement convergence
    // (1x2d vs 48x1h vs 2880x1m), smooth 2.06d..2.08d continuation, monotone floe thinning, and Deep-Time recovery.
    constexpr double warmMeltTemperatureKelvin = 283.15;
    const auto integratePartialMelt = [&](double totalDays, int substepCount) noexcept -> ColumnSeaIceSample {
        ColumnSeaIceSample state = oneDaySingle;
        const double substepDurationSeconds = (totalDays * oneDaySeconds) / static_cast<double>(substepCount);
        for (int stepIndex = 0; stepIndex < substepCount; ++stepIndex) {
            state = detail::evaluateColumnSeaIceOverDuration(
                waterMassKilograms, cellAreaSquareMeters, false, warmMeltTemperatureKelvin,
                basalHeatFluxWattsPerSquareMeter, temperateOceanCirculation, oceanBasalHeatFluxWattsPerSquareMeter,
                state.iceMassKilograms, state.iceFraction, substepDurationSeconds);
        }
        return state;
    };
    const auto meltTwoDaySingle = integratePartialMelt(2.0, 1);
    const auto meltTwoDayHourly = integratePartialMelt(2.0, 48);
    const auto meltTwoDayPerMinute = integratePartialMelt(2.0, 2880);
    const auto meltTwoPointZeroSixDays = integratePartialMelt(2.06, 1);
    const auto meltTwoPointZeroEightDays = integratePartialMelt(2.08, 1);
    const double initialFloeThicknessMeters =
        oneDaySingle.iceMassKilograms / (oneDaySingle.iceFraction * iceMassPerMeter);
    const double meltedFloeThicknessMeters =
        meltTwoDaySingle.iceMassKilograms / (meltTwoDaySingle.iceFraction * iceMassPerMeter);
    const double meltMassRefinementRelativeDifference =
        std::abs(meltTwoDayPerMinute.iceMassKilograms - meltTwoDaySingle.iceMassKilograms) /
        std::max(meltTwoDayPerMinute.iceMassKilograms, 1.0);
    const double meltFractionRefinementDifference =
        std::abs(meltTwoDayPerMinute.iceFraction - meltTwoDaySingle.iceFraction);
    const double meltHourlyRefinementDifference = std::abs(meltTwoDayHourly.iceFraction - meltTwoDaySingle.iceFraction);
    const double meltContinuationFractionDelta =
        std::abs(meltTwoPointZeroEightDays.iceFraction - meltTwoPointZeroSixDays.iceFraction);
    if (currentTest.verbose) {
        std::printf("  [SeaIce 283.15K 2d melt] h_floe=%.4f->%.4f m | A(1x2d)=%.6f A(48x1h)=%.6f A(2880x1m)=%.6f | "
                    "massRelDiff=%.3e | dA(2.06..2.08d)=%.6f\n",
                    initialFloeThicknessMeters, meltedFloeThicknessMeters, meltTwoDaySingle.iceFraction,
                    meltTwoDayHourly.iceFraction, meltTwoDayPerMinute.iceFraction, meltMassRefinementRelativeDifference,
                    meltContinuationFractionDelta);
    }
    requireSimulationCondition(
        failures,
        meltedFloeThicknessMeters < initialFloeThicknessMeters && meltMassRefinementRelativeDifference < 1.0e-10 &&
            meltFractionRefinementDifference < 1.0e-10 && meltHourlyRefinementDifference < 1.0e-10 &&
            meltContinuationFractionDelta < 0.005,
        "Partial-cover sea-ice melting follows Hibler Eq. 6 semigroup: monotone floe thinning, < 1e-10 refinement "
        "invariance across 1x2d..2880x1m, and smooth 2.06d..2.08d continuation");

    // Deep-Time 1 Myr thaw from partial ice reaches exact 0.0, and partial warming of thin full cover reaches exact
    // 270 K equilibrium cover and mass.
    const auto deepTimeFullThaw = detail::evaluateColumnSeaIceOverDuration(
        waterMassKilograms, cellAreaSquareMeters, false, warmMeltTemperatureKelvin, basalHeatFluxWattsPerSquareMeter,
        temperateOceanCirculation, oceanBasalHeatFluxWattsPerSquareMeter, oneDaySingle.iceMassKilograms,
        oneDaySingle.iceFraction, 1.0e6 * chronology::secondsPerJulianYear);
    const auto equilibriumMargin = detail::evaluateColumnSeaIceAtTemperature(
        waterMassKilograms, cellAreaSquareMeters, false, 270.0, basalHeatFluxWattsPerSquareMeter,
        temperateOceanCirculation, oceanBasalHeatFluxWattsPerSquareMeter);
    const auto deepTimePartialWarm = detail::evaluateColumnSeaIceOverDuration(
        waterMassKilograms, cellAreaSquareMeters, false, 270.0, basalHeatFluxWattsPerSquareMeter,
        temperateOceanCirculation, oceanBasalHeatFluxWattsPerSquareMeter, 0.50 * iceMassPerMeter, 1.0,
        1.0e6 * chronology::secondsPerJulianYear);
    requireSimulationCondition(
        failures,
        deepTimeFullThaw.iceMassKilograms == 0.0 && deepTimeFullThaw.iceFraction == 0.0 &&
            std::abs(deepTimePartialWarm.iceMassKilograms - equilibriumMargin.iceMassKilograms) <=
                1.0e-12 * equilibriumMargin.iceMassKilograms &&
            std::abs(deepTimePartialWarm.iceFraction - equilibriumMargin.iceFraction) <= 1.0e-12,
        "Deep-Time 1 Myr thaw and partial warming recover exact Maykut-Untersteiner equilibrium");

    // Verify strict non-increasing monotonicity in surfaceTemperatureKelvin for coupled fusion bisection.
    bool monotonicMass = true;
    for (const double durationSeconds : {900.0, oneDaySeconds}) {
        for (const bool partialExistingIce : {false, true}) {
            const double priorFraction = partialExistingIce ? 0.5 : 0.0;
            const double priorMass = partialExistingIce ? (priorFraction * 1.5 * iceMassPerMeter) : 0.0;
            double previousMass = std::numeric_limits<double>::infinity();
            for (int temperatureStep = 0; temperatureStep <= 100; ++temperatureStep) {
                const double temperatureKelvin = 240.0 + 0.5 * static_cast<double>(temperatureStep);
                const auto sample = detail::evaluateColumnSeaIceOverDuration(
                    waterMassKilograms, cellAreaSquareMeters, false, temperatureKelvin,
                    basalHeatFluxWattsPerSquareMeter, temperateOceanCirculation, oceanBasalHeatFluxWattsPerSquareMeter,
                    priorMass, priorFraction, durationSeconds);
                if (sample.iceMassKilograms > previousMass + 1.0e-9 * std::max(1.0, previousMass)) {
                    monotonicMass = false;
                }
                previousMass = sample.iceMassKilograms;
            }
        }
    }
    requireSimulationCondition(
        failures, monotonicMass,
        "Finite-duration sea-ice mass law is strictly monotonically non-increasing in surface temperature");
}

void checkHotMagmaQuenchAndBolideDayTimeEvolution(int& failures) {
    core::WorkQueue workQueue(4U);
    planetEvolution::PlanetStepInputs parallelInputs{.workQueue = &workQueue};

    // 1. 4000 K magma-ocean quench during +900 s Day-Time jump still cools strongly and condenses silicate vapor.
    planetColumns::PlanetParameters magmaParameters{};
    magmaParameters.seed = 42ULL;
    magmaParameters.subdivisionLevel = 2U;
    magmaParameters.initialPotentialTemperatureKelvin = 4000.0;
    magmaParameters.volatileInventoryScale = 0.0;
    magmaParameters.enableAtmosphere = true;
    magmaParameters.enableBolideBombardment = false;
    auto magmaPlanet = planetEvolution::initializePlanetColumns(magmaParameters);
    requireSimulationCondition(failures, magmaPlanet.has_value(), "4000 K magma planet initializes for Day-Time check");
    if (magmaPlanet) {
        const auto beforeBalance = planetColumns::computePlanetColumnBalance(*magmaPlanet, &workQueue);
        auto quenched = planetEvolution::advancePlanetColumns(
            *magmaPlanet,
            time::PhysicalInterval{.beginSeconds = time::ExactSeconds{0}, .durationSeconds = time::ExactSeconds{900}},
            parallelInputs);
        requireSimulationCondition(failures, quenched.has_value(), "4000 K magma planet +900 s quench succeeds");
        if (quenched) {
            const auto verified = planetColumns::verifyPlanetColumnStep(*magmaPlanet, quenched->columns, &workQueue);
            const double coolingKelvin =
                beforeBalance.meanSurfaceTemperatureKelvin - quenched->balance.meanSurfaceTemperatureKelvin;
            if (currentTest.verbose) {
                std::printf("  [4000 K magma +900s] dT_mean=-%.2f K | silicateRain=%.3e kg\n", coolingKelvin,
                            quenched->atmosphere.condensedSilicateRainMassKilograms);
            }
            requireSimulationCondition(
                failures,
                verified.has_value() && coolingKelvin > 10.0 &&
                    quenched->atmosphere.condensedSilicateRainMassKilograms > 0.0,
                "4000 K magma-ocean +900 s Day-Time jump still cools radiatively and condenses silicate vapor");
        }
    }

    // 2. Bolide arrival inside a +900 s Day-Time step on a solid planet executes impact excavation/heating cleanly.
    std::int64_t earlyElapsedSeconds = 0;
    auto solidEarlyPlanet = advanceMaturePlanetToAge(3U, 42ULL, 50.0, &workQueue, earlyElapsedSeconds);
    requireSimulationCondition(failures, solidEarlyPlanet.has_value(),
                               "50 Myr L3 solid planet initializes for Day-Time bolide arrival check");
    if (solidEarlyPlanet) {
        // Scan forward from 50 Myr in coarse windows to locate the next deterministic bolide arrival second.
        std::int64_t bolideArrivalSecond = -1;
        constexpr std::int64_t scanWindowSeconds =
            static_cast<std::int64_t>(10'000.0 * chronology::secondsPerJulianYear);
        for (int scanAttempt = 0; scanAttempt < 20 && bolideArrivalSecond < 0; ++scanAttempt) {
            const time::PhysicalInterval scanInterval{
                .beginSeconds = time::ExactSeconds{earlyElapsedSeconds + scanAttempt * scanWindowSeconds},
                .durationSeconds = time::ExactSeconds{scanWindowSeconds},
            };
            const auto events = columnImpacts::generateColumnBolideEventsInInterval(*solidEarlyPlanet, scanInterval);
            if (!events.empty()) {
                bolideArrivalSecond = events.front().impactWholeSeconds;
            }
        }
        requireSimulationCondition(failures, bolideArrivalSecond >= earlyElapsedSeconds,
                                   "Deterministic bolide arrival located for Day-Time impact test");
        if (bolideArrivalSecond >= earlyElapsedSeconds) {
            const std::int64_t jumpBegin = std::max(earlyElapsedSeconds, bolideArrivalSecond - 450);
            auto impactJump = planetEvolution::advancePlanetColumns(*solidEarlyPlanet,
                                                                    time::PhysicalInterval{
                                                                        .beginSeconds = time::ExactSeconds{jumpBegin},
                                                                        .durationSeconds = time::ExactSeconds{900},
                                                                    },
                                                                    parallelInputs);
            requireSimulationCondition(failures, impactJump.has_value(),
                                       "Day-Time +900 s jump containing a bolide arrival succeeds");
            if (impactJump) {
                const auto verified =
                    planetColumns::verifyPlanetColumnStep(*solidEarlyPlanet, impactJump->columns, &workQueue);
                if (currentTest.verbose) {
                    std::printf("  [Bolide +900s] bolideEvents=%llu fracturedEdges=%u deliveredBolideEnergy=%.3e J\n",
                                static_cast<unsigned long long>(impactJump->impacts.incomingBolideCount),
                                impactJump->impacts.newlyFracturedEdgeCount,
                                impactJump->impacts.deliveredKineticEnergyJoules);
                }
                requireSimulationCondition(
                    failures,
                    verified.has_value() && impactJump->impacts.incomingBolideCount > 0U &&
                        impactJump->impacts.deliveredKineticEnergyJoules > 0.0,
                    "Day-Time +900 s bolide arrival applies physical impact energy with exact balance closure");
            }
        }
    }
}

} // namespace

int runDayTimeContinuityTests() {
    int failures = 0;
    checkSeaIceFiniteDurationRefinementAndMonotonicity(failures);
    checkMatureFiveHundredMillionYearDayTimeContinuity(failures);
    checkHotMagmaQuenchAndBolideDayTimeEvolution(failures);
    return failures;
}

} // namespace derivean::simulation::test
