// Cohesive seismic wave, scheduling, causal failure, plume basis, and fissure tests (734 lines): verifies wave
// causality including r_epi=0 C^0 onset, strictly causal fissure/rockfall timing (zero future lookahead), right-handed
// plume bases, observer-independent replay & [0, t] catch-up, exact Kostrov + truncated Gutenberg-Richter E[M_0],
// basalt melt EOS preservation, Wells & Coppersmith RW, cohesive Newmark yield, and read-only fault forecast.
#include "seismic-mechanics/SeismicMechanicsTests.hpp"

#include "crustal-surface/schema/CrustalSurfaceState.hpp"
#include "history/service/CausalHistoryLedger.hpp"
#include "seismic-mechanics/constant/SeismicMechanicsConstants.hpp"
#include "seismic-mechanics/fn/AdvanceLiveSeismicSystem.hpp"
#include "seismic-mechanics/fn/EvaluateCrustalElasticProperties.hpp"
#include "seismic-mechanics/fn/EvaluateLiveSeismicLedger.hpp"
#include "seismic-mechanics/fn/GenerateSeismicEvents.hpp"
#include "seismic-mechanics/fn/PropagateSeismicWaves.hpp"
#include "seismic-mechanics/fn/TriggerCoseismicFissureAndRockfall.hpp"
#include "surface-bolides/schema/ExactBolideTimestamp.hpp"
#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"
#include "surface-relief/fn/EvaluateSurfaceRelief.hpp"
#include "thermodynamics/constant/ComponentKeys.hpp"
#include "voronoi-sphere/fn/BuildVoronoiSphereGrid.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <glm/geometric.hpp>
#include <memory>
#include <vector>

namespace derivean::engine::test {
namespace {

using namespace derivean::engine::seismicMechanics;
using namespace derivean::engine::surfaceBolides;
using namespace derivean::engine::surfaceExplorer;

constexpr double testEarthRadiusMeters = 6'371'000.0;
constexpr double testEarthGravityMetersPerSecondSquared = 9.81;

[[nodiscard]] bool verifyWaveCausalityOrderingAttenuationAndScaling() {
    LocalCrustalElasticProperties elastic{};
    elastic.densityKilogramsPerCubicMeter = 2900.0;
    elastic.shearModulusPascals = 3.5e10;
    elastic.bulkModulusPascals = 5.8e10;
    elastic.primaryWaveSpeedMetersPerSecond = 6000.0;
    elastic.shearWaveSpeedMetersPerSecond = 3474.0;
    elastic.rayleighWaveSpeedMetersPerSecond = 0.9194 * elastic.shearWaveSpeedMetersPerSecond;

    const ExactBolideTimestamp origin{10'000, 0.0};
    const glm::dvec3 epicenterUnit{0.0, 1.0, 0.0};
    const glm::dvec3 strikeUnit{1.0, 0.0, 0.0};
    const glm::dvec3 southUnit{0.0, 0.0, 1.0};
    const SeismicWaveEvent wave = buildTectonicSeismicWaveEvent(101U, origin, epicenterUnit, strikeUnit, 5.8, 1200.0,
                                                                elastic, testEarthRadiusMeters);

    const double recomputedMagnitude = computeKanamoriMomentMagnitude(wave.seismicMomentNewtonMeters);
    const double expectedMoment = computeSeismicMomentFromMagnitude(5.8);
    const bool kanamoriExact = std::abs(recomputedMagnitude - 5.8) < 1.0e-9 &&
                               std::abs(wave.seismicMomentNewtonMeters - expectedMoment) / expectedMoment < 1.0e-9;

    UpcomingBolideForecast forecast{};
    forecast.eventIdentifier = 202U;
    forecast.impactTimestamp = origin;
    forecast.impactDirectionUnit = {0.0, 1.0, 0.0};
    forecast.impactSpeedMetersPerSecond = 17'000.0;
    forecast.projectileDiameterMeters = 4.0;
    forecast.kineticEnergyJoules = 1.0e13;
    const SeismicWaveEvent bolideWave = buildSeismicWaveFromBolideImpact(forecast, elastic, testEarthRadiusMeters,
                                                                         testEarthGravityMetersPerSecondSquared);
    const bool bolideCouplingValid = bolideWave.sourceKind == SeismicEventSourceKind::BolideImpact &&
                                     std::abs(bolideWave.radiatedSeismicEnergyJoules -
                                              forecast.kineticEnergyJoules * bolideSeismicEfficiencyFactor) < 1.0e-3 &&
                                     bolideWave.momentMagnitude > 2.0;

    const double distanceMeters = 6000.0;
    const glm::dvec3 observerUnit =
        glm::normalize(epicenterUnit + strikeUnit * (distanceMeters / testEarthRadiusMeters));
    const SeismicWaveArrivalTimesSeconds arrivals = computeSeismicWaveArrivalTimesSeconds(wave, distanceMeters);
    const bool arrivalOrderingValid = arrivals.primaryWaveSeconds > 0.8 &&
                                      arrivals.primaryWaveSeconds < arrivals.shearWaveSeconds &&
                                      arrivals.shearWaveSeconds < arrivals.rayleighWaveSeconds;

    const auto preArrival =
        evaluateSingleSeismicWaveMotion(wave, advanceBolideTimestamp(origin, arrivals.primaryWaveSeconds - 0.15),
                                        observerUnit, strikeUnit, epicenterUnit, southUnit);
    const bool strictCausality = !preArrival.primaryWaveArrived && !preArrival.shearWaveArrived &&
                                 !preArrival.rayleighWaveArrived &&
                                 glm::length(preArrival.displacementChartMeters) == 0.0 &&
                                 preArrival.peakGroundAccelerationMetersPerSecondSquared == 0.0;

    const auto duringPrimary =
        evaluateSingleSeismicWaveMotion(wave, advanceBolideTimestamp(origin, arrivals.primaryWaveSeconds + 0.12),
                                        observerUnit, strikeUnit, epicenterUnit, southUnit);
    const auto duringRayleigh =
        evaluateSingleSeismicWaveMotion(wave, advanceBolideTimestamp(origin, arrivals.rayleighWaveSeconds + 0.35),
                                        observerUnit, strikeUnit, epicenterUnit, southUnit);
    const bool wavePhasesValid = duringPrimary.primaryWaveArrived && !duringPrimary.shearWaveArrived &&
                                 !duringPrimary.rayleighWaveArrived && duringRayleigh.rayleighWaveArrived &&
                                 duringRayleigh.peakGroundAccelerationMetersPerSecondSquared > 0.001;

    const auto samplePeakAccelerationAtDistance = [&](double probeDistanceMeters) {
        const glm::dvec3 probeUnit =
            glm::normalize(epicenterUnit + strikeUnit * (probeDistanceMeters / testEarthRadiusMeters));
        const auto probeArrivals = computeSeismicWaveArrivalTimesSeconds(wave, probeDistanceMeters);
        double peak = 0.0;
        for (int step = 0; step <= 40; ++step) {
            const double offsetSeconds = probeArrivals.rayleighWaveSeconds + 0.05 * static_cast<double>(step);
            const auto sample = evaluateSingleSeismicWaveMotion(wave, advanceBolideTimestamp(origin, offsetSeconds),
                                                                probeUnit, strikeUnit, epicenterUnit, southUnit);
            peak = std::max(peak, sample.peakGroundAccelerationMetersPerSecondSquared);
        }
        return peak;
    };
    const double peakNear = samplePeakAccelerationAtDistance(3000.0);
    const double peakFar = samplePeakAccelerationAtDistance(12000.0);
    const bool attenuationValid = peakNear > 0.01 && peakFar > 0.0 && peakFar < peakNear * 0.5;

    // Near-epicenter (r_epi = 0, z_hypo = 5000 m) strict causality & C^0 onset: 0 < t_P < t_S < t_R, exact zero before
    // t_P, and smooth C^0 onset at t_P + 1e-4 s with zero acausal Rayleigh jump.
    const SeismicWaveEvent deepEpicenterWave = buildTectonicSeismicWaveEvent(
        102U, origin, epicenterUnit, strikeUnit, 5.8, 5000.0, elastic, testEarthRadiusMeters);
    const SeismicWaveArrivalTimesSeconds zeroEpicentralArrivals =
        computeSeismicWaveArrivalTimesSeconds(deepEpicenterWave, 0.0);
    const bool nearEpicenterOrderingValid =
        zeroEpicentralArrivals.primaryWaveSeconds > 0.5 &&
        zeroEpicentralArrivals.primaryWaveSeconds < zeroEpicentralArrivals.shearWaveSeconds &&
        zeroEpicentralArrivals.shearWaveSeconds < zeroEpicentralArrivals.rayleighWaveSeconds;
    const auto zeroPreArrival = evaluateSingleSeismicWaveMotion(
        deepEpicenterWave, advanceBolideTimestamp(origin, zeroEpicentralArrivals.primaryWaveSeconds - 1.0e-3),
        epicenterUnit, strikeUnit, epicenterUnit, southUnit);
    const auto zeroExactOnset = evaluateSingleSeismicWaveMotion(
        deepEpicenterWave, advanceBolideTimestamp(origin, zeroEpicentralArrivals.primaryWaveSeconds + 1.0e-4),
        epicenterUnit, strikeUnit, epicenterUnit, southUnit);
    const auto zeroPeakRayleigh = evaluateSingleSeismicWaveMotion(
        deepEpicenterWave, advanceBolideTimestamp(origin, zeroEpicentralArrivals.rayleighWaveSeconds + 0.30),
        epicenterUnit, strikeUnit, epicenterUnit, southUnit);
    const bool nearEpicenterContinuousOnset =
        nearEpicenterOrderingValid && !zeroPreArrival.primaryWaveArrived && !zeroPreArrival.shearWaveArrived &&
        !zeroPreArrival.rayleighWaveArrived && glm::length(zeroPreArrival.displacementChartMeters) == 0.0 &&
        zeroPreArrival.peakGroundAccelerationMetersPerSecondSquared == 0.0 && zeroExactOnset.primaryWaveArrived &&
        !zeroExactOnset.shearWaveArrived && !zeroExactOnset.rayleighWaveArrived &&
        zeroPeakRayleigh.rayleighWaveArrived &&
        glm::length(zeroExactOnset.displacementChartMeters) <=
            0.05 * std::max(glm::length(zeroPeakRayleigh.displacementChartMeters), 1.0e-4) &&
        zeroExactOnset.peakGroundAccelerationMetersPerSecondSquared <=
            0.05 * std::max(zeroPeakRayleigh.peakGroundAccelerationMetersPerSecondSquared, 1.0e-3);

    std::printf("  [seismic-waves] Mw=%.2f bolideMw=%.2f tP/tS/tR=(%.2f/%.2f/%.2f s) zeroEpi=(%.2f/%.2f/%.2f s) "
                "causal=%d c0=%d pga3km=%.4f pga12km=%.4f m/s^2\n",
                recomputedMagnitude, bolideWave.momentMagnitude, arrivals.primaryWaveSeconds, arrivals.shearWaveSeconds,
                arrivals.rayleighWaveSeconds, zeroEpicentralArrivals.primaryWaveSeconds,
                zeroEpicentralArrivals.shearWaveSeconds, zeroEpicentralArrivals.rayleighWaveSeconds,
                strictCausality ? 1 : 0, nearEpicenterContinuousOnset ? 1 : 0, peakNear, peakFar);
    return kanamoriExact && bolideCouplingValid && arrivalOrderingValid && strictCausality && wavePhasesValid &&
           attenuationValid && nearEpicenterContinuousOnset;
}

[[nodiscard]] std::shared_ptr<SurfaceRelief> buildTectonicCrustReliefFixture(double skinTemperatureKelvin,
                                                                             bool includePendingMelt) {
    auto grid = world::voronoiSphere::acquireSharedVoronoiSphereGridForSubdivisionLevel(3U, testEarthRadiusMeters);
    const std::size_t cellCount = grid->totalCellCount;
    auto crustal = std::make_shared<simulation::crustalSurface::CrustalSurfaceState>();
    crustal->subdivisionLevel = 3U;
    crustal->cellCount = static_cast<std::uint32_t>(cellCount);
    crustal->planetRadiusMeters = testEarthRadiusMeters;
    crustal->surfaceElevationMeters.assign(cellCount, 0.0f);
    crustal->surfaceSkinTemperatureKelvin.assign(cellCount, static_cast<float>(skinTemperatureKelvin));
    crustal->strainRateInvariantPerSecond.assign(cellCount, 2.5e-11f);
    crustal->plasticDamage.assign(cellCount, 0.85f);
    crustal->surfaceFluidHeatFluxWattsPerSquareMeter.assign(cellCount, includePendingMelt ? 150.0f : 0.0f);
    if (includePendingMelt) {
        for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
            simulation::crustalSurface::PendingMobileSurfaceFluidCell pending{};
            pending.cellIndex = cellIndex;
            pending.thicknessMeters = 1.2;
            pending.temperatureKelvin = 1620.0;
            pending.solidusTemperatureKelvin = 1380.0;
            pending.liquidusTemperatureKelvin = 1650.0;
            crustal->pendingMobileSurfaceFluid.cells.push_back(pending);
        }
    }
    auto planetary = std::make_shared<PlanetarySurfaceRelief>();
    planetary->grid = grid;
    planetary->crustalSurface = crustal;
    planetary->cellSurfaceTemperaturesKelvin.assign(cellCount, static_cast<float>(skinTemperatureKelvin));
    planetary->cellElevationsMeters.assign(cellCount, 0.0);
    planetary->cellMatteAlbedoRgb.assign(cellCount, glm::vec3{0.16f, 0.15f, 0.14f});
    planetary->cellPlasticDamages.assign(cellCount, 0.85f);
    auto relief = std::make_shared<SurfaceRelief>();
    relief->reference = makeSurfaceVoxelColumn(0.0);
    relief->planetaryCells = planetary;
    relief->baseRevision = 1U;
    relief->revision = 1U;
    return relief;
}

[[nodiscard]] bool verifyTectonicDeterminismAndMaterialFirstFissureMelt() {
    const auto coldRelief = buildTectonicCrustReliefFixture(285.0, false);
    const glm::dvec3 siteUnit{0.0, 1.0, 0.0};
    const ExactBolideTimestamp startTimestamp{50'000, 0.0};
    const ExactBolideTimestamp endTimestamp = advanceBolideTimestamp(startTimestamp, 600.0);

    const auto singleJumpEvents = generateTectonicSeismicEventsInInterval(
        42U, startTimestamp, endTimestamp, nullptr, coldRelief.get(), siteUnit, testEarthRadiusMeters);
    std::vector<SeismicWaveEvent> partitionedEvents;
    for (int step = 0; step < 12; ++step) {
        const auto subStart = advanceBolideTimestamp(startTimestamp, 50.0 * static_cast<double>(step));
        const auto subEnd = advanceBolideTimestamp(startTimestamp, 50.0 * static_cast<double>(step + 1));
        const auto batch = generateTectonicSeismicEventsInInterval(42U, subStart, subEnd, nullptr, coldRelief.get(),
                                                                   siteUnit, testEarthRadiusMeters);
        partitionedEvents.insert(partitionedEvents.end(), batch.begin(), batch.end());
    }
    bool deterministicSchedule = singleJumpEvents.size() == partitionedEvents.size() && !singleJumpEvents.empty();
    for (std::size_t index = 0U; deterministicSchedule && index < singleJumpEvents.size(); ++index) {
        deterministicSchedule = singleJumpEvents[index].eventIdentifier == partitionedEvents[index].eventIdentifier &&
                                singleJumpEvents[index].momentMagnitude == partitionedEvents[index].momentMagnitude &&
                                singleJumpEvents[index].originTimestamp == partitionedEvents[index].originTimestamp;
    }

    const LocalCrustalElasticProperties elastic =
        sampleLocalCrustalElasticProperties(nullptr, coldRelief.get(), siteUnit);
    const AuthoritativeMeltAvailabilitySample coldMelt =
        sampleAuthoritativeShallowMeltAvailability(nullptr, coldRelief.get(), siteUnit);
    const PersistentSeismicFissureEdit coldFissure = buildBrittleSeismicFissureEdit(
        7001U, startTimestamp, siteUnit, {1.0, 0.0, 0.0}, testEarthRadiusMeters, 6.2, elastic, coldMelt);
    auto coldLedger = std::make_shared<LiveSeismicLedger>();
    coldLedger->ledgerRevision = 1U;
    coldLedger->currentTimestamp = startTimestamp;
    static_cast<void>(coldLedger->fissures.append(coldFissure));
    double coldElevation = 0.0;
    float coldTemperature = 285.0f;
    glm::vec3 coldAlbedo{0.16f, 0.15f, 0.14f};
    const bool coldCarved =
        applyLiveSeismicLedgerOverlay(*coldLedger, siteUnit, coldElevation, coldTemperature, coldAlbedo);
    const bool coldDryRockPure = !coldMelt.hasAuthoritativeShallowMelt && !coldFissure.hasEmergentMelt &&
                                 coldFissure.emergentMeltInitialTemperatureKelvin == 0.0 && coldCarved &&
                                 coldElevation < -1.0 && coldTemperature == 285.0f;

    const auto hotRelief = buildTectonicCrustReliefFixture(1080.0, true);
    const AuthoritativeMeltAvailabilitySample hotMelt =
        sampleAuthoritativeShallowMeltAvailability(nullptr, hotRelief.get(), siteUnit);
    const PersistentSeismicFissureEdit hotFissure = buildBrittleSeismicFissureEdit(
        7002U, startTimestamp, siteUnit, {1.0, 0.0, 0.0}, testEarthRadiusMeters, 6.2, elastic, hotMelt);
    auto hotLedger = std::make_shared<LiveSeismicLedger>();
    hotLedger->ledgerRevision = 1U;
    hotLedger->currentTimestamp = startTimestamp;
    static_cast<void>(hotLedger->fissures.append(hotFissure));
    double hotElevation = 0.0;
    float hotInitialTemperature = 1080.0f;
    glm::vec3 hotAlbedo{0.16f, 0.15f, 0.14f};
    const bool hotCarved =
        applyLiveSeismicLedgerOverlay(*hotLedger, siteUnit, hotElevation, hotInitialTemperature, hotAlbedo);
    hotLedger->currentTimestamp = advanceBolideTimestamp(startTimestamp, 600.0);
    double hotCooledElevation = 0.0;
    float hotCooledTemperature = 1080.0f;
    static_cast<void>(
        applyLiveSeismicLedgerOverlay(*hotLedger, siteUnit, hotCooledElevation, hotCooledTemperature, hotAlbedo));
    const bool hotMeltGenuine = hotMelt.hasAuthoritativeShallowMelt && hotFissure.hasEmergentMelt && hotCarved &&
                                hotElevation < -1.0 && hotInitialTemperature > 1400.0f &&
                                hotCooledTemperature < hotInitialTemperature - 40.0f;

    std::printf("  [seismic-fissure] dtInvariantEvents=%zu(%d) | coldMelt=%.6f coldFloor=%.2fm coldT=%.1fK | "
                "hotMelt=%d hotT=%.1fK->%.1fK\n",
                singleJumpEvents.size(), deterministicSchedule ? 1 : 0,
                coldFissure.emergentMeltInitialTemperatureKelvin, coldElevation, coldTemperature,
                hotFissure.hasEmergentMelt ? 1 : 0, hotInitialTemperature, hotCooledTemperature);
    return deterministicSchedule && coldDryRockPure && hotMeltGenuine;
}

[[nodiscard]] SurfaceRelief buildSteepCliffTestRelief(const glm::dvec3& siteUnit) {
    auto cliffSnapshot = std::make_shared<LocalSurfaceFlowSnapshot>();
    const SurfaceExplorer cliffExplorer = placeSurfaceExplorer(siteUnit);
    cliffSnapshot->centerDirectionUnit = cliffExplorer.up;
    cliffSnapshot->eastAxisUnit = cliffExplorer.east;
    cliffSnapshot->southAxisUnit = cliffExplorer.south;
    cliffSnapshot->planetRadiusMeters = testEarthRadiusMeters;
    cliffSnapshot->cellSpacingMeters = 2.0;
    cliffSnapshot->gridSideCells = 32U;
    cliffSnapshot->halfExtentMeters = 32.0;
    cliffSnapshot->edgeBlendMarginMeters = 2.0;
    cliffSnapshot->minimumNormalDot = std::cos(64.0 / testEarthRadiusMeters);
    cliffSnapshot->patchRevision = 1U;
    cliffSnapshot->hasActiveMobileFlow = true;
    cliffSnapshot->surfaceElevationMeters.resize(32U * 32U, 0.0);
    cliffSnapshot->temperatureKelvin.assign(32U * 32U, 285.0f);
    cliffSnapshot->liquidMassFraction.assign(32U * 32U, 0.0f);
    cliffSnapshot->mobileDepthMeters.assign(32U * 32U, 0.0f);
    cliffSnapshot->accretedBedThicknessMeters.assign(32U * 32U, 0.0f);
    cliffSnapshot->matteAlbedoRgb.assign(32U * 32U, glm::vec3{0.18f, 0.17f, 0.16f});
    for (std::uint32_t row = 0U; row < 32U; ++row) {
        for (std::uint32_t column = 0U; column < 32U; ++column) {
            const double eastMeters = (static_cast<double>(column) + 0.5) * 2.0 - 32.0;
            cliffSnapshot->surfaceElevationMeters[static_cast<std::size_t>(row) * 32U + column] =
                eastMeters < 6.0 ? 0.0 : std::min((eastMeters - 6.0) * 1.15, 18.0);
        }
    }
    SurfaceRelief cliffRelief{};
    cliffRelief.reference = makeSurfaceVoxelColumn(0.0);
    cliffRelief.localFlow = cliffSnapshot;
    return cliffRelief;
}

[[nodiscard]] bool verifyStrictlyCausalSeismicFailureTiming() {
    const glm::dvec3 epicenterUnit{0.0, 1.0, 0.0};
    const SurfaceExplorer explorer = placeSurfaceExplorer(epicenterUnit);
    const SurfaceRelief cliffRelief = buildSteepCliffTestRelief(epicenterUnit);
    const LocalCrustalElasticProperties elastic =
        sampleLocalCrustalElasticProperties(nullptr, &cliffRelief, epicenterUnit);
    const double effectiveFailureThreshold =
        fissureBrittleFailureStressDropPascals * (1.0 - 0.55 * elastic.plasticDamage);

    const ExactBolideTimestamp originTimestamp{70'000, 0.0};
    const SeismicWaveEvent wave = buildTectonicSeismicWaveEvent(9501U, originTimestamp, epicenterUnit, explorer.east,
                                                                7.2, 2500.0, elastic, testEarthRadiusMeters);
    const SeismicWaveArrivalTimesSeconds arrivals = computeSeismicWaveArrivalTimesSeconds(wave, 0.0);
    const ExactBolideTimestamp earlyPrimaryTimestamp =
        advanceBolideTimestamp(originTimestamp, arrivals.primaryWaveSeconds + 0.005);

    const SeismicGroundMotionSample earlyMotion = evaluateSingleSeismicWaveMotion(
        wave, earlyPrimaryTimestamp, epicenterUnit, explorer.east, epicenterUnit, explorer.south);
    const bool earlyMotionSubThreshold = earlyMotion.primaryWaveArrived && !earlyMotion.shearWaveArrived &&
                                         !earlyMotion.rayleighWaveArrived &&
                                         earlyMotion.peakGroundAccelerationMetersPerSecondSquared < 0.25 &&
                                         earlyMotion.peakGroundAccelerationMetersPerSecondSquared <
                                             fissureMinimumPeakGroundAccelerationMetersPerSecondSquared &&
                                         earlyMotion.dynamicShearStressPascals < effectiveFailureThreshold;

    LiveSeismicSystem system{};
    synchronizeLiveSeismicSystem(system, 1U, 1U, 42U, testEarthRadiusMeters, testEarthGravityMetersPerSecondSquared,
                                 originTimestamp);
    registerSeismicWaveEvent(system, wave);

    static_cast<void>(advanceLiveSeismicSystem(system, earlyPrimaryTimestamp, nullptr, cliffRelief, explorer, 0.0));
    const bool zeroEarlyFailures = !system.seismicLedger || (system.seismicLedger->fissures.empty() &&
                                                             system.seismicLedger->rockfallCarves.empty());

    bool fissureCommitted = false;
    bool rockfallCommitted = false;
    ExactBolideTimestamp fissureCommittedAtStep{};
    ExactBolideTimestamp fissureRuptureTimestamp{};
    ExactBolideTimestamp rockfallCommittedAtStep{};
    ExactBolideTimestamp rockfallTriggerTimestamp{};

    constexpr double causalStepSeconds = 0.02;
    const double scanEndOffsetSeconds = arrivals.rayleighWaveSeconds + 12.0;
    for (double offsetSeconds = arrivals.primaryWaveSeconds + 0.005 + causalStepSeconds;
         offsetSeconds <= scanEndOffsetSeconds && (!fissureCommitted || !rockfallCommitted);
         offsetSeconds += causalStepSeconds) {
        const ExactBolideTimestamp stepTimestamp = advanceBolideTimestamp(originTimestamp, offsetSeconds);
        static_cast<void>(advanceLiveSeismicSystem(system, stepTimestamp, nullptr, cliffRelief, explorer, 0.0));
        if (system.seismicLedger && !fissureCommitted && !system.seismicLedger->fissures.empty()) {
            fissureCommitted = true;
            fissureCommittedAtStep = stepTimestamp;
            fissureRuptureTimestamp = system.seismicLedger->fissures.front().ruptureTimestamp;
        }
        if (system.seismicLedger && !rockfallCommitted && !system.seismicLedger->rockfallCarves.empty() &&
            !system.rockfallBoulders.empty()) {
            rockfallCommitted = true;
            rockfallCommittedAtStep = stepTimestamp;
            rockfallTriggerTimestamp = system.rockfallBoulders.front().launchTimestamp;
        }
    }

    const SeismicGroundMotionSample fissureMotion = evaluateSingleSeismicWaveMotion(
        wave, fissureRuptureTimestamp, epicenterUnit, explorer.east, epicenterUnit, explorer.south);
    const SeismicGroundMotionSample preFissureMotion =
        evaluateSingleSeismicWaveMotion(wave, advanceBolideTimestamp(fissureRuptureTimestamp, -causalStepSeconds),
                                        epicenterUnit, explorer.east, epicenterUnit, explorer.south);
    const SeismicGroundMotionSample rockfallMotion = evaluateSingleSeismicWaveMotion(
        wave, rockfallTriggerTimestamp, epicenterUnit, explorer.east, epicenterUnit, explorer.south);
    const bool fissureStrictlyCausal = fissureCommitted && fissureRuptureTimestamp > earlyPrimaryTimestamp &&
                                       fissureRuptureTimestamp <= fissureCommittedAtStep &&
                                       preFissureMotion.peakGroundAccelerationMetersPerSecondSquared <
                                           fissureMinimumPeakGroundAccelerationMetersPerSecondSquared &&
                                       preFissureMotion.dynamicShearStressPascals < effectiveFailureThreshold &&
                                       (fissureMotion.peakGroundAccelerationMetersPerSecondSquared >=
                                            fissureMinimumPeakGroundAccelerationMetersPerSecondSquared ||
                                        fissureMotion.dynamicShearStressPascals >= effectiveFailureThreshold);
    const bool rockfallStrictlyCausal = rockfallCommitted && rockfallTriggerTimestamp > earlyPrimaryTimestamp &&
                                        rockfallTriggerTimestamp <= rockfallCommittedAtStep &&
                                        rockfallMotion.peakGroundAccelerationMetersPerSecondSquared > 0.25;

    std::printf("  [seismic-causal-timing] earlySubThresh=%d zeroEarly=%d | "
                "fissureDt=%.3fs(pga=%.3f stress=%.2e ok=%d) | rockfallDt=%.3fs(pga=%.3f ok=%d)\n",
                earlyMotionSubThreshold ? 1 : 0, zeroEarlyFailures ? 1 : 0,
                bolideTimestampDifferenceSeconds(fissureRuptureTimestamp, originTimestamp),
                fissureMotion.peakGroundAccelerationMetersPerSecondSquared, fissureMotion.dynamicShearStressPascals,
                fissureStrictlyCausal ? 1 : 0,
                bolideTimestampDifferenceSeconds(rockfallTriggerTimestamp, originTimestamp),
                rockfallMotion.peakGroundAccelerationMetersPerSecondSquared, rockfallStrictlyCausal ? 1 : 0);
    return earlyMotionSubThreshold && zeroEarlyFailures && fissureStrictlyCausal && rockfallStrictlyCausal;
}

[[nodiscard]] bool verifyPlumeBasesObserverIndependenceAndKostrovExpectation() {
    // 1. Right-handed volumetric plume basis det(east, up, south) > 0.99 across all 3 plume builders + physical temps.
    const auto rightHandedBasis = [](const VolumetricPlumeInstance& plume) noexcept {
        return glm::dot(glm::cross(plume.localEastUnit, plume.localUpUnit), plume.localSouthUnit) > 0.99;
    };
    const glm::dvec3 siteUnit{0.0, 1.0, 0.0};
    const LocalCrustalElasticProperties elastic{};
    const ExactBolideTimestamp startTimestamp{60'000, 0.0};

    UpcomingBolideForecast coldForecast{};
    coldForecast.eventIdentifier = 9001U;
    coldForecast.impactTimestamp = startTimestamp;
    coldForecast.impactDirectionUnit = {siteUnit.x, siteUnit.y, siteUnit.z};
    coldForecast.projectileDiameterMeters = 1.0;
    coldForecast.impactSpeedMetersPerSecond = 200.0;
    coldForecast.kineticEnergyJoules = 1.0e8;
    coldForecast.predictedCrater.rimRadiusMeters = 5.0f;
    const VolumetricPlumeInstance coldImpactPlume =
        buildImpactVolumetricPlumeInstance(coldForecast, siteUnit * testEarthRadiusMeters, {0.20f, 0.19f, 0.18f}, 250.0,
                                           testEarthGravityMetersPerSecondSquared, 0.0, false);

    const auto hotRelief = buildTectonicCrustReliefFixture(1080.0, true);
    const auto coldRelief = buildTectonicCrustReliefFixture(285.0, false);
    const PersistentSeismicFissureEdit coldFissure = buildBrittleSeismicFissureEdit(
        9002U, startTimestamp, siteUnit, {1.0, 0.0, 0.0}, testEarthRadiusMeters, 6.2, elastic,
        sampleAuthoritativeShallowMeltAvailability(nullptr, coldRelief.get(), siteUnit));
    const VolumetricPlumeInstance coldFissurePlume = buildFissureVolumetricPlumeInstance(
        coldFissure, siteUnit * testEarthRadiusMeters, testEarthGravityMetersPerSecondSquared, 0.0);

    // Build a steep synthetic cliff to spawn a genuine rockfall dust plume and verify its handedness too.
    const SurfaceRelief cliffRelief = buildSteepCliffTestRelief(siteUnit);
    const auto rockfallSpawn =
        triggerCoseismicNewmarkRockfall(9003U, 42U, startTimestamp, siteUnit, 8.0, testEarthRadiusMeters,
                                        testEarthGravityMetersPerSecondSquared, 0.0, elastic, cliffRelief, 30.0);
    const bool allPlumesRightHanded = rightHandedBasis(coldImpactPlume) && rightHandedBasis(coldFissurePlume) &&
                                      rockfallSpawn.triggered && rightHandedBasis(rockfallSpawn.dustPlume);
    const bool physicalPlumeTemperatures = coldImpactPlume.peakTemperatureKelvin <= 250.01f &&
                                           coldImpactPlume.emergentMeltGlowTemperatureKelvin == 0.0f &&
                                           coldFissurePlume.emergentMeltGlowTemperatureKelvin == 0.0f;

    // 2. Observer-independent autonomous earthquakes & permanent terrain edits: stationary vs moving observer replay.
    const auto& surfaceGrid = *coldRelief->planetaryCells->grid;
    const std::uint32_t centralCell = 0U;
    const glm::dvec3 centralUnit = glm::normalize(glm::dvec3{surfaceGrid.cellDirections[centralCell].coordinateX,
                                                             surfaceGrid.cellDirections[centralCell].coordinateY,
                                                             surfaceGrid.cellDirections[centralCell].coordinateZ});
    const std::uint32_t neighborCell = surfaceGrid.cellNeighborIndices[centralCell][0U];
    const glm::dvec3 neighborUnit = glm::normalize(glm::dvec3{surfaceGrid.cellDirections[neighborCell].coordinateX,
                                                              surfaceGrid.cellDirections[neighborCell].coordinateY,
                                                              surfaceGrid.cellDirections[neighborCell].coordinateZ});
    // Zero strain rate everywhere EXCEPT centralCell so both stationary (at centralCell) and moving observers
    // (walking ~45 km toward neighborCell, strictly within horizon of every centralCell event) see identical cells.
    auto isolatedRelief = buildTectonicCrustReliefFixture(285.0, false);
    auto mutableCrustal = std::make_shared<simulation::crustalSurface::CrustalSurfaceState>(
        *isolatedRelief->planetaryCells->crustalSurface);
    std::ranges::fill(mutableCrustal->strainRateInvariantPerSecond, 0.0f);
    std::ranges::fill(mutableCrustal->plasticDamage, 0.0f);
    mutableCrustal->strainRateInvariantPerSecond[centralCell] = 8.0e-11f;
    mutableCrustal->plasticDamage[centralCell] = 0.90f;
    auto mutablePlanetary = std::make_shared<PlanetarySurfaceRelief>(*isolatedRelief->planetaryCells);
    mutablePlanetary->crustalSurface = mutableCrustal;
    std::ranges::fill(mutablePlanetary->cellPlasticDamages, 0.0f);
    mutablePlanetary->cellPlasticDamages[centralCell] = 0.90f;
    isolatedRelief->planetaryCells = mutablePlanetary;

    LiveSeismicSystem stationarySystem{};
    LiveSeismicSystem movingSystem{};
    synchronizeLiveSeismicSystem(stationarySystem, 1U, 1U, 42U, testEarthRadiusMeters,
                                 testEarthGravityMetersPerSecondSquared, startTimestamp);
    synchronizeLiveSeismicSystem(movingSystem, 1U, 1U, 42U, testEarthRadiusMeters,
                                 testEarthGravityMetersPerSecondSquared, startTimestamp);
    std::vector<SeismicWaveEvent> stationaryScheduledWaves;
    std::vector<SeismicWaveEvent> movingScheduledWaves;
    const SurfaceExplorer stationaryExplorer = placeSurfaceExplorer(centralUnit);
    for (int step = 1; step <= 260; ++step) {
        const auto stepTime = advanceBolideTimestamp(startTimestamp, 60.0 * static_cast<double>(step));
        const double walkFraction = 0.5 * (1.0 - std::cos(static_cast<double>(step) * 0.08));
        const glm::dvec3 movingUnit =
            glm::normalize(centralUnit * (1.0 - 0.05 * walkFraction) + neighborUnit * (0.05 * walkFraction));
        const SurfaceExplorer movingExplorer = placeSurfaceExplorer(movingUnit);
        const auto stationaryOutcome =
            advanceLiveSeismicSystem(stationarySystem, stepTime, nullptr, *isolatedRelief, stationaryExplorer, 0.0);
        const auto movingOutcome =
            advanceLiveSeismicSystem(movingSystem, stepTime, nullptr, *isolatedRelief, movingExplorer, 0.0);
        stationaryScheduledWaves.insert(stationaryScheduledWaves.end(), stationaryOutcome.newlyActivatedWaves.begin(),
                                        stationaryOutcome.newlyActivatedWaves.end());
        movingScheduledWaves.insert(movingScheduledWaves.end(), movingOutcome.newlyActivatedWaves.begin(),
                                    movingOutcome.newlyActivatedWaves.end());
    }
    bool observerReplayBitExact =
        !stationaryScheduledWaves.empty() && stationaryScheduledWaves.size() == movingScheduledWaves.size() &&
        stationarySystem.seismicLedger != nullptr && movingSystem.seismicLedger != nullptr &&
        !stationarySystem.seismicLedger->fissures.empty() &&
        stationarySystem.seismicLedger->fissures.size() == movingSystem.seismicLedger->fissures.size() &&
        stationarySystem.processedTectonicEventIdentifiers == movingSystem.processedTectonicEventIdentifiers;
    for (std::size_t index = 0U; observerReplayBitExact && index < stationaryScheduledWaves.size(); ++index) {
        const auto& left = stationaryScheduledWaves[index];
        const auto& right = movingScheduledWaves[index];
        observerReplayBitExact = left.eventIdentifier == right.eventIdentifier &&
                                 left.originTimestamp == right.originTimestamp &&
                                 left.epicenterDirectionUnit == right.epicenterDirectionUnit &&
                                 left.momentMagnitude == right.momentMagnitude;
    }
    for (std::size_t index = 0U; observerReplayBitExact && index < stationarySystem.seismicLedger->fissures.size();
         ++index) {
        const auto& left = stationarySystem.seismicLedger->fissures[index];
        const auto& right = movingSystem.seismicLedger->fissures[index];
        observerReplayBitExact =
            left.eventIdentifier == right.eventIdentifier && left.centerDirectionUnit == right.centerDirectionUnit &&
            left.strikeAxisUnit == right.strikeAxisUnit && left.halfLengthMeters == right.halfLengthMeters;
    }

    // 3. Exact Kostrov (1974) 2 * mu * V * eps_dot * coupling & truncated Gutenberg-Richter E[M_0] quadrature check.
    const double shearModulus = 3.5e10;
    const double cellAreaSquareMeters = 2.5e9;
    const double seismogenicThicknessMeters = 15'000.0;
    const double strainRate = 1.0e-14;
    const double plasticDamage = 0.65;
    const double brittleCoupling = 0.25 + 0.75 * plasticDamage;
    const double kostrovRate = computeKostrovCellMomentRateNewtonMetersPerSecond(
        shearModulus, cellAreaSquareMeters, seismogenicThicknessMeters, strainRate, plasticDamage);
    const double expectedKostrovRate =
        2.0 * shearModulus * (cellAreaSquareMeters * seismogenicThicknessMeters) * strainRate * brittleCoupling;
    const bool kostrovExact = std::abs(kostrovRate - expectedKostrovRate) / expectedKostrovRate < 1.0e-12;

    const double minimumMoment = computeSeismicMomentFromMagnitude(minimumScheduledTectonicMomentMagnitude);
    const double analyticalMeanMoment = computeTruncatedGutenbergRichterMeanMomentNewtonMeters(
        minimumScheduledTectonicMomentMagnitude, minimumMagnitudeUniformTailProbability,
        gutenbergRichterDefaultSlopeValue);
    const double beta = (2.0 / 3.0) * gutenbergRichterDefaultSlopeValue;
    const double exponent = 1.0 / beta;
    constexpr int quadratureSteps = 10'000;
    const double logMinimumU = std::log(minimumMagnitudeUniformTailProbability);
    const double deltaLogU = (0.0 - logMinimumU) / static_cast<double>(quadratureSteps);
    double numericalIntegral = 0.0;
    for (int step = 0; step < quadratureSteps; ++step) {
        const double logMidpoint = logMinimumU + (static_cast<double>(step) + 0.5) * deltaLogU;
        const double uMidpoint = std::exp(logMidpoint);
        numericalIntegral += std::pow(uMidpoint, -exponent) * uMidpoint * deltaLogU;
    }
    const double numericalMeanMoment =
        minimumMoment * (numericalIntegral / (1.0 - minimumMagnitudeUniformTailProbability));
    const double meanMomentRatio = analyticalMeanMoment / minimumMoment;
    const double quadratureRelativeError = std::abs(analyticalMeanMoment - numericalMeanMoment) / numericalMeanMoment;
    const double maxReachableMagnitude =
        minimumScheduledTectonicMomentMagnitude -
        std::log10(minimumMagnitudeUniformTailProbability) / gutenbergRichterDefaultSlopeValue;
    const bool truncatedGrExact = meanMomentRatio > 310.0 && meanMomentRatio < 320.0 &&
                                  quadratureRelativeError < 1.0e-5 &&
                                  std::abs(maxReachableMagnitude - maximumScheduledTectonicMomentMagnitude) < 1.0e-4;

    // 4. Balik D (Fix 7): Basalt pendingMobileSurfaceFluid EOS preservation (P1-12), Wells & Coppersmith RW (P1-14),
    //    cohesive Newmark rock-slope yield (P1-15), deterministic [0, t] seismic catch-up, & read-only fault forecast.
    const auto basaltGrid = world::voronoiSphere::acquireSharedVoronoiSphereGridForSubdivisionLevel(2U, 6.371e6);
    bool phase4g6dSeismicPassed = false;
    if (basaltGrid && basaltGrid->totalCellCount > 0U) {
        auto basaltCrustal = std::make_shared<simulation::crustalSurface::CrustalSurfaceState>();
        const std::uint32_t cells = basaltGrid->totalCellCount;
        basaltCrustal->subdivisionLevel = 2U;
        basaltCrustal->mantleSubdivisionLevel = 2U;
        basaltCrustal->cellCount = cells;
        basaltCrustal->planetRadiusMeters = 6.371e6;
        basaltCrustal->surfaceElevationMeters.assign(cells, 0.0f);
        basaltCrustal->surfaceSkinTemperatureKelvin.assign(cells, 300.0f);
        basaltCrustal->plasticDamage.assign(cells, 0.75f);
        basaltCrustal->strainRateInvariantPerSecond.assign(cells, 4.0e-13f);
        for (std::uint32_t layer = 0U; layer < simulation::crustalSurface::crustalStratigraphyLayerCount; ++layer) {
            basaltCrustal->layerThicknessMeters[layer].assign(cells, 4'500.0f);
            basaltCrustal->layerPrimarySpeciesKeys[layer].assign(
                cells, static_cast<std::uint8_t>(simulation::thermodynamics::basaltComponent));
            basaltCrustal->layerSecondarySpeciesKeys[layer].assign(cells, 0U);
            basaltCrustal->layerSecondaryFractionBytes[layer].assign(cells, 0U);
        }
        basaltCrustal->pendingMobileSurfaceFluid.cells.push_back(
            simulation::crustalSurface::PendingMobileSurfaceFluidCell{
                .cellIndex = 0U,
                .thicknessMeters = 2.0,
                .temperatureKelvin = 1'450.0,
                .solidusTemperatureKelvin = 1'320.0,
                .liquidusTemperatureKelvin = 1'580.0,
                .fluidDensityKilogramsPerCubicMeter = 2'850.0,
                .specificHeatCapacityJoulesPerKilogramKelvin = 1'210.0,
                .latentHeatOfFusionJoulesPerKilogram = 4.1e5,
                .thermalEmissivity = 0.91,
            });
        auto planetary = std::make_shared<PlanetarySurfaceRelief>(buildPlanetarySurfaceRelief(
            basaltGrid, 6.371e6, std::vector<double>(cells, 0.0), std::vector<double>(cells, 300.0),
            std::vector<glm::vec3>(cells, {0.10f, 0.10f, 0.10f}), false));
        planetary->crustalSurface = basaltCrustal;
        planetary->cellPlasticDamages = basaltCrustal->plasticDamage;
        SurfaceRelief seismicRelief{.reference = makeSurfaceVoxelColumn(0.0), .planetaryCells = planetary};

        // P1-12: Real basalt pendingMobileSurfaceFluid EOS must be preserved (1450 K, solidus 1320 K, density 2850).
        const auto& cellZeroDirection = basaltGrid->cellDirections[0U];
        const glm::dvec3 siteUnit = glm::normalize(
            glm::dvec3{cellZeroDirection.coordinateX, cellZeroDirection.coordinateY, cellZeroDirection.coordinateZ});
        const auto meltProbe = sampleAuthoritativeShallowMeltAvailability(nullptr, &seismicRelief, siteUnit);
        const bool basaltEquationOfStatePreserved =
            meltProbe.hasAuthoritativeShallowMelt && std::abs(meltProbe.solidusTemperatureKelvin - 1'320.0) < 1.0e-3 &&
            std::abs(meltProbe.densityKilogramsPerCubicMeter - 2'850.0) < 1.0e-3 &&
            std::abs(meltProbe.meltTemperatureKelvin - 1'450.0) < 1.0e-3;

        // P1-14: Wells & Coppersmith (1994) RW = 1000 * 10^(-1.01 + 0.32 * Mw).
        const LocalCrustalElasticProperties rockElastic{};
        const auto magnitudeSixPointFiveWave =
            buildTectonicSeismicWaveEvent(101U, ExactBolideTimestamp{0, 0.0}, siteUnit, glm::dvec3{0.0, 0.0, 1.0}, 6.5,
                                          5'000.0, rockElastic, 6.371e6);
        const double expectedRuptureWidthMeters = 1000.0 * std::pow(10.0, -1.01 + 0.32 * 6.5);
        const bool wellsCoppersmithPassed =
            std::abs(magnitudeSixPointFiveWave.faultWidthMeters - expectedRuptureWidthMeters) /
                expectedRuptureWidthMeters <
            1.0e-6;

        // P1-15: Cohesive Newmark resists small tremors on steep intact cliff, cohesionless reduces to exact formula.
        const double steepSlope = 49.0 * std::numbers::pi / 180.0;
        const double cohesionlessRatio = computeNewmarkCriticalAccelerationRatio(steepSlope, 0.72);
        const double cohesiveRatio =
            computeNewmarkCriticalAccelerationRatio(steepSlope, 0.72, 20'000.0, 2'950.0, 9.81, 2.5);
        const bool newmarkCohesionPassed = cohesionlessRatio < 0.0 && cohesiveRatio > 0.10;

        // Observer-independent [0, t] seismic catch-up: live stepping from 0..600 s == arriving directly at 600 s.
        const SurfaceExplorer siteExplorer = placeSurfaceExplorer(siteUnit);
        LiveSeismicSystem liveObserver{};
        synchronizeLiveSeismicSystem(liveObserver, 7U, 1U, 42U, 6.371e6, 9.81, ExactBolideTimestamp{0, 0.0});
        for (int stepSeconds = 1; stepSeconds <= 600; ++stepSeconds) {
            static_cast<void>(advanceLiveSeismicSystem(liveObserver, ExactBolideTimestamp{stepSeconds, 0.0}, nullptr,
                                                       seismicRelief, siteExplorer, 0.0));
        }
        LiveSeismicSystem lateObserver{};
        synchronizeLiveSeismicSystem(lateObserver, 7U, 1U, 42U, 6.371e6, 9.81, ExactBolideTimestamp{600, 0.0});
        static_cast<void>(catchUpLiveSeismicHistoryAtRegion(lateObserver, ExactBolideTimestamp{0, 0.0},
                                                            ExactBolideTimestamp{600, 0.0}, nullptr, seismicRelief,
                                                            siteUnit, 0.0));
        const std::size_t liveFissures = liveObserver.seismicLedger ? liveObserver.seismicLedger->fissures.size() : 0U;
        const std::size_t lateFissures = lateObserver.seismicLedger ? lateObserver.seismicLedger->fissures.size() : 0U;
        bool sameFissureIdentifiers = liveFissures == lateFissures;
        for (std::size_t fissureIndex = 0U; sameFissureIdentifiers && fissureIndex < liveFissures; ++fissureIndex) {
            sameFissureIdentifiers = liveObserver.seismicLedger->fissures[fissureIndex].eventIdentifier ==
                                     lateObserver.seismicLedger->fissures[fissureIndex].eventIdentifier;
        }
        const bool sameProcessedEvents =
            liveObserver.processedTectonicEventIdentifiers == lateObserver.processedTectonicEventIdentifiers &&
            !liveObserver.processedTectonicEventIdentifiers.empty();

        // Seed 6 0..4200 s (70 min) continuous vs late-arrival permanent-scar parity + revisit deduplication + >24h.
        LiveSeismicSystem liveObserverSeed6{};
        synchronizeLiveSeismicSystem(liveObserverSeed6, 8U, 1U, 6U, 6.371e6, 9.81, ExactBolideTimestamp{0, 0.0});
        for (int stepSeconds = 1; stepSeconds <= 4'200; ++stepSeconds) {
            static_cast<void>(advanceLiveSeismicSystem(liveObserverSeed6, ExactBolideTimestamp{stepSeconds, 0.0},
                                                       nullptr, seismicRelief, siteExplorer, 0.0));
        }
        LiveSeismicSystem lateObserverSeed6{};
        synchronizeLiveSeismicSystem(lateObserverSeed6, 8U, 1U, 6U, 6.371e6, 9.81, ExactBolideTimestamp{4'200, 0.0});
        static_cast<void>(catchUpLiveSeismicHistoryAtRegion(lateObserverSeed6, ExactBolideTimestamp{0, 0.0},
                                                            ExactBolideTimestamp{4'200, 0.0}, nullptr, seismicRelief,
                                                            siteUnit, 0.0));
        const std::size_t liveSeed6Fissures =
            liveObserverSeed6.seismicLedger ? liveObserverSeed6.seismicLedger->fissures.size() : 0U;
        const std::size_t lateSeed6Fissures =
            lateObserverSeed6.seismicLedger ? lateObserverSeed6.seismicLedger->fissures.size() : 0U;
        bool seed6FissuresIdentical = liveSeed6Fissures >= 1U && liveSeed6Fissures == lateSeed6Fissures;
        for (std::size_t fissureIndex = 0U; seed6FissuresIdentical && fissureIndex < liveSeed6Fissures;
             ++fissureIndex) {
            const auto& liveFissure = liveObserverSeed6.seismicLedger->fissures[fissureIndex];
            const auto& lateFissure = lateObserverSeed6.seismicLedger->fissures[fissureIndex];
            seed6FissuresIdentical = liveFissure.eventIdentifier == lateFissure.eventIdentifier &&
                                     liveFissure.ruptureTimestamp == lateFissure.ruptureTimestamp;
        }
        const bool seed6EventsIdentical = liveObserverSeed6.processedTectonicEventIdentifiers ==
                                              lateObserverSeed6.processedTectonicEventIdentifiers &&
                                          !liveObserverSeed6.processedTectonicEventIdentifiers.empty();
        // Revisiting the same region from t=0..4200 s must deduplicate without duplicating permanent fissures.
        static_cast<void>(catchUpLiveSeismicHistoryAtRegion(lateObserverSeed6, ExactBolideTimestamp{0, 0.0},
                                                            ExactBolideTimestamp{4'200, 0.0}, nullptr, seismicRelief,
                                                            siteUnit, 0.0));
        const bool revisitDeduplicated =
            lateObserverSeed6.seismicLedger && lateObserverSeed6.seismicLedger->fissures.size() == liveSeed6Fissures;
        bool transientWavesWithinShortHorizon = true;
        for (const auto& activeWave : lateObserverSeed6.activeWaves) {
            const double ageSeconds =
                bolideTimestampDifferenceSeconds(ExactBolideTimestamp{4'200, 0.0}, activeWave.originTimestamp);
            if (ageSeconds > 300.0) {
                transientWavesWithinShortHorizon = false;
            }
        }
        // Late arrival beyond 24 hours (90,000 s) still retains early Seed 6 permanent fissure from t < 600 s.
        LiveSeismicSystem beyondDayObserverSeed6{};
        synchronizeLiveSeismicSystem(beyondDayObserverSeed6, 9U, 1U, 6U, 6.371e6, 9.81,
                                     ExactBolideTimestamp{90'000, 0.0});
        static_cast<void>(catchUpLiveSeismicHistoryAtRegion(beyondDayObserverSeed6, ExactBolideTimestamp{0, 0.0},
                                                            ExactBolideTimestamp{90'000, 0.0}, nullptr, seismicRelief,
                                                            siteUnit, 0.0));
        bool beyondDayRetainedEarlyFissure = false;
        if (beyondDayObserverSeed6.seismicLedger && liveSeed6Fissures >= 1U) {
            const std::uint64_t earlyFissureIdentifier =
                liveObserverSeed6.seismicLedger->fissures.front().eventIdentifier;
            beyondDayRetainedEarlyFissure =
                std::ranges::any_of(beyondDayObserverSeed6.seismicLedger->fissures,
                                    [earlyFissureIdentifier](const PersistentSeismicFissureEdit& fissure) noexcept {
                                        return fissure.eventIdentifier == earlyFissureIdentifier;
                                    });
        }
        const bool seed6LateArrivalPassed = seed6FissuresIdentical && seed6EventsIdentical && revisitDeduplicated &&
                                            transientWavesWithinShortHorizon && beyondDayRetainedEarlyFissure;

        // Read-only active fault locator & next deterministic natural quake forecast.
        const auto faultForecast = findNearestActiveFaultAndNaturalQuakeForecast(
            nullptr, &seismicRelief, 42U, 6.371e6, siteUnit, ExactBolideTimestamp{0, 0.0}, 3'600.0);
        const bool faultForecastPassed =
            faultForecast.foundActiveFault && faultForecast.hasUpcomingNaturalQuake &&
            faultForecast.nextNaturalQuakeMomentMagnitude >= minimumScheduledTectonicMomentMagnitude;

        phase4g6dSeismicPassed = basaltEquationOfStatePreserved && wellsCoppersmithPassed && newmarkCohesionPassed &&
                                 sameFissureIdentifiers && sameProcessedEvents && seed6LateArrivalPassed &&
                                 faultForecastPassed;
        std::printf("  [4G-6d] seismic basaltEos=%d wellsRW=%.0f m cohesion=%.3f g catchUp(events=%zu/%zu "
                    "fissures=%zu/%zu) seed6_4200s(events=%zu/%zu fissures=%zu/%zu dedup=%d >24h=%d) "
                    "faultForecast=%d(M%.1f)\n",
                    basaltEquationOfStatePreserved ? 1 : 0, magnitudeSixPointFiveWave.faultWidthMeters, cohesiveRatio,
                    liveObserver.processedTectonicEventIdentifiers.size(),
                    lateObserver.processedTectonicEventIdentifiers.size(), liveFissures, lateFissures,
                    liveObserverSeed6.processedTectonicEventIdentifiers.size(),
                    lateObserverSeed6.processedTectonicEventIdentifiers.size(), liveSeed6Fissures, lateSeed6Fissures,
                    revisitDeduplicated ? 1 : 0, beyondDayRetainedEarlyFissure ? 1 : 0, faultForecastPassed ? 1 : 0,
                    faultForecast.nextNaturalQuakeMomentMagnitude);
    }

    std::printf("  [seismic-remediation] rightHanded=%d coldPlumeOk=%d observerIndependent=%d "
                "kostrovOk=%d grMeanRatio=%.2f (quadErr=%.2e)\n",
                allPlumesRightHanded ? 1 : 0, physicalPlumeTemperatures ? 1 : 0, observerReplayBitExact ? 1 : 0,
                kostrovExact ? 1 : 0, meanMomentRatio, quadratureRelativeError);
    return allPlumesRightHanded && physicalPlumeTemperatures && observerReplayBitExact && kostrovExact &&
           truncatedGrExact && phase4g6dSeismicPassed;
}

bool verifyUnboundedSeismicHistoryAndCausalLinks() {
    using namespace simulation::history;

    constexpr double radiusMeters = 6.371e6;
    constexpr double gravityMetersPerSecondSquared = 9.81;
    constexpr std::uint64_t targetFissureCount = 110U;
    constexpr std::size_t minimumProcessedIdentifierCount = 620U;

    const glm::dvec3 siteDirection{0.0, 1.0, 0.0};
    const SurfaceExplorer explorer = placeSurfaceExplorer(siteDirection);
    const LocalCrustalElasticProperties elastic{};
    const SurfaceRelief flatRelief{.reference = makeSurfaceVoxelColumn(0.0)};

    // 1. Retain > 100 persistent fissures with causal EarthquakeRupture -> FissureFormation links intact.
    CausalHistoryLedger historyLedger{};
    LiveSeismicSystem fissureSystem{};
    fissureSystem.historyLedger = &historyLedger;
    const ExactBolideTimestamp startTimestamp{5'000, 0.0};
    synchronizeLiveSeismicSystem(fissureSystem, 21U, 1U, 77U, radiusMeters, gravityMetersPerSecondSquared,
                                 startTimestamp);

    for (std::uint64_t fissureIndex = 0U; fissureIndex < targetFissureCount; ++fissureIndex) {
        const double offsetRadians = 0.0001 * static_cast<double>(fissureIndex);
        const glm::dvec3 ruptureUnit = glm::normalize(explorer.up + explorer.east * offsetRadians);
        const ExactBolideTimestamp eventTimestamp =
            advanceBolideTimestamp(startTimestamp, 0.1 * static_cast<double>(fissureIndex));
        const SeismicWaveEvent wave = buildTectonicSeismicWaveEvent(
            900'000U + fissureIndex, eventTimestamp, ruptureUnit, explorer.east, 6.2, 1'000.0, elastic, radiusMeters);
        static_cast<void>(injectPhysicalNearFieldSeismicEvent(fissureSystem, wave, nullptr, flatRelief, ruptureUnit,
                                                              0.0, true, false, &historyLedger));
    }

    const bool fissuresRetained = fissureSystem.seismicLedger != nullptr &&
                                  fissureSystem.seismicLedger->fissures.size() == targetFissureCount &&
                                  fissureSystem.seismicLedger->fissures.pageCount() >= 2U;
    bool fissureCausalLinksIntact = fissuresRetained;
    if (fissuresRetained) {
        const auto& firstFissure = fissureSystem.seismicLedger->fissures.front();
        const auto& lastFissure = fissureSystem.seismicLedger->fissures.back();
        const auto firstAncestors = historyLedger.collectCausalAncestors(firstFissure.historyEventIdentifier);
        const auto lastAncestors = historyLedger.collectCausalAncestors(lastFissure.historyEventIdentifier);
        fissureCausalLinksIntact =
            firstFissure.historyEventIdentifier != invalidHistoryEventIdentifier &&
            firstFissure.causeEventIdentifier != invalidHistoryEventIdentifier && firstAncestors.size() == 1U &&
            firstAncestors[0U].eventKind == HistoryEventKind::EarthquakeRupture && lastAncestors.size() == 1U &&
            lastAncestors[0U].eventKind == HistoryEventKind::EarthquakeRupture;
    }

    // 2. Retain > 600 processed tectonic seismic event identifiers with zero eviction and O(1) deduplication.
    const auto activeGrid = world::voronoiSphere::acquireSharedVoronoiSphereGridForSubdivisionLevel(2U, radiusMeters);
    bool processedIdentifiersRetained = false;
    bool earlyEventNeverEvicted = false;
    std::size_t processedCount = 0U;
    if (activeGrid && activeGrid->totalCellCount > 0U) {
        const std::uint32_t cellCount = activeGrid->totalCellCount;
        auto activeCrustal = std::make_shared<simulation::crustalSurface::CrustalSurfaceState>();
        activeCrustal->subdivisionLevel = 2U;
        activeCrustal->mantleSubdivisionLevel = 2U;
        activeCrustal->cellCount = cellCount;
        activeCrustal->planetRadiusMeters = radiusMeters;
        activeCrustal->surfaceElevationMeters.assign(cellCount, 0.0f);
        activeCrustal->surfaceSkinTemperatureKelvin.assign(cellCount, 300.0f);
        activeCrustal->plasticDamage.assign(cellCount, 0.85f);
        activeCrustal->strainRateInvariantPerSecond.assign(cellCount, 2.0e-12f);
        for (std::uint32_t layer = 0U; layer < simulation::crustalSurface::crustalStratigraphyLayerCount; ++layer) {
            activeCrustal->layerThicknessMeters[layer].assign(cellCount, 4'500.0f);
            activeCrustal->layerPrimarySpeciesKeys[layer].assign(
                cellCount, static_cast<std::uint8_t>(simulation::thermodynamics::basaltComponent));
            activeCrustal->layerSecondarySpeciesKeys[layer].assign(cellCount, 0U);
            activeCrustal->layerSecondaryFractionBytes[layer].assign(cellCount, 0U);
        }
        auto planetary = std::make_shared<PlanetarySurfaceRelief>(buildPlanetarySurfaceRelief(
            activeGrid, radiusMeters, std::vector<double>(cellCount, 0.0), std::vector<double>(cellCount, 300.0),
            std::vector<glm::vec3>(cellCount, {0.10f, 0.10f, 0.10f}), false));
        planetary->crustalSurface = activeCrustal;
        planetary->cellPlasticDamages = activeCrustal->plasticDamage;
        SurfaceRelief highStrainRelief{.reference = makeSurfaceVoxelColumn(0.0), .planetaryCells = planetary};

        const auto& cellDirection = activeGrid->cellDirections[0U];
        const glm::dvec3 faultSite =
            glm::normalize(glm::dvec3{cellDirection.coordinateX, cellDirection.coordinateY, cellDirection.coordinateZ});
        LiveSeismicSystem catalogSystem{};
        synchronizeLiveSeismicSystem(catalogSystem, 22U, 1U, 19U, radiusMeters, gravityMetersPerSecondSquared,
                                     ExactBolideTimestamp{0, 0.0});
        // Replay in 18,000 s windows until > 620 unique tectonic events are processed (keeps test fast &
        // deterministic).
        std::int64_t windowStartSeconds = 0;
        constexpr std::int64_t windowStrideSeconds = 18'000;
        for (int windowIndex = 0; windowIndex < 20 && catalogSystem.processedTectonicEventIdentifiers.size() <
                                                          minimumProcessedIdentifierCount;
             ++windowIndex) {
            const std::int64_t windowEndSeconds = windowStartSeconds + windowStrideSeconds;
            static_cast<void>(catchUpLiveSeismicHistoryAtRegion(catalogSystem,
                                                                ExactBolideTimestamp{windowStartSeconds, 0.0},
                                                                ExactBolideTimestamp{windowEndSeconds, 0.0}, nullptr,
                                                                highStrainRelief, faultSite, 0.0, &historyLedger));
            windowStartSeconds = windowEndSeconds;
        }
        processedCount = catalogSystem.processedTectonicEventIdentifiers.size();
        processedIdentifiersRetained = processedCount >= minimumProcessedIdentifierCount &&
                                       catalogSystem.processedTectonicEventIdentifierIndex.size() == processedCount &&
                                       catalogSystem.processedTectonicEventIdentifiers.pageCount() >= 2U;

        // Clear region watermarks and replay the early interval: first event must remain deduplicated (never evicted).
        if (processedIdentifiersRetained) {
            const std::uint64_t earliestIdentifier = catalogSystem.processedTectonicEventIdentifiers.front();
            catalogSystem.caughtUpRegionRecords.clear();
            static_cast<void>(catchUpLiveSeismicHistoryAtRegion(catalogSystem, ExactBolideTimestamp{0, 0.0},
                                                                ExactBolideTimestamp{3'600, 0.0}, nullptr,
                                                                highStrainRelief, faultSite, 0.0, &historyLedger));
            earlyEventNeverEvicted = catalogSystem.processedTectonicEventIdentifiers.size() == processedCount &&
                                     catalogSystem.processedTectonicEventIdentifierIndex.contains(earliestIdentifier);
        }
    }

    std::printf("  [4G-6j-b seismic-history] fissures=%zu(pages=%zu) causalOk=%d processedIds=%zu(dedupOk=%d)\n",
                fissureSystem.seismicLedger ? fissureSystem.seismicLedger->fissures.size() : 0U,
                fissureSystem.seismicLedger ? fissureSystem.seismicLedger->fissures.pageCount() : 0U,
                fissureCausalLinksIntact ? 1 : 0, processedCount, earlyEventNeverEvicted ? 1 : 0);
    return fissuresRetained && fissureCausalLinksIntact && processedIdentifiersRetained && earlyEventNeverEvicted;
}

bool verifySeismicHistoryAtomicFailureAndSubSecondPrecision() {
    using namespace simulation::history;

    constexpr double radiusMeters = 6.371e6;
    constexpr double gravityMetersPerSecondSquared = 9.81;
    const glm::dvec3 siteDirection{0.0, 1.0, 0.0};
    const SurfaceExplorer explorer = placeSurfaceExplorer(siteDirection);
    const LocalCrustalElasticProperties elastic{};
    const SurfaceRelief flatRelief{.reference = makeSurfaceVoxelColumn(0.0)};

    const auto runInjectWithCap = [&](std::size_t ledgerCapacity, bool capFissurePayloadChannel) {
        CausalHistoryLedger boundedLedger(ledgerCapacity);
        LiveSeismicSystem system{};
        system.historyLedger = &boundedLedger;
        const ExactBolideTimestamp eventTimestamp{6'000, 0.35};
        synchronizeLiveSeismicSystem(system, 41U, 1U, 88U, radiusMeters, gravityMetersPerSecondSquared, eventTimestamp);
        if (capFissurePayloadChannel) {
            auto cappedLedger = std::make_shared<LiveSeismicLedger>();
            cappedLedger->fissures = SeismicFissureHistoryChannel(0U);
            system.seismicLedger = std::move(cappedLedger);
        }
        const SeismicWaveEvent wave = buildTectonicSeismicWaveEvent(950'001U, eventTimestamp, siteDirection,
                                                                    explorer.east, 6.4, 1'000.0, elastic, radiusMeters);
        const auto outcome = injectPhysicalNearFieldSeismicEvent(system, wave, nullptr, flatRelief, siteDirection, 0.0,
                                                                 true, false, &boundedLedger);
        const bool emptyFissures = !system.seismicLedger || system.seismicLedger->fissures.empty();
        return outcome.mandatoryWriteFailed && !outcome.historyCommitError.empty() &&
               boundedLedger.totalEventCount() == 0U && boundedLedger.nextEventIdentifier() == 1U && emptyFissures &&
               system.activeWaves.empty();
    };

    const bool parentFailRolledBack = runInjectWithCap(0U, false);
    const bool childFailRolledBack = runInjectWithCap(1U, false);
    const bool payloadFailRolledBack = runInjectWithCap(64U, true);

    // Verify sub-second ExactSeconds spacing and concrete SurfaceTile carrier on two events within the same second.
    CausalHistoryLedger fullLedger;
    LiveSeismicSystem subSecondSystem{};
    subSecondSystem.historyLedger = &fullLedger;
    const ExactBolideTimestamp earlyTimestamp{6'000, 0.15};
    const ExactBolideTimestamp lateTimestamp{6'000, 0.85};
    synchronizeLiveSeismicSystem(subSecondSystem, 42U, 1U, 89U, radiusMeters, gravityMetersPerSecondSquared,
                                 earlyTimestamp);
    const SeismicWaveEvent firstWave = buildTectonicSeismicWaveEvent(
        950'101U, earlyTimestamp, siteDirection, explorer.east, 6.3, 1'000.0, elastic, radiusMeters);
    const auto firstOutcome = injectPhysicalNearFieldSeismicEvent(subSecondSystem, firstWave, nullptr, flatRelief,
                                                                  siteDirection, 0.0, true, false, &fullLedger);
    subSecondSystem.currentTimestamp = lateTimestamp;
    const SeismicWaveEvent secondWave =
        buildTectonicSeismicWaveEvent(950'102U, lateTimestamp, glm::normalize(siteDirection + explorer.east * 0.0001),
                                      explorer.east, 6.3, 1'000.0, elastic, radiusMeters);
    const auto secondOutcome = injectPhysicalNearFieldSeismicEvent(subSecondSystem, secondWave, nullptr, flatRelief,
                                                                   siteDirection, 0.0, true, false, &fullLedger);
    const auto* quakeOne = fullLedger.findEventByIdentifier(1U);
    const auto* fissureOne = fullLedger.findEventByIdentifier(2U);
    const auto* quakeTwo = fullLedger.findEventByIdentifier(3U);
    const bool subSecondAndTileKeyPassed =
        !firstOutcome.mandatoryWriteFailed && !secondOutcome.mandatoryWriteFailed && quakeOne != nullptr &&
        fissureOne != nullptr && quakeTwo != nullptr && quakeOne->eventKind == HistoryEventKind::EarthquakeRupture &&
        fissureOne->eventKind == HistoryEventKind::FissureFormation &&
        quakeTwo->eventKind == HistoryEventKind::EarthquakeRupture &&
        quakeOne->position.exactTimeSeconds == simulation::time::ExactSeconds::fromNormalized(6'000, 3U, 20U) &&
        quakeTwo->position.exactTimeSeconds == simulation::time::ExactSeconds::fromNormalized(6'000, 17U, 20U) &&
        quakeOne->position.exactTimeSeconds < quakeTwo->position.exactTimeSeconds &&
        (quakeTwo->position.exactTimeSeconds - quakeOne->position.exactTimeSeconds) ==
            simulation::time::ExactSeconds{7U, 10U} &&
        fissureOne->carrier.carrierKind == CarrierKind::SurfaceTile && fissureOne->carrier.hasSurfaceTileKey();

    std::printf("  [4G-6o seismic-h09] parentRollback=%d childRollback=%d payloadRollback=%d subSecondTile=%d\n",
                parentFailRolledBack ? 1 : 0, childFailRolledBack ? 1 : 0, payloadFailRolledBack ? 1 : 0,
                subSecondAndTileKeyPassed ? 1 : 0);
    return parentFailRolledBack && childFailRolledBack && payloadFailRolledBack && subSecondAndTileKeyPassed;
}

} // namespace

bool checkSeismicMechanics() {
    return verifyWaveCausalityOrderingAttenuationAndScaling() &&
           verifyTectonicDeterminismAndMaterialFirstFissureMelt() && verifyStrictlyCausalSeismicFailureTiming() &&
           verifyPlumeBasesObserverIndependenceAndKostrovExpectation() && checkSeismicNewmarkRockfallAndJoltParity() &&
           checkSeismicSplashTsunamiAndLiquidEjectaConservation() && verifyUnboundedSeismicHistoryAndCausalLinks() &&
           verifySeismicHistoryAtomicFailureAndSubSecondPrecision();
}

} // namespace derivean::engine::test
