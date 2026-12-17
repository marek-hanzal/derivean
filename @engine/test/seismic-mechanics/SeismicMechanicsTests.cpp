#include "seismic-mechanics/SeismicMechanicsTests.hpp"

#include "crustal-surface/schema/CrustalSurfaceState.hpp"
#include "seismic-mechanics/constant/SeismicMechanicsConstants.hpp"
#include "seismic-mechanics/fn/AdvanceLiveSeismicSystem.hpp"
#include "seismic-mechanics/fn/EvaluateCrustalElasticProperties.hpp"
#include "seismic-mechanics/fn/EvaluateLiveSeismicLedger.hpp"
#include "seismic-mechanics/fn/GenerateSeismicEvents.hpp"
#include "seismic-mechanics/fn/PropagateSeismicWaves.hpp"
#include "seismic-mechanics/fn/TriggerCoseismicFissureAndRockfall.hpp"
#include "surface-bolides/schema/ExactBolideTimestamp.hpp"
#include "surface-relief/fn/EvaluateSurfaceRelief.hpp"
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

    std::printf("  [seismic-waves] Mw=%.2f bolideMw=%.2f tP/tS/tR=(%.2f/%.2f/%.2f s) causal=%d "
                "pga3km=%.4f pga12km=%.4f m/s^2\n",
                recomputedMagnitude, bolideWave.momentMagnitude, arrivals.primaryWaveSeconds, arrivals.shearWaveSeconds,
                arrivals.rayleighWaveSeconds, strictCausality ? 1 : 0, peakNear, peakFar);
    return kanamoriExact && bolideCouplingValid && arrivalOrderingValid && strictCausality && wavePhasesValid &&
           attenuationValid;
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
    coldLedger->fissures.push_back(coldFissure);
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
    hotLedger->fissures.push_back(hotFissure);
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

} // namespace

bool checkSeismicMechanics() {
    return verifyWaveCausalityOrderingAttenuationAndScaling() &&
           verifyTectonicDeterminismAndMaterialFirstFissureMelt() && checkSeismicNewmarkRockfallAndJoltParity() &&
           checkSeismicSplashTsunamiAndLiquidEjectaConservation();
}

} // namespace derivean::engine::test
