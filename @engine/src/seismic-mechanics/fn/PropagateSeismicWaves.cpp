// Cohesive seismic P/S/Rayleigh wave arrival & Berlage wavelet propagator (265 lines): computes causal hypocentral
// arrival times and C^2-displacement / C^0-acceleration ground motion for observer and near-field sites.
#include "seismic-mechanics/fn/PropagateSeismicWaves.hpp"

#include "seismic-mechanics/constant/SeismicMechanicsConstants.hpp"
#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"

#include <algorithm>
#include <cmath>
#include <glm/geometric.hpp>
#include <numbers>

namespace derivean::engine::seismicMechanics {
namespace {

struct CausalWaveletDerivatives {
    double displacement = 0.0;
    double velocity = 0.0;
    double acceleration = 0.0;
};

// Strictly causal n=2 Berlage-modulated sinusoid: zero for tau <= 0, smooth C^2 displacement / C^1 velocity / C^0
// acceleration onset at tau = 0+ (zero onset jump), finite energy decay, and exact analytical time derivatives.
[[nodiscard]] CausalWaveletDerivatives evaluateCausalSeismicWavelet(double timeSinceArrivalSeconds,
                                                                    double angularFrequencyRadiansPerSecond,
                                                                    double envelopeDecaySeconds,
                                                                    double phaseShiftRadians) noexcept {
    if (!(timeSinceArrivalSeconds > 0.0) || !(envelopeDecaySeconds > 1.0e-4)) {
        return {};
    }
    const double scaledTime = timeSinceArrivalSeconds / envelopeDecaySeconds;
    if (scaledTime > 10.0) {
        return {};
    }
    const double decay = std::exp(2.0 * (1.0 - scaledTime));
    const double envelope = scaledTime * scaledTime * decay;
    const double envelopeFirstDerivative = ((2.0 * scaledTime * (1.0 - scaledTime)) / envelopeDecaySeconds) * decay;
    const double envelopeSecondDerivative = ((2.0 * (1.0 - 4.0 * scaledTime + 2.0 * scaledTime * scaledTime)) /
                                             (envelopeDecaySeconds * envelopeDecaySeconds)) *
                                            decay;

    const double phase = angularFrequencyRadiansPerSecond * timeSinceArrivalSeconds + phaseShiftRadians;
    const double sineValue = std::sin(phase);
    const double cosineValue = std::cos(phase);
    const double carrierFirstDerivative = angularFrequencyRadiansPerSecond * cosineValue;
    const double carrierSecondDerivative =
        -(angularFrequencyRadiansPerSecond * angularFrequencyRadiansPerSecond) * sineValue;

    return CausalWaveletDerivatives{
        .displacement = envelope * sineValue,
        .velocity = envelopeFirstDerivative * sineValue + envelope * carrierFirstDerivative,
        .acceleration = envelopeSecondDerivative * sineValue + 2.0 * envelopeFirstDerivative * carrierFirstDerivative +
                        envelope * carrierSecondDerivative,
    };
}

} // namespace

SeismicWaveArrivalTimesSeconds computeSeismicWaveArrivalTimesSeconds(const SeismicWaveEvent& waveEvent,
                                                                     double epicentralDistanceMeters) noexcept {
    const double safeEpicentral = std::max(epicentralDistanceMeters, 0.0);
    const double hypocentralDistanceMeters = std::hypot(safeEpicentral, std::max(waveEvent.hypocenterDepthMeters, 0.0));
    const double safePrimarySpeed = std::max(waveEvent.primaryWaveSpeedMetersPerSecond, 500.0);
    const double safeShearSpeed = std::clamp(waveEvent.shearWaveSpeedMetersPerSecond, 300.0, 0.99 * safePrimarySpeed);
    const double safeRayleighSpeed =
        std::clamp(waveEvent.rayleighWaveSpeedMetersPerSecond, 250.0, 0.99 * safeShearSpeed);
    return SeismicWaveArrivalTimesSeconds{
        .primaryWaveSeconds = hypocentralDistanceMeters / safePrimarySpeed,
        .shearWaveSeconds = hypocentralDistanceMeters / safeShearSpeed,
        .rayleighWaveSeconds = hypocentralDistanceMeters / safeRayleighSpeed,
    };
}

EpicenterNearFieldPeakMotion evaluateNearFieldEpicenterPeakMotion(const SeismicWaveEvent& waveEvent) noexcept {
    EpicenterNearFieldPeakMotion result{};
    if (!(waveEvent.seismicMomentNewtonMeters > 0.0)) {
        return result;
    }
    const double epicenterLength = glm::length(waveEvent.epicenterDirectionUnit);
    if (!(epicenterLength > 1.0e-9)) {
        return result;
    }
    const glm::dvec3 epicenterUnit = waveEvent.epicenterDirectionUnit / epicenterLength;
    const glm::dvec3 projectedStrike =
        waveEvent.strikeAxisUnit - glm::dot(waveEvent.strikeAxisUnit, epicenterUnit) * epicenterUnit;
    const glm::dvec3 reference =
        std::abs(epicenterUnit.y) < 0.9 ? glm::dvec3{0.0, 1.0, 0.0} : glm::dvec3{1.0, 0.0, 0.0};
    const glm::dvec3 chartEastUnit = glm::length(projectedStrike) > 1.0e-6
                                         ? glm::normalize(projectedStrike)
                                         : glm::normalize(glm::cross(reference, epicenterUnit));
    const glm::dvec3 chartSouthUnit = glm::cross(chartEastUnit, epicenterUnit);
    const SeismicWaveArrivalTimesSeconds arrivals = computeSeismicWaveArrivalTimesSeconds(waveEvent, 0.0);
    const double safeSourceDuration = std::clamp(waveEvent.sourceDurationSeconds, 0.20, 8.0);
    const double probeSpanSeconds = std::max(2.5 * safeSourceDuration, 2.0);
    constexpr int sampleSteps = 32;
    for (int stepIndex = 1; stepIndex <= sampleSteps; ++stepIndex) {
        const double offsetSeconds = arrivals.primaryWaveSeconds + (probeSpanSeconds * static_cast<double>(stepIndex)) /
                                                                       static_cast<double>(sampleSteps);
        const auto sample = evaluateSingleSeismicWaveMotion(
            waveEvent, surfaceBolides::advanceBolideTimestamp(waveEvent.originTimestamp, offsetSeconds), epicenterUnit,
            chartEastUnit, epicenterUnit, chartSouthUnit);
        result.peakGroundAccelerationMetersPerSecondSquared = std::max(
            result.peakGroundAccelerationMetersPerSecondSquared, sample.peakGroundAccelerationMetersPerSecondSquared);
        result.peakDynamicShearStressPascals =
            std::max(result.peakDynamicShearStressPascals, sample.dynamicShearStressPascals);
    }
    return result;
}

SeismicGroundMotionSample evaluateSingleSeismicWaveMotion(const SeismicWaveEvent& waveEvent,
                                                          const surfaceBolides::ExactBolideTimestamp& currentTimestamp,
                                                          const glm::dvec3& observerDirectionUnit,
                                                          const glm::dvec3& chartEastUnit,
                                                          const glm::dvec3& chartUpUnit,
                                                          const glm::dvec3& chartSouthUnit) noexcept {
    SeismicGroundMotionSample sample{};
    const double elapsedSeconds =
        surfaceBolides::bolideTimestampDifferenceSeconds(currentTimestamp, waveEvent.originTimestamp);
    if (!(elapsedSeconds > 0.0) || elapsedSeconds > waveEvent.maximumPropagationLifetimeSeconds ||
        !(waveEvent.seismicMomentNewtonMeters > 0.0)) {
        return sample;
    }

    const double observerLength = glm::length(observerDirectionUnit);
    const double epicenterLength = glm::length(waveEvent.epicenterDirectionUnit);
    if (!(observerLength > 1.0e-9) || !(epicenterLength > 1.0e-9)) {
        return sample;
    }
    const glm::dvec3 observerUnit = observerDirectionUnit / observerLength;
    const glm::dvec3 epicenterUnit = waveEvent.epicenterDirectionUnit / epicenterLength;
    const double planetRadiusMeters = std::max(waveEvent.planetRadiusMeters, 10'000.0);
    const double epicentralAngleRadians = std::acos(std::clamp(glm::dot(observerUnit, epicenterUnit), -1.0, 1.0));
    const double epicentralDistanceMeters = planetRadiusMeters * epicentralAngleRadians;
    const double hypocentralDistanceMeters =
        std::hypot(epicentralDistanceMeters, std::max(waveEvent.hypocenterDepthMeters, 5.0));

    const SeismicWaveArrivalTimesSeconds arrivals =
        computeSeismicWaveArrivalTimesSeconds(waveEvent, epicentralDistanceMeters);
    sample.primaryWaveArrived = elapsedSeconds >= arrivals.primaryWaveSeconds;
    sample.shearWaveArrived = elapsedSeconds >= arrivals.shearWaveSeconds;
    sample.rayleighWaveArrived = elapsedSeconds >= arrivals.rayleighWaveSeconds;
    if (!sample.primaryWaveArrived) {
        return sample;
    }

    // Radial propagation axis along tangent plane away from epicenter + transverse horizontal axis.
    glm::dvec3 radialTangentWorld = observerUnit - glm::dot(observerUnit, epicenterUnit) * epicenterUnit;
    const double radialTangentLength = glm::length(radialTangentWorld);
    if (radialTangentLength > 1.0e-9) {
        radialTangentWorld = -glm::normalize(epicenterUnit - glm::dot(epicenterUnit, observerUnit) * observerUnit);
    } else {
        radialTangentWorld = chartEastUnit;
    }
    const glm::dvec3 transverseWorld = glm::normalize(glm::cross(observerUnit, radialTangentWorld));
    const glm::dvec3 radialChart{glm::dot(radialTangentWorld, chartEastUnit), glm::dot(radialTangentWorld, chartUpUnit),
                                 glm::dot(radialTangentWorld, chartSouthUnit)};
    const glm::dvec3 transverseChart{glm::dot(transverseWorld, chartEastUnit), glm::dot(transverseWorld, chartUpUnit),
                                     glm::dot(transverseWorld, chartSouthUnit)};
    const glm::dvec3 verticalChart{0.0, 1.0, 0.0};

    // Far-field Aki & Richards (2002) body-wave displacement scale: u_0 ~ M0 / (4 * pi * rho * c^3 * r * tau_s).
    const double safeDensity = std::max(waveEvent.crustDensityKilogramsPerCubicMeter, 1000.0);
    const double safeSourceDuration = std::clamp(waveEvent.sourceDurationSeconds, 0.20, 8.0);
    const double dominantFrequency = std::clamp(waveEvent.dominantFrequencyHertz, 0.5, 12.0);
    const double angularFrequency = 2.0 * std::numbers::pi * dominantFrequency;
    const double referenceNearFieldRadiusMeters = std::max(0.5 * waveEvent.faultLengthMeters, 25.0);
    const double effectiveBodyDistanceMeters = std::max(hypocentralDistanceMeters, referenceNearFieldRadiusMeters);
    const double effectiveSurfaceDistanceMeters = std::max(epicentralDistanceMeters, referenceNearFieldRadiusMeters);
    const double incidenceSine = std::clamp(
        std::max(waveEvent.hypocenterDepthMeters, 5.0) / std::max(hypocentralDistanceMeters, 5.0), 0.12, 1.0);
    const double incidenceCosine = std::sqrt(std::max(0.0, 1.0 - incidenceSine * incidenceSine));

    const auto accumulatePolarizedWave = [&](double amplitudeMeters, const glm::dvec3& polarizationChart,
                                             const CausalWaveletDerivatives& wavelet) noexcept {
        sample.displacementChartMeters += polarizationChart * (amplitudeMeters * wavelet.displacement);
        sample.velocityChartMetersPerSecond += polarizationChart * (amplitudeMeters * wavelet.velocity);
        sample.accelerationChartMetersPerSecondSquared += polarizationChart * (amplitudeMeters * wavelet.acceleration);
    };

    // 1. Primary (compressional P) wave: fastest arrival, 1/r spherical spreading, longitudinal polarization.
    if (sample.primaryWaveArrived) {
        const double speedPrimary = std::max(waveEvent.primaryWaveSpeedMetersPerSecond, 500.0);
        const double anelasticDecay = std::exp(-std::numbers::pi * dominantFrequency * arrivals.primaryWaveSeconds /
                                               std::max(waveEvent.qualityFactorPrimary, 20.0));
        const double rawAmplitude = (0.52 * waveEvent.seismicMomentNewtonMeters) /
                                    (4.0 * std::numbers::pi * safeDensity * speedPrimary * speedPrimary * speedPrimary *
                                     effectiveBodyDistanceMeters * safeSourceDuration);
        const double amplitudeMeters = std::min(rawAmplitude * anelasticDecay, 0.45);
        const CausalWaveletDerivatives wavelet = evaluateCausalSeismicWavelet(
            elapsedSeconds - arrivals.primaryWaveSeconds, angularFrequency * 1.25, 0.55 * safeSourceDuration, 0.0);
        const glm::dvec3 polarization = glm::normalize(radialChart * incidenceCosine + verticalChart * incidenceSine);
        accumulatePolarizedWave(amplitudeMeters, polarization, wavelet);
    }

    // 2. Secondary (shear S) wave: ~1.73x slower than P, stronger transverse amplitude, 1/r spreading.
    if (sample.shearWaveArrived) {
        const double speedShear = std::max(waveEvent.shearWaveSpeedMetersPerSecond, 300.0);
        const double anelasticDecay = std::exp(-std::numbers::pi * dominantFrequency * arrivals.shearWaveSeconds /
                                               std::max(waveEvent.qualityFactorShear, 20.0));
        const double rawAmplitude = (0.63 * waveEvent.seismicMomentNewtonMeters) /
                                    (4.0 * std::numbers::pi * safeDensity * speedShear * speedShear * speedShear *
                                     effectiveBodyDistanceMeters * safeSourceDuration);
        const double amplitudeMeters = std::min(rawAmplitude * anelasticDecay, 0.75);
        const CausalWaveletDerivatives wavelet = evaluateCausalSeismicWavelet(
            elapsedSeconds - arrivals.shearWaveSeconds, angularFrequency * 0.95, 0.85 * safeSourceDuration, 0.4);
        const glm::dvec3 polarization = glm::normalize(transverseChart * 0.85 + verticalChart * 0.52);
        accumulatePolarizedWave(amplitudeMeters, polarization, wavelet);
    }

    // 3. Rayleigh surface wave: slowest, 1/sqrt(r) cylindrical spreading, retrograde elliptical radial+vertical orbit.
    if (sample.rayleighWaveArrived) {
        const double speedRayleigh = std::max(waveEvent.rayleighWaveSpeedMetersPerSecond, 250.0);
        const double rayleighFrequency = 0.65 * dominantFrequency;
        const double anelasticDecay = std::exp(-std::numbers::pi * rayleighFrequency * arrivals.rayleighWaveSeconds /
                                               std::max(waveEvent.qualityFactorRayleigh, 20.0));
        const double depthCoupling = std::exp(-waveEvent.hypocenterDepthMeters / std::max(speedRayleigh * 2.5, 400.0));
        const double geometricFactor =
            1.0 / std::sqrt(effectiveSurfaceDistanceMeters * std::max(referenceNearFieldRadiusMeters, 100.0));
        const double rawAmplitude =
            (0.45 * waveEvent.seismicMomentNewtonMeters * depthCoupling * geometricFactor) /
            (4.0 * std::numbers::pi * safeDensity * speedRayleigh * speedRayleigh * speedRayleigh * safeSourceDuration);
        const double amplitudeMeters = std::min(rawAmplitude * anelasticDecay, 0.90);
        const double rayleighAngular = 2.0 * std::numbers::pi * rayleighFrequency;
        const double rayleighDecay = 1.25 * safeSourceDuration;
        const CausalWaveletDerivatives verticalWavelet = evaluateCausalSeismicWavelet(
            elapsedSeconds - arrivals.rayleighWaveSeconds, rayleighAngular, rayleighDecay, 0.0);
        const CausalWaveletDerivatives radialWavelet = evaluateCausalSeismicWavelet(
            elapsedSeconds - arrivals.rayleighWaveSeconds, rayleighAngular, rayleighDecay, 0.5 * std::numbers::pi);
        accumulatePolarizedWave(amplitudeMeters, verticalChart, verticalWavelet);
        accumulatePolarizedWave(0.68 * amplitudeMeters, radialChart, radialWavelet);
    }

    sample.peakGroundAccelerationMetersPerSecondSquared = glm::length(sample.accelerationChartMetersPerSecondSquared);
    sample.peakGroundVelocityMetersPerSecond = glm::length(sample.velocityChartMetersPerSecond);
    sample.dynamicShearStressPascals = safeDensity * std::max(waveEvent.shearWaveSpeedMetersPerSecond, 300.0) *
                                       sample.peakGroundVelocityMetersPerSecond;
    return sample;
}

SeismicGroundMotionSample evaluateSuperposedSeismicGroundMotion(
    std::span<const SeismicWaveEvent> activeWaves, const surfaceBolides::ExactBolideTimestamp& currentTimestamp,
    const surfaceExplorer::SurfaceExplorer& explorer, double planetRadiusMeters) noexcept {
    SeismicGroundMotionSample combined{};
    if (activeWaves.empty()) {
        return combined;
    }
    const glm::dvec3 observerDirection = surfaceExplorer::surfaceGroundDirection(explorer, planetRadiusMeters);
    for (const auto& wave : activeWaves) {
        const SeismicGroundMotionSample local = evaluateSingleSeismicWaveMotion(
            wave, currentTimestamp, observerDirection, explorer.east, explorer.up, explorer.south);
        combined.displacementChartMeters += local.displacementChartMeters;
        combined.velocityChartMetersPerSecond += local.velocityChartMetersPerSecond;
        combined.accelerationChartMetersPerSecondSquared += local.accelerationChartMetersPerSecondSquared;
        combined.dynamicShearStressPascals += local.dynamicShearStressPascals;
        combined.primaryWaveArrived = combined.primaryWaveArrived || local.primaryWaveArrived;
        combined.shearWaveArrived = combined.shearWaveArrived || local.shearWaveArrived;
        combined.rayleighWaveArrived = combined.rayleighWaveArrived || local.rayleighWaveArrived;
    }
    combined.peakGroundAccelerationMetersPerSecondSquared =
        glm::length(combined.accelerationChartMetersPerSecondSquared);
    combined.peakGroundVelocityMetersPerSecond = glm::length(combined.velocityChartMetersPerSecond);
    return combined;
}

} // namespace derivean::engine::seismicMechanics
