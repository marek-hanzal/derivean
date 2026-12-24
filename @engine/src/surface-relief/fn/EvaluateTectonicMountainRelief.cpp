#include "surface-relief/fn/EvaluateTectonicMountainRelief.hpp"

#include <algorithm>
#include <cmath>
#include <glm/geometric.hpp>

namespace derivean::engine::surfaceExplorer {
namespace {

using namespace detail;
constexpr auto ramp = evaluateTectonicRamp;
constexpr auto unit = clampTectonicUnit;

struct ComponentContribution {
    double elevationMeters = 0.0;
    glm::dvec3 gradientPerMeter{0.0, 0.0, 0.0};
    double activity = 0.0;
};

struct TectonicLocalFrame {
    glm::dvec3 worldMeters{0.0, 0.0, 0.0};
    glm::dvec3 strikeAxisUnit{1.0, 0.0, 0.0};
    glm::dvec3 polarityVector{0.0, 0.0, 0.0};
    glm::dvec3 macroSlopeUnit{0.0, 0.0, 0.0};
    std::uint64_t seed = tectonicDefaultSeedSalt;
};

struct RegimeWeights {
    double submergedScale = 0.0;
    double subaerialScale = 0.0;
    double subaerialAlpine = 0.0;
    double effectiveDamage = 0.0;
    double macroGradientLength = 0.0;
    double orogen = 0.0;
    double rift = 0.0;
    double fault = 0.0;
    double shield = 0.0;
};

[[nodiscard]] ComponentContribution evaluateOrogenicFoldBelt(const TectonicLocalFrame& frame, double glacierSharpening,
                                                             double subaerialAlpine, double felsicCompetence) noexcept {
    const double sharpness = tectonicOrogenBaseRidgeSharpness + tectonicOrogenGlacierSharpnessBoost * glacierSharpening;
    const double ridgeMean = tectonicOrogenBaseRidgeMean - tectonicOrogenGlacierRidgeMeanShift * glacierSharpening;
    const auto& primary = tectonicOrogenOctaves[0U];
    const NoiseValueAndGradient baseZero =
        evaluateStrikeAlignedNoise(frame.worldMeters, primary.wavelengthMeters, primary.inverseWavelengthMeters,
                                   frame.strikeAxisUnit, frame.seed ^ primary.seedSalt);
    const NoiseValueAndGradient ridgeZero = evaluateSmoothRidge(baseZero, sharpness);
    const double centeredZero = ridgeZero.value - ridgeMean;
    const double primaryAmplitude = primary.amplitudeMeters * felsicCompetence;
    ComponentContribution output{primaryAmplitude * centeredZero, primaryAmplitude * ridgeZero.gradientPerMeter, 0.0};

    for (std::size_t index = 1U; index < tectonicOrogenOctaves.size(); ++index) {
        const auto& octave = tectonicOrogenOctaves[index];
        const double warpScale = octave.polarityWarpRatio * octave.wavelengthMeters;
        const double slopeWarp = index == 1U ? (0.16 * octave.wavelengthMeters) : 0.0;
        const glm::dvec3 position = frame.worldMeters + (warpScale * centeredZero) * frame.polarityVector +
                                    (slopeWarp * baseZero.value) * frame.macroSlopeUnit;
        NoiseValueAndGradient signal = evaluateQuinticNoiseWithGradient(
            position.x, position.y, position.z, octave.inverseWavelengthMeters, frame.seed ^ octave.seedSalt);
        const glm::dvec3 raw = signal.gradientPerMeter;
        signal.gradientPerMeter = raw + (warpScale * glm::dot(raw, frame.polarityVector)) * ridgeZero.gradientPerMeter +
                                  (slopeWarp * glm::dot(raw, frame.macroSlopeUnit)) * baseZero.gradientPerMeter;
        const NoiseValueAndGradient ridge = evaluateSmoothRidge(signal, sharpness);
        const double centered = ridge.value - ridgeMean;
        const double amplitude =
            octave.amplitudeMeters * felsicCompetence * (index == 3U ? (0.35 + 0.65 * subaerialAlpine) : 1.0);
        const double modulation = octave.modulationBase + octave.modulationGain * ridgeZero.value;
        output.elevationMeters += amplitude * modulation * centered;
        output.gradientPerMeter += amplitude * (modulation * ridge.gradientPerMeter +
                                                (octave.modulationGain * centered) * ridgeZero.gradientPerMeter);
        output.activity += index < 3U ? (0.5 * ridge.value) : 0.0;
    }
    return output;
}

[[nodiscard]] ComponentContribution evaluateSteppedScarpPair(
    const TectonicLocalFrame& frame, const TectonicSteppedScarpDescriptor& descriptor) noexcept {
    const auto evaluateStep = [](const NoiseValueAndGradient& input, double steepness) noexcept {
        const double scaled = steepness * input.value;
        const double inverseMagnitude = 1.0 / std::sqrt(1.0 + scaled * scaled);
        const double activity = inverseMagnitude * inverseMagnitude;
        return ComponentContribution{scaled * inverseMagnitude,
                                     (steepness * activity * inverseMagnitude) * input.gradientPerMeter, activity};
    };
    const NoiseValueAndGradient signalZero = evaluateStrikeAlignedNoise(
        frame.worldMeters, descriptor.primaryWavelengthMeters, descriptor.primaryInverseWavelengthMeters,
        frame.strikeAxisUnit, frame.seed ^ descriptor.primarySeedSalt);
    const ComponentContribution stepZero = evaluateStep(signalZero, descriptor.primaryStepSteepness);
    const double warpScale = descriptor.secondaryWarpRatio * descriptor.secondaryWavelengthMeters;
    const glm::dvec3 positionOne = frame.worldMeters + (warpScale * stepZero.elevationMeters) * frame.polarityVector;
    NoiseValueAndGradient signalOne = evaluateQuinticNoiseWithGradient(positionOne.x, positionOne.y, positionOne.z,
                                                                       descriptor.secondaryInverseWavelengthMeters,
                                                                       frame.seed ^ descriptor.secondarySeedSalt);
    signalOne.gradientPerMeter +=
        (warpScale * glm::dot(signalOne.gradientPerMeter, frame.polarityVector)) * stepZero.gradientPerMeter;
    ComponentContribution secondary = evaluateStep(signalOne, descriptor.secondaryStepSteepness);
    if (descriptor.secondaryRidgeWeight > 0.0) {
        const NoiseValueAndGradient ridge = evaluateSmoothRidge(signalOne, tectonicFaultShearRidgeSharpness);
        const double weight = descriptor.secondaryRidgeWeight;
        secondary.elevationMeters =
            (1.0 - weight) * secondary.elevationMeters + weight * (ridge.value - tectonicFaultShearRidgeMean);
        secondary.gradientPerMeter = (1.0 - weight) * secondary.gradientPerMeter + weight * ridge.gradientPerMeter;
    }
    const double primaryGain = descriptor.primaryAmplitudeMeters;
    const double secondaryGain = descriptor.secondaryAmplitudeMeters;
    const double tilt = descriptor.primaryTiltSlope;
    return {primaryGain * (stepZero.elevationMeters - tilt * signalZero.value) +
                secondaryGain * secondary.elevationMeters,
            primaryGain * (stepZero.gradientPerMeter - tilt * signalZero.gradientPerMeter) +
                secondaryGain * secondary.gradientPerMeter,
            std::max(stepZero.activity, descriptor.secondaryActivityWeight * secondary.activity)};
}

[[nodiscard]] RegimeWeights resolveRegimeWeights(const TectonicLandformQuery& query) noexcept {
    RegimeWeights weights{};
    const double height = query.elevationAboveWaterMeters;
    const double solidPhase = unit((1.0 - ramp(tectonicMoltenTemperatureKelvin, query.surfaceTemperatureKelvin)) *
                                   (1.0 - ramp(tectonicMoltenLiquidFraction, query.liquidMassFraction)));
    weights.submergedScale = solidPhase * ramp(tectonicSubmergedElevationMeters, height);
    weights.subaerialAlpine = ramp(tectonicSubaerialElevationMeters, height);
    weights.subaerialScale = solidPhase * weights.subaerialAlpine;
    const double envelope =
        weights.submergedScale * (tectonicSubmergedBaseAmplitudeFraction +
                                  (1.0 - tectonicSubmergedBaseAmplitudeFraction) * weights.subaerialAlpine);
    if (!(envelope > 1.0e-5)) {
        return weights;
    }
    const auto& process = query.processSample;
    const double brittle = unit(process.brittleDamage);
    const double edge = unit(process.maximumIncidentEdgeDamage);
    weights.effectiveDamage = std::max(brittle, edge);
    const double thickness = std::isfinite(query.crustalThicknessMeters) ? query.crustalThicknessMeters : 7'000.0;
    const double shearRate =
        std::isfinite(query.deviatoricShearRatePerSecond) ? std::max(0.0, query.deviatoricShearRatePerSecond) : 0.0;
    const double macroSquared = query.topographicGradientEast * query.topographicGradientEast +
                                query.topographicGradientNorth * query.topographicGradientNorth;
    weights.macroGradientLength = std::isfinite(macroSquared) && macroSquared > 1.0e-18 ? std::sqrt(macroSquared) : 0.0;
    const double macroSlope = std::max(static_cast<double>(process.macroSlopeMagnitude), weights.macroGradientLength);
    const double convergence =
        ramp(tectonicOrogenConvergencePerSecond, std::max<double>(0.0, process.signedConvergencePerSecond));
    const double support = std::max({ramp(tectonicOrogenInlandElevationMeters, height), convergence,
                                     ramp(tectonicOrogenMacroSlopeGradient, macroSlope)});
    weights.orogen = unit(ramp(tectonicOrogenCrustalThicknessMeters, thickness) * support * 0.65 +
                          ramp(tectonicOrogenHighlandElevationMeters, height) * 0.55 + convergence * 0.45) *
                     envelope;
    weights.rift = ramp(tectonicExtensionRatePerSecond, std::max<double>(0.0, -process.signedConvergencePerSecond)) *
                   ramp(tectonicExtensionDamageBounds, std::max(brittle, 0.60 * edge)) * envelope;
    weights.fault = unit(ramp(tectonicFaultDamageBounds, weights.effectiveDamage) * 0.70 +
                         ramp(tectonicShearRatePerSecond, shearRate) * 0.50) *
                    envelope;
    const double coastal =
        tectonicCoastalPlainMinimumShieldFactor +
        (1.0 - tectonicCoastalPlainMinimumShieldFactor) * ramp(tectonicCoastalPlainElevationMeters, height);
    weights.shield =
        ramp(tectonicShieldSubaerialElevationMeters, height) * solidPhase * coastal * (1.0 - weights.orogen);
    return weights;
}

} // namespace

TectonicLandformSample evaluateTectonicMountainRelief(const TectonicLandformQuery& query) noexcept {
    const double directionLengthSquared = glm::dot(query.unitDirection, query.unitDirection);
    if (!std::isfinite(query.surfaceTemperatureKelvin) || !std::isfinite(query.liquidMassFraction) ||
        !std::isfinite(query.elevationAboveWaterMeters) || !std::isfinite(query.planetRadiusMeters) ||
        !std::isfinite(directionLengthSquared) || !(query.planetRadiusMeters > 0.0) ||
        !(directionLengthSquared > 1.0e-12) ||
        query.surfaceTemperatureKelvin >= tectonicMoltenTemperatureKelvin.upperBound ||
        query.liquidMassFraction >= tectonicMoltenLiquidFraction.upperBound ||
        query.elevationAboveWaterMeters <= tectonicSubmergedElevationMeters.lowerBound) {
        return {};
    }
    const RegimeWeights weights = resolveRegimeWeights(query);
    if (!(weights.orogen > 1.0e-4 || weights.rift > 1.0e-4 || weights.fault > 1.0e-4 || weights.shield > 1.0e-4)) {
        return {};
    }

    const glm::dvec3 unitDirection = query.unitDirection * (1.0 / std::sqrt(directionLengthSquared));
    const double eastSquared = unitDirection.x * unitDirection.x + unitDirection.z * unitDirection.z;
    const glm::dvec3 eastAxis =
        eastSquared >= 1.0e-12 ? glm::dvec3{unitDirection.z, 0.0, -unitDirection.x} * (1.0 / std::sqrt(eastSquared))
                               : glm::normalize(glm::dvec3{-unitDirection.y, unitDirection.x, 0.0});
    const glm::dvec3 northAxis = glm::cross(unitDirection, eastAxis);
    const glm::dvec2 rawStrike{query.principalStrikeEast, query.principalStrikeNorth};
    const double strikeSquared = glm::dot(rawStrike, rawStrike);
    const glm::dvec2 strike = std::isfinite(strikeSquared) && strikeSquared > 1.0e-18
                                  ? rawStrike * (1.0 / std::sqrt(strikeSquared))
                                  : glm::dvec2{1.0, 0.0};
    const double inverseMacro = weights.macroGradientLength > 0.0 ? (1.0 / weights.macroGradientLength) : 0.0;
    const double polarity =
        std::isfinite(query.scarpPolarityCrossStrike) ? std::clamp(query.scarpPolarityCrossStrike, -1.0, 1.0) : 0.0;
    const TectonicLocalFrame frame{
        unitDirection * std::max(query.planetRadiusMeters, tectonicMinimumPlanetRadiusMeters),
        eastAxis * strike.x + northAxis * strike.y, (eastAxis * strike.y - northAxis * strike.x) * polarity,
        (eastAxis * query.topographicGradientEast + northAxis * query.topographicGradientNorth) * inverseMacro,
        query.planetSeed != 0U ? query.planetSeed : tectonicDefaultSeedSalt};

    double totalElevation = 0.0;
    glm::dvec3 totalGradient{0.0, 0.0, 0.0};
    const auto accumulate = [&](double weight, const ComponentContribution& contribution) noexcept {
        totalElevation += weight * contribution.elevationMeters;
        totalGradient += weight * contribution.gradientPerMeter;
        return contribution.activity;
    };
    const auto accumulateScarp = [&](double weight, const TectonicSteppedScarpDescriptor& descriptor) noexcept {
        return weight > 1.0e-4 ? accumulate(weight, evaluateSteppedScarpPair(frame, descriptor)) : 0.0;
    };
    const auto& process = query.processSample;
    double alpineCrest = 0.0;
    if (weights.orogen > 1.0e-4) {
        alpineCrest =
            accumulate(weights.orogen,
                       evaluateOrogenicFoldBelt(
                           frame, ramp(tectonicGlacierSharpeningFraction, unit(process.equilibriumGlacierFraction)),
                           weights.subaerialAlpine, 0.78 + 0.22 * unit(process.felsicSilicateFraction)));
    }
    const double riftWall = accumulateScarp(weights.rift, tectonicRiftScarpDescriptor);
    const double faultWall = accumulateScarp(weights.fault, tectonicFaultScarpDescriptor);
    if (weights.shield > 1.0e-4) {
        for (std::size_t octave = 0U; octave < tectonicShieldInverseWavelengthsMeters.size(); ++octave) {
            const NoiseValueAndGradient noise = evaluateQuinticNoiseWithGradient(
                frame.worldMeters.x, frame.worldMeters.y, frame.worldMeters.z,
                tectonicShieldInverseWavelengthsMeters[octave], frame.seed ^ tectonicShieldSeedSalts[octave]);
            const double amplitude = weights.shield * tectonicShieldAmplitudesMeters[octave];
            totalElevation += amplitude * noise.value;
            totalGradient += amplitude * noise.gradientPerMeter;
        }
    }

    const glm::dvec2 gradient{glm::dot(totalGradient, eastAxis), glm::dot(totalGradient, northAxis)};
    const double slope = std::sqrt(glm::dot(gradient, gradient));
    const double steepFace = ramp(tectonicSteepFaceSlopeBounds, slope);
    const double crestExposure = weights.orogen * ramp(tectonicCrestActivityBounds, alpineCrest);
    const double faultExposure = weights.fault * faultWall;
    const double lowerApron = 1.0 - ramp(tectonicLowerApronElevationMeters, totalElevation);
    const double flankSlope =
        ramp(tectonicFlankLowerSlopeBounds, slope) * (1.0 - 0.55 * ramp(tectonicFlankUpperSlopeBounds, slope));
    const double bedrock = std::max({steepFace * 0.92, crestExposure * 0.80, faultExposure * 0.85,
                                     0.55 * steepFace + 0.45 * std::max(crestExposure, faultExposure)});
    const double talus = flankSlope * (0.45 + 0.55 * lowerApron) * (0.45 + 0.55 * weights.effectiveDamage) +
                         0.55 * std::max(faultExposure, weights.rift * riftWall) * (0.35 + 0.65 * lowerApron);
    const double breccia = std::max(weights.fault * (0.30 + 0.70 * faultWall), 0.55 * weights.rift * riftWall) *
                           (0.45 + 0.55 * ramp(tectonicDamageBrecciaBounds, weights.effectiveDamage));
    return {totalElevation, gradient, static_cast<float>(unit(bedrock * weights.submergedScale)),
            static_cast<float>(unit(talus * weights.subaerialScale)),
            static_cast<float>(unit(breccia * weights.submergedScale))};
}

} // namespace derivean::engine::surfaceExplorer
