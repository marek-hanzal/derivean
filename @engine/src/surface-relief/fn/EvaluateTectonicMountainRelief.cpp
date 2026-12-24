#include "surface-relief/fn/EvaluateTectonicMountainRelief.hpp"
#include "surface-relief/fn/InternalTectonicReliefComponents.hpp"

#include <algorithm>
#include <cmath>
#include <glm/geometric.hpp>

namespace derivean::engine::surfaceExplorer {
namespace {

using namespace detail;
constexpr auto ramp = evaluateTectonicRamp;
constexpr auto unit = clampTectonicUnit;

struct RegimeWeights {
    double submergedScale = 0.0;
    double subaerialScale = 0.0;
    double subaerialAlpine = 0.0;
    double effectiveDamage = 0.0;
    double macroGradientSquared = 0.0;
    double orogen = 0.0;
    double rift = 0.0;
    double fault = 0.0;
    double shield = 0.0;
};

[[nodiscard]] RegimeWeights resolveRegimeWeights(const TectonicLandformQuery& query) noexcept {
    RegimeWeights weights{};
    const double waterHeight = query.elevationAboveWaterMeters;
    const double topographicHeight = query.macroElevationMeters;
    const double solidPhase = unit((1.0 - ramp(tectonicMoltenTemperatureKelvin, query.surfaceTemperatureKelvin)) *
                                   (1.0 - ramp(tectonicMoltenLiquidFraction, query.liquidMassFraction)));
    weights.submergedScale = solidPhase * ramp(tectonicSubmergedElevationMeters, waterHeight);
    weights.subaerialAlpine = ramp(tectonicSubaerialElevationMeters, waterHeight);
    weights.subaerialScale = solidPhase * weights.subaerialAlpine;
    const double envelope =
        weights.submergedScale * (tectonicSubmergedBaseAmplitudeFraction +
                                  (1.0 - tectonicSubmergedBaseAmplitudeFraction) * weights.subaerialAlpine);
    if (!(envelope > 0.0)) {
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
    weights.macroGradientSquared = std::isfinite(macroSquared) ? macroSquared : 0.0;
    const double safeMacroSlope = std::isfinite(process.macroSlopeMagnitude)
                                      ? std::max(0.0, static_cast<double>(process.macroSlopeMagnitude))
                                      : 0.0;
    const double reliefSlope = std::isfinite(process.topographicReliefSlope)
                                   ? std::max(0.0, static_cast<double>(process.topographicReliefSlope))
                                   : 0.0;
    const double macroSlope = std::max({safeMacroSlope, reliefSlope, std::sqrt(weights.macroGradientSquared)});
    const double thickening = ramp(tectonicOrogenCrustalThicknessMeters, thickness);
    const double convergence =
        ramp(tectonicOrogenConvergencePerSecond, std::max<double>(0.0, process.signedConvergencePerSecond));
    const double extension =
        ramp(tectonicExtensionRatePerSecond, std::max<double>(0.0, -process.signedConvergencePerSecond));
    const double damageShear = std::max(ramp(tectonicOrogenDamageBounds, weights.effectiveDamage),
                                        ramp(tectonicShearRatePerSecond, shearRate)) *
                               (1.0 - 0.85 * extension);
    const double macroSlopeFactor = ramp(tectonicOrogenMacroSlopeGradient, macroSlope);
    const double highlandFactor = ramp(tectonicOrogenHighlandElevationMeters, topographicHeight);
    const double alpineCordillera = ramp(tectonicAlpineCordilleraElevationMeters, topographicHeight) * thickening;
    const double activeTectonicOrReliefContext =
        std::max({convergence, macroSlopeFactor, damageShear, alpineCordillera});
    const double highlandBoost = highlandFactor * activeTectonicOrReliefContext;
    const double damageUpliftContext = std::max(activeTectonicOrReliefContext, highlandFactor);
    weights.orogen = unit(thickening * activeTectonicOrReliefContext * 0.85 + convergence * 0.55 +
                          damageShear * damageUpliftContext * 0.55 + macroSlopeFactor * 0.48 + alpineCordillera * 0.52 +
                          highlandBoost * 0.35) *
                     envelope;
    weights.rift = extension * ramp(tectonicExtensionDamageBounds, std::max(brittle, 0.60 * edge)) * envelope;
    weights.fault = unit(ramp(tectonicFaultDamageBounds, weights.effectiveDamage) * 0.70 +
                         ramp(tectonicShearRatePerSecond, shearRate) * 0.50) *
                    envelope;
    const double coastal =
        tectonicCoastalPlainMinimumShieldFactor +
        (1.0 - tectonicCoastalPlainMinimumShieldFactor) * ramp(tectonicCoastalPlainElevationMeters, waterHeight);
    weights.shield =
        ramp(tectonicShieldSubaerialElevationMeters, waterHeight) * solidPhase * coastal * (1.0 - weights.orogen);
    return weights;
}

} // namespace

TectonicLandformSample evaluateTectonicMountainRelief(const TectonicLandformQuery& query) noexcept {
    const double directionLengthSquared = glm::dot(query.unitDirection, query.unitDirection);
    if (!std::isfinite(query.surfaceTemperatureKelvin) || !std::isfinite(query.liquidMassFraction) ||
        !std::isfinite(query.macroElevationMeters) || !std::isfinite(query.elevationAboveWaterMeters) ||
        !std::isfinite(query.planetRadiusMeters) || !std::isfinite(directionLengthSquared) ||
        !(query.planetRadiusMeters > 0.0) || !(directionLengthSquared > 1.0e-12) ||
        query.surfaceTemperatureKelvin >= tectonicMoltenTemperatureKelvin.upperBound ||
        query.liquidMassFraction >= tectonicMoltenLiquidFraction.upperBound ||
        query.elevationAboveWaterMeters <= tectonicSubmergedElevationMeters.lowerBound) {
        return {};
    }
    const RegimeWeights weights = resolveRegimeWeights(query);
    if (!(weights.orogen > 0.0 || weights.rift > 0.0 || weights.fault > 0.0 || weights.shield > 0.0)) {
        return {};
    }

    const double radiusMeters = std::max(query.planetRadiusMeters, tectonicMinimumPlanetRadiusMeters);
    const SphericalTangentFrame tangentFrame = buildSharedSphericalTangentFrame(query.unitDirection, radiusMeters);
    const SphericalTangentVector worldPoint{tangentFrame.normalUnit * radiusMeters, tangentFrame.eastUnit,
                                            tangentFrame.northUnit};
    const glm::dvec2 rawStrike{query.principalStrikeEast, query.principalStrikeNorth};
    const double strikeSquared = glm::dot(rawStrike, rawStrike);
    const glm::dvec2 strike = std::isfinite(strikeSquared) && strikeSquared > 1.0e-18
                                  ? rawStrike * (1.0 / std::sqrt(strikeSquared))
                                  : glm::dvec2{1.0, 0.0};
    const double rawCoherence =
        std::isfinite(query.principalStrikeCoherence) ? unit(query.principalStrikeCoherence) : 1.0;
    const double coherenceGate = ramp(tectonicStrikeCoherenceBounds, rawCoherence);
    const double effectiveCoherence = coherenceGate * tangentFrame.polarDirectionGate;
    const glm::dvec2 effectiveCoherenceGradient{0.0, coherenceGate * tangentFrame.polarDirectionGateNorthSlope};
    const double polarity =
        std::isfinite(query.scarpPolarityCrossStrike) ? std::clamp(query.scarpPolarityCrossStrike, -1.0, 1.0) : 0.0;
    const SphericalTangentVector crossStrikeBase = tangentFrame.tangentVector(strike.y, -strike.x);
    const double polarityScale = polarity * effectiveCoherence;
    const glm::dvec2 polarityScaleGradient = polarity * effectiveCoherenceGradient;
    const SphericalTangentVector polarityVector{
        polarityScale * crossStrikeBase.value,
        polarityScale * crossStrikeBase.eastDerivative + polarityScaleGradient.x * crossStrikeBase.value,
        polarityScale * crossStrikeBase.northDerivative + polarityScaleGradient.y * crossStrikeBase.value};
    const double inverseRegularizedMacro =
        1.0 / std::sqrt(weights.macroGradientSquared + tectonicMacroSlopeRegularizationSquared);
    const double safeGradientEast = std::isfinite(query.topographicGradientEast) ? query.topographicGradientEast : 0.0;
    const double safeGradientNorth =
        std::isfinite(query.topographicGradientNorth) ? query.topographicGradientNorth : 0.0;
    const TectonicLocalFrame frame{worldPoint,
                                   tangentFrame.tangentVector(strike.x, strike.y),
                                   polarityVector,
                                   tangentFrame.polarGatedTangentVector(safeGradientEast * inverseRegularizedMacro,
                                                                        safeGradientNorth * inverseRegularizedMacro),
                                   effectiveCoherence,
                                   effectiveCoherenceGradient,
                                   query.planetSeed != 0U ? query.planetSeed : tectonicDefaultSeedSalt};

    double totalElevation = 0.0;
    glm::dvec2 totalGradient{0.0, 0.0};
    const auto accumulate = [&](double weight, const TectonicComponentContribution& contribution) noexcept {
        totalElevation += weight * contribution.elevationMeters;
        totalGradient += weight * contribution.gradientEastNorth;
        return contribution.activity;
    };
    const auto accumulateScarp = [&](double weight, const TectonicSteppedScarpDescriptor& descriptor) noexcept {
        return weight > 0.0 ? accumulate(weight, evaluateSteppedScarpPair(frame, descriptor)) : 0.0;
    };
    const auto& process = query.processSample;
    const double felsicCompetence = 0.78 + 0.22 * unit(process.felsicSilicateFraction);
    double alpineCrest = 0.0;
    if (weights.orogen > 0.0) {
        alpineCrest =
            accumulate(weights.orogen,
                       evaluateOrogenicFoldBelt(
                           frame, ramp(tectonicGlacierSharpeningFraction, unit(process.equilibriumGlacierFraction)),
                           weights.subaerialAlpine, felsicCompetence));
    }
    const double riftWall = accumulateScarp(weights.rift, tectonicRiftScarpDescriptor);
    const double faultWall = accumulateScarp(weights.fault, tectonicFaultScarpDescriptor);
    const double cragGate =
        std::max(ramp(tectonicCragOrogenGateBounds, weights.orogen), ramp(tectonicCragFaultGateBounds, weights.fault)) *
        weights.subaerialScale;
    if (cragGate > 0.0) {
        const double cragAmplitude = tectonicCragAmplitudeMeters * cragGate * felsicCompetence *
                                     (0.55 + 0.45 * std::max(weights.orogen, weights.fault));
        const double cragActivity = accumulate(1.0, evaluateAngularRockCrags(worldPoint, cragAmplitude, frame.seed));
        alpineCrest = std::max(alpineCrest, cragGate * cragActivity);
    }
    if (weights.shield > 0.0) {
        for (std::size_t octave = 0U; octave < tectonicShieldInverseWavelengthsMeters.size(); ++octave) {
            const ScalarTangentGradient noise =
                evaluateProjectedQuinticNoise(worldPoint, tectonicShieldInverseWavelengthsMeters[octave],
                                              frame.seed ^ tectonicShieldSeedSalts[octave]);
            const double amplitude = weights.shield * tectonicShieldAmplitudesMeters[octave];
            totalElevation += amplitude * noise.value;
            totalGradient += amplitude * noise.gradientEastNorth;
        }
    }

    const double slope = std::sqrt(glm::dot(totalGradient, totalGradient));
    const double steepFace = ramp(tectonicSteepFaceSlopeBounds, slope);
    const double crestExposure =
        weights.orogen * ramp(tectonicCrestActivityBounds, alpineCrest) * ramp(tectonicCrestSlopeGateBounds, slope);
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
    return {totalElevation, totalGradient, static_cast<float>(unit(bedrock * weights.submergedScale)),
            static_cast<float>(unit(talus * weights.subaerialScale)),
            static_cast<float>(unit(breccia * weights.submergedScale))};
}

} // namespace derivean::engine::surfaceExplorer
