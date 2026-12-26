#include "surface-relief/fn/EvaluateTectonicMountainRelief.hpp"
#include "surface-relief/fn/EvaluateVegetatedHillslopeRelief.hpp"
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
    double macroGradientLength = 0.0;
    double orogen = 0.0;
    double rift = 0.0;
    double fault = 0.0;
    double shield = 0.0;
    double rockyShieldMicro = 0.0;
    double rockyShieldCrag = 0.0;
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
    const auto sanitizePositive = [](double value) noexcept {
        return std::isfinite(value) ? std::max(0.0, value) : 0.0;
    };
    const double thickness = std::isfinite(query.crustalThicknessMeters) ? query.crustalThicknessMeters : 7'000.0;
    const double shearRate = sanitizePositive(query.deviatoricShearRatePerSecond);
    const double macroSquared = query.topographicGradientEast * query.topographicGradientEast +
                                query.topographicGradientNorth * query.topographicGradientNorth;
    weights.macroGradientSquared = std::isfinite(macroSquared) ? macroSquared : 0.0;
    weights.macroGradientLength = std::sqrt(weights.macroGradientSquared);
    const double macroSlope = std::max({sanitizePositive(process.macroSlopeMagnitude),
                                        sanitizePositive(process.topographicReliefSlope), weights.macroGradientLength});
    const double laplacianPerMeter = std::isfinite(process.topographicLaplacianPerMeter)
                                         ? static_cast<double>(process.topographicLaplacianPerMeter)
                                         : 0.0;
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
    const double convexMassifContext = ramp(tectonicConvexMassifLaplacianPerMeter, std::max(0.0, -laplacianPerMeter));
    const double alpineCordillera = ramp(tectonicAlpineCordilleraElevationMeters, topographicHeight) * thickening;
    const double thickenedHighlandSlope = thickening * ramp(tectonicOrogenThickenedElevationMeters, topographicHeight) *
                                          ramp(tectonicHighlandOrogenSlopeGradient, macroSlope);
    const double activeOrUplifted = std::max({convergence, highlandFactor, convexMassifContext, macroSlopeFactor});
    const double gatedDamageShear = damageShear * activeOrUplifted;
    const double activeTectonicOrReliefContext = std::max({convergence, macroSlopeFactor, convexMassifContext,
                                                           thickenedHighlandSlope, gatedDamageShear, alpineCordillera});
    const double highlandBoost = highlandFactor * activeTectonicOrReliefContext;
    const double gatedMacroSlope =
        macroSlopeFactor * (0.20 + 0.80 * std::max({thickening, highlandFactor, convexMassifContext})) * 0.55;
    weights.orogen = unit(thickening * activeTectonicOrReliefContext * 0.85 + convergence * 0.55 +
                          gatedDamageShear * 0.55 + gatedMacroSlope + convexMassifContext * 0.45 +
                          thickenedHighlandSlope * 0.55 + alpineCordillera * 0.52 + highlandBoost * 0.35) *
                     envelope;
    weights.rift = extension > 0.0
                       ? (extension * ramp(tectonicExtensionDamageBounds, std::max(brittle, 0.60 * edge)) * envelope)
                       : 0.0;
    weights.fault = unit(ramp(tectonicFaultDamageBounds, weights.effectiveDamage) * 0.70 +
                         ramp(tectonicShearRatePerSecond, shearRate) * 0.50) *
                    envelope;
    if (weights.orogen < 1.0) {
        const double coastal =
            tectonicCoastalPlainMinimumShieldFactor +
            (1.0 - tectonicCoastalPlainMinimumShieldFactor) * ramp(tectonicCoastalPlainElevationMeters, waterHeight);
        weights.shield = ramp(tectonicShieldSubaerialElevationMeters, waterHeight) * solidPhase * coastal *
                         (1.0 - ramp(tectonicPlayaSuppressionBounds, unit(process.closedBasinEvaporiteIndex))) *
                         (1.0 - weights.orogen);
        if (weights.shield > 0.0) {
            weights.rockyShieldMicro =
                weights.shield * ramp(tectonicRockyShieldElevationMeters, waterHeight) *
                (1.0 - ramp(tectonicShieldSandBurialBounds, unit(process.sandAccumulationPotential))) *
                (1.0 - ramp(tectonicConcaveBasinLaplacianPerMeter, std::max(0.0, laplacianPerMeter)));
            weights.rockyShieldCrag = weights.rockyShieldMicro * weights.subaerialScale *
                                      std::max(ramp(tectonicRockyShieldCragDamageBounds, weights.effectiveDamage),
                                               ramp(tectonicRockyShieldCragSlopeBounds, macroSlope));
        }
    }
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

    const TectonicLocalFrame frame = buildTectonicLocalFrame(query, weights.macroGradientSquared);
    const SphericalTangentVector& worldPoint = frame.worldPoint;

    double totalElevation = 0.0;
    double basinFloorOffsetMeters = 0.0;
    glm::dvec2 basinFloorOffsetGradient{0.0, 0.0};
    glm::dvec2 totalGradient{0.0, 0.0};
    const auto accumulate = [&](double weight, const TectonicComponentContribution& contribution) noexcept {
        totalElevation += weight * contribution.elevationMeters;
        basinFloorOffsetMeters += weight * contribution.basinFloorOffsetMeters;
        basinFloorOffsetGradient += weight * contribution.basinFloorOffsetGradientEastNorth;
        totalGradient += weight * contribution.gradientEastNorth;
        return contribution.activity;
    };
    const auto& process = query.processSample;
    const VegetatedHillslopeSmoothingContext hillslope =
        evaluateVegetatedHillslopeSmoothingContext(process, 0.0, weights.macroGradientLength);
    const double felsicCompetence = 0.78 + 0.22 * unit(process.felsicSilicateFraction);
    double alpineCrest = 0.0;
    ScalarTangentGradient orogenMassifMask{};
    if (weights.orogen > 0.0) {
        const TectonicComponentContribution orogen = evaluateOrogenicFoldBelt(
            frame, ramp(tectonicGlacierSharpeningFraction, unit(process.equilibriumGlacierFraction)),
            weights.subaerialAlpine, felsicCompetence, evaluateBiotCrustalWavelengthScale(query.crustalThicknessMeters),
            evaluateRegionalProvinceAmplitudeScale(worldPoint, frame.seed), hillslope);
        alpineCrest = accumulate(weights.orogen, orogen);
        orogenMassifMask = orogen.activityMask;
    }
    const double riftWall = weights.rift > 0.0
                                ? accumulate(weights.rift, evaluateSteppedScarpPair(frame, tectonicRiftScarpDescriptor,
                                                                                    hillslope.secondaryScarpRetention))
                                : 0.0;
    double faultWall = 0.0;
    ScalarTangentGradient faultScarpMask{};
    if (weights.fault > 0.0) {
        const TectonicComponentContribution fault =
            evaluateSteppedScarpPair(frame, tectonicFaultScarpDescriptor, hillslope.secondaryScarpRetention);
        faultWall = accumulate(weights.fault, fault);
        faultScarpMask = fault.activityMask;
    }
    const double orogenCragScale = ramp(tectonicCragOrogenGateBounds, weights.orogen) * weights.subaerialScale;
    const double faultCragScale = ramp(tectonicCragFaultGateBounds, weights.fault) * weights.subaerialScale;
    const double orogenCragValue = orogenCragScale * orogenMassifMask.value;
    const double faultCragValue = faultCragScale * faultScarpMask.value;
    const double cragMaskValue = 1.0 - (1.0 - orogenCragValue) * (1.0 - faultCragValue);
    const bool smoothSoil = hillslope.soilMantleSmoothingWeight > 0.0;
    glm::dvec2 cragMaskGradient{0.0, 0.0};
    if (cragMaskValue > 0.0) {
        cragMaskGradient = (1.0 - faultCragValue) * (orogenCragScale * orogenMassifMask.gradientEastNorth) +
                           (1.0 - orogenCragValue) * (faultCragScale * faultScarpMask.gradientEastNorth);
        const double intensityScale = felsicCompetence * (0.55 + 0.45 * std::max(weights.orogen, weights.fault));
        const double cragRetentionValue =
            smoothSoil ? (hillslope.rockCragRetention + (1.0 - hillslope.rockCragRetention) * faultCragValue) : 1.0;
        const glm::dvec2 cragRetentionGradient =
            smoothSoil ? (((1.0 - hillslope.rockCragRetention) * faultCragScale) * faultScarpMask.gradientEastNorth)
                       : glm::dvec2{0.0, 0.0};
        const double effectiveMaskValue = cragMaskValue * cragRetentionValue;
        const glm::dvec2 effectiveMaskGradient =
            cragMaskValue * cragRetentionGradient + cragRetentionValue * cragMaskGradient;
        const TectonicRampValueAndSlope secondaryRibRamp =
            evaluateTectonicRampWithSlope(tectonicSecondaryCragMaskBounds, cragMaskValue);
        const TectonicComponentContribution crag = evaluateAngularRockCrags(
            frame, tectonicCragAmplitudeMeters * intensityScale, tectonicSecondaryCragAmplitudeMeters * intensityScale,
            secondaryRibRamp.value, secondaryRibRamp.slope * cragMaskGradient);
        totalElevation += effectiveMaskValue * crag.elevationMeters;
        totalGradient += effectiveMaskValue * crag.gradientEastNorth + crag.elevationMeters * effectiveMaskGradient;
        alpineCrest = std::max(alpineCrest, effectiveMaskValue * crag.activity);
    }
    if (weights.rockyShieldCrag > 0.0 && cragMaskValue < 1.0) {
        const double shieldBlend = 1.0 - cragMaskValue;
        const double shieldCragAmplitude = weights.rockyShieldCrag * tectonicRockyShieldCragAmplitudeMeters *
                                           felsicCompetence * (smoothSoil ? hillslope.rockyShieldMicroRetention : 1.0);
        if (shieldCragAmplitude > 0.0) {
            const auto shieldRib =
                evaluateSecondaryStrikeFracturedCragRib(frame, ScalarTangentGradient{}, shieldCragAmplitude);
            totalElevation += shieldBlend * shieldRib.elevationMeters;
            totalGradient += shieldBlend * shieldRib.gradientEastNorth - shieldRib.elevationMeters * cragMaskGradient;
        }
    }
    if (weights.shield > 0.0) {
        const double effectiveRockyShieldMicro =
            smoothSoil ? (weights.rockyShieldMicro * hillslope.rockyShieldMicroRetention) : weights.rockyShieldMicro;
        const std::size_t activeShieldOctaves = effectiveRockyShieldMicro > 0.0 ? 4U : 2U;
        for (std::size_t octave = 0U; octave < activeShieldOctaves; ++octave) {
            const auto noise = evaluateProjectedQuinticNoise(worldPoint, tectonicShieldInverseWavelengthsMeters[octave],
                                                             frame.seed ^ tectonicShieldSeedSalts[octave]);
            const double amplitude =
                (octave < 2U ? weights.shield : effectiveRockyShieldMicro) * tectonicShieldAmplitudesMeters[octave];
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
    return {totalElevation,
            basinFloorOffsetMeters,
            basinFloorOffsetGradient,
            totalGradient,
            static_cast<float>(unit(bedrock * weights.submergedScale)),
            static_cast<float>(unit(talus * weights.subaerialScale)),
            static_cast<float>(unit(breccia * weights.submergedScale))};
}

} // namespace derivean::engine::surfaceExplorer
