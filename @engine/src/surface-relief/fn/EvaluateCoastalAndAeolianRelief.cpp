#include "surface-relief/fn/EvaluateCoastalAndAeolianRelief.hpp"

#include "column-aeolian/constant/ColumnAeolianConstants.hpp"
#include "surface-relief/fn/InternalAeolianDunePhasor.hpp"
#include "surface-relief/fn/SurfaceAccessibleMeltFraction.hpp"

namespace derivean::engine::surfaceExplorer {
namespace {

using namespace detail::coastalAeolian;

void accumulateCoastalGeomorphology(const CoastalAndAeolianReliefQuery& query, const SphericalTangentFrame& frame,
                                    const glm::dvec3& worldMeters, std::uint64_t seed, double solidCrustWeight,
                                    TangentJet elevationJet, CoastalAndAeolianLandformSample& sample) noexcept {
    const auto littoral =
        quinticBand(littoralElevationBand, elevationJet) * (clampUnit(query.wetDomainWeight) * solidCrustWeight);
    const auto& process = query.process;
    const double macroCoastalSlope = std::isfinite(process.macroSlopeMagnitude)
                                         ? std::max(0.0, static_cast<double>(process.macroSlopeMagnitude))
                                         : 0.0;
    // Zero isotropic coastal planform Perlin noise: shoreline planform comes strictly from drowned physical valleys
    // and ridges produced by the Regional Physical Landscape Solver.
    const TangentJet planformDelta{0.0, {0.0, 0.0}};
    const TangentJet organic = elevationJet + planformDelta;
    const double waveHeight = std::max(0.0, query.significantWaveHeightMeters),
                 damage = clampUnit(process.brittleDamage);
    const double cliffBias = cliffWaveWeight * quinticStep(cliffWaveEnergyRamp, waveHeight) +
                             cliffSlopeWeight * quinticStep(cliffSlopeGradientRamp, macroCoastalSlope) +
                             0.10 * (1.0 - damage) - 0.12 * clampUnit(process.sandAccumulationPotential) -
                             0.05 * clampUnit(process.felsicSilicateFraction) * damage;
    const double cliffForcingContext = std::clamp(quinticStep(cliffForcingWaveRamp, waveHeight) +
                                                      quinticStep(cliffForcingSlopeRamp, macroCoastalSlope),
                                                  0.0, 1.0);
    const TangentJet cliffRatio{quinticStep({0.0, 1.0}, cliffBias) * cliffForcingContext, {0.0, 0.0}};
    // Sunamura (1992) wave-cut shore platform, horizontally shifted headland buttresses/clefts, and cliff strata
    // ledges.
    const auto cliffCragGate = quinticRamp(seaCliffCragGateRamp, cliffRatio);
    const auto cliffPlanformBand = quinticBand(seaCliffPlanformContourBand, organic);
    TangentJet headlandPlanformOffset{};
    TangentJet cliffFaceCrag{};
    if (cliffRatio.value > seaCliffCragGateRamp.lowerEdge && cliffPlanformBand.value > 0.0) {
        const auto buttress =
            evaluateAngularCliffCrease(worldMeters, seaCliffButtressWavelengthMeters, seed ^ seaCliffButtressSalt,
                                       frame.eastUnit, frame.northUnit, 0.020, 0.24);
        const auto fracture =
            evaluateAngularCliffCrease(worldMeters, seaCliffFractureWavelengthMeters, seed ^ seaCliffFractureSalt,
                                       frame.eastUnit, frame.northUnit, 0.08, 0.0);
        headlandPlanformOffset =
            cliffCragGate * cliffPlanformBand *
            (buttress * seaCliffButtressAmplitudeMeters + fracture * seaCliffFractureAmplitudeMeters);
        cliffFaceCrag = cliffCragGate * (buttress * 0.65 + fracture * 0.35);
    }
    const auto cliffOrganic = organic + headlandPlanformOffset;
    const auto platformMask = quinticBand(shorePlatformElevationBand, cliffOrganic),
               cliffWallMask = quinticBand(seaCliffElevationBand, cliffOrganic),
               cliffFace = quinticBand(seaCliffFaceElevationBand, cliffOrganic),
               cliffWallRiseMask = quinticBand(seaCliffWallRiseElevationBand, cliffOrganic);
    const double waveScale = quinticStep(cliffWaveHeightBonusRamp, waveHeight) * (0.70 + 0.30 * (1.0 - damage));
    const auto cliffWallRise = cliffWallMask * (seaCliffBaseHeightMeters + seaCliffWaveBonusMeters * waveScale);
    TangentJet cliffStrataLedges{};
    if (cliffRatio.value > seaCliffCragGateRamp.lowerEdge && cliffWallRiseMask.value > 0.0) {
        const auto bedElevation = organic + cliffWallRise;
        const auto majorLedge =
            evaluateSineJet(bedElevation * seaCliffMajorStrataRadiansPerMeter) * seaCliffMajorStrataAmplitudeMeters;
        const auto minorLedge =
            evaluateSineJet(bedElevation * seaCliffMinorStrataRadiansPerMeter) * seaCliffMinorStrataAmplitudeMeters;
        cliffStrataLedges = cliffCragGate * cliffWallRiseMask * (majorLedge + minorLedge);
    }
    const auto rockyDelta =
        platformMask * (TangentJet{shorePlatformDatumMeters} + organic * -1.0) * shorePlatformFlattenStrength +
        cliffWallRise + cliffFace * cliffFaceCrag * seaCliffCragAmplitudeMeters + cliffStrataLedges;
    // Dean (1991) concave-up sandy shoreface h(x) = -A * x^(2/3) and gentle sandy beach berm.
    TangentJet shelfDelta{};
    if (const double depth = -organic.value; depth > 0.0 && depth < deanShelfDepthBand.upperEnd) {
        const double scale = deanSandProfileScaleMetersOneThird,
                     shelfSlope = std::clamp(macroCoastalSlope, deanShelfMinimumSlope, deanShelfMaximumSlope);
        const double cubeRoot = std::cbrt(depth / shelfSlope + deanForeshoreOffsetMeters),
                     raise = std::max(0.0, depth - scale * (cubeRoot * cubeRoot - deanForeshoreOffsetTwoThirdsPower));
        const TangentJet depthJet = organic * -1.0,
                         raiseJet{raise, (1.0 - (scale * (2.0 / 3.0) / shelfSlope) / cubeRoot) * depthJet.gradient};
        shelfDelta =
            quinticBand(deanShelfDepthBand, depthJet) * ((raiseJet * raiseJet) / (raiseJet + TangentJet{0.15}));
    }
    const double berm =
        beachBermBaseHeightMeters + beachBermWaveBonusMeters * quinticStep(beachBermWaveBonusRamp, waveHeight);
    const auto sandyDelta = shelfDelta + quinticBand(beachBermElevationBand, organic) * TangentJet{berm};
    const auto coastal = littoral * (planformDelta + sandyDelta + cliffRatio * (rockyDelta + sandyDelta * -1.0));
    const double mask = littoral.value, cliff = cliffRatio.value,
                 sandMask = quinticBand(beachSandMaskElevationBand, organic).value;
    sample.coastalElevationDeltaMeters = coastal.value;
    sample.gradientEast += coastal.gradient.x;
    sample.gradientNorth += coastal.gradient.y;
    sample.seaCliffRatio = clampUnitFloat(cliff);
    sample.shorePlatformWeight = clampUnitFloat(cliff * platformMask.value * mask);
    sample.seaCliffExposureWeight = clampUnitFloat(cliff * std::max(cliffFace.value, 0.72 * platformMask.value) * mask);
    sample.beachSandWeight = clampUnitFloat((1.0 - cliff) * sandMask * mask);
}

void accumulateAeolianLandforms(const CoastalAndAeolianReliefQuery& query, const SphericalTangentFrame& frame,
                                const glm::dvec3& worldMeters, std::uint64_t seed, double solidCrustWeight,
                                double snowCover, double sandPotential, double deflationPotential,
                                TangentJet elevationJet, CoastalAndAeolianLandformSample& sample) noexcept {
    const TangentJet polarEnvelope{frame.polarDirectionGate, {0.0, frame.polarDirectionGateNorthSlope}};
    const auto envelope = (query.hasNearbyWater ? quinticRamp(aeolianSubaerialRamp, elevationJet) : TangentJet{1.0}) *
                          polarEnvelope *
                          ((1.0 - quinticStep(aeolianSnowSuppressionRamp, snowCover)) * solidCrustWeight);
    const glm::dvec2 windVector{query.windEastMetersPerSecond, query.windNorthMetersPerSecond};
    const double windSpeed = glm::length(windVector);
    if (!(envelope.value > 0.0) || !(windSpeed > 1.0e-6)) {
        return;
    }
    const glm::dvec2 windUnit = windVector * (1.0 / windSpeed);
    const WindTangentBasis wind{
        windUnit.x * frame.eastUnit + windUnit.y * frame.northUnit,
        windUnit.x * frame.eastDerivativeAlongEast + windUnit.y * frame.northDerivativeAlongEast,
        windUnit.x * frame.eastDerivativeAlongNorth + windUnit.y * frame.northDerivativeAlongNorth, windUnit};
    const double unfrozenDuneWeight = quinticStep(aeolianUnfrozenDuneTemperatureRamp, query.surfaceTemperatureKelvin);
    TangentJet unmasked{};
    if (sandPotential > aeolianDuneActivationRamp.lowerEdge && unfrozenDuneWeight > 0.0) {
        const TangentJet ergEnvelope = evaluateAeolianErgPatchEnvelope(worldMeters, frame, wind, sandPotential, seed);
        if (ergEnvelope.value > 0.0) {
            const double strength = quinticStep(aeolianDuneActivationRamp, sandPotential) *
                                    (0.30 + 0.70 * sandPotential) * unfrozenDuneWeight;
            const double baseWavelength =
                std::clamp(simulation::columnAeolian::andreottiElementaryDuneWavelengthDragLengthRatio *
                               std::max(query.aerodynamicDragLengthMeters, 0.0),
                           duneMinimumWavelengthMeters, duneMaximumWavelengthMeters);
            double primaryWave = 0.0;
            TangentJet duneBandSum{};
            for (const auto& band : aeolianDuneScaleCascade) {
                const double wavelength = band.wavelengthMultiplier * baseWavelength;
                const auto warp = sampleProjectedNoise(worldMeters, band.warpWavelengthMeters, seed ^ band.warpSeedSalt,
                                                       frame.eastUnit, frame.northUnit);
                const auto wave = evaluateDunePhasorBand(worldMeters, frame, wind, wavelength, band,
                                                         warp * band.warpPhaseRadians, seed);
                const double weight =
                    band.strengthExponent == 1.0 ? strength : (strength * std::sqrt(std::sqrt(strength)));
                const double limit = std::min(band.amplitudeSlopeFactor * wavelength, band.maximumHalfAmplitudeMeters);
                duneBandSum = duneBandSum + wave * (limit * weight);
                primaryWave = (&band == aeolianDuneScaleCascade.data()) ? wave.value : primaryWave;
            }
            unmasked = unmasked + ergEnvelope * duneBandSum;
            sample.duneSandWeight = clampUnitFloat(
                strength * ergEnvelope.value * (0.65 + 0.35 * quinticStep({-0.8, 0.8}, primaryWave)) * envelope.value);
        }
    }
    if (deflationPotential > aeolianYardangActivationRamp.lowerEdge) {
        const double activation = quinticStep(aeolianYardangActivationRamp, deflationPotential);
        TangentJet filtered{};
        for (std::size_t index = 0U; index < yardangAlongWindOffsetsMeters.size(); ++index) {
            const double offset = yardangAlongWindOffsetsMeters[index], weight = yardangAlongWindWeights[index] * 1.85;
            filtered = filtered + sampleProjectedNoise(worldMeters + offset * wind.directionUnit,
                                                       yardangCrossWindWavelengthMeters, seed ^ yardangNoiseSalt,
                                                       frame.eastUnit + offset * wind.derivativeEast,
                                                       frame.northUnit + offset * wind.derivativeNorth) *
                                      weight;
        }
        const double rootMagnitude = std::sqrt(filtered.value * filtered.value + 0.04);
        const double keelValue = (0.80 - rootMagnitude) * 1.25 - 0.35;
        const double amplitude =
            (yardangMinimumAmplitudeMeters + yardangAdditionalAmplitudeMeters * deflationPotential) * activation;
        unmasked =
            unmasked + TangentJet{keelValue, (-1.25 * filtered.value / rootMagnitude) * filtered.gradient} * amplitude;
        sample.yardangScourWeight =
            clampUnitFloat(activation * (0.45 + 0.55 * clampUnit(0.5 + 0.8 * keelValue)) * envelope.value);
    }
    const auto aeolianFinal = envelope * unmasked;
    sample.aeolianElevationDeltaMeters = aeolianFinal.value;
    sample.gradientEast += aeolianFinal.gradient.x;
    sample.gradientNorth += aeolianFinal.gradient.y;
}

} // namespace

CoastalAndAeolianLandformSample evaluateCoastalAndAeolianRelief(const CoastalAndAeolianReliefQuery& query) noexcept {
    CoastalAndAeolianLandformSample sample{};
    const double relativeElevation = query.preCoastalElevationMeters - query.waterSurfaceElevationMeters,
                 sandPotential = clampUnit(query.process.sandAccumulationPotential),
                 deflationPotential = clampUnit(query.process.deflationLagPotential),
                 snowCover = clampUnit(std::max<double>(query.snowIceCover, query.process.equilibriumSnowIceFraction));
    const bool coastalActive = query.hasNearbyWater && query.wetDomainWeight > 0.0 &&
                               relativeElevation > littoralElevationBand.lowerStart &&
                               relativeElevation < littoralElevationBand.upperEnd;
    const bool dunesPossible = sandPotential > aeolianDuneActivationRamp.lowerEdge &&
                               query.surfaceTemperatureKelvin > aeolianUnfrozenDuneTemperatureRamp.lowerEdge;
    const bool yardangsPossible = deflationPotential > aeolianYardangActivationRamp.lowerEdge;
    const bool aeolianActive = query.hasAtmosphere &&
                               (!query.hasNearbyWater || relativeElevation > aeolianSubaerialRamp.lowerEdge) &&
                               snowCover < aeolianSnowSuppressionRamp.upperEdge && (dunesPossible || yardangsPossible);
    if ((!coastalActive && !aeolianActive) || !std::isfinite(relativeElevation) ||
        !std::isfinite(query.surfaceTemperatureKelvin) || !std::isfinite(query.lithosphereThicknessMeters) ||
        !std::isfinite(query.liquidMassFraction)) {
        return sample;
    }
    const double effectiveLiquidFraction = evaluateEffectiveSurfaceLiquidFraction(
        query.surfaceTemperatureKelvin, query.lithosphereThicknessMeters, query.liquidMassFraction);
    const double solidCrustWeight = (1.0 - quinticStep(moltenTemperatureRamp, query.surfaceTemperatureKelvin)) *
                                    (1.0 - quinticStep(moltenLiquidFractionRamp, effectiveLiquidFraction));
    if (!(solidCrustWeight > 0.0)) {
        return sample;
    }
    const double radiusMeters = std::max(query.planetRadiusMeters, 10'000.0);
    const auto frame = buildSphericalTangentFrame(query.surfaceDirectionUnit, radiusMeters);
    const glm::dvec3 worldMeters = frame.normalUnit * radiusMeters;
    const std::uint64_t seed = query.planetSeed != 0U ? query.planetSeed : coastalAeolianDefaultSeed;
    const TangentJet elevationJet{relativeElevation,
                                  {std::isfinite(query.preCoastalGradientEast) ? query.preCoastalGradientEast : 0.0,
                                   std::isfinite(query.preCoastalGradientNorth) ? query.preCoastalGradientNorth : 0.0}};
    if (coastalActive) {
        accumulateCoastalGeomorphology(query, frame, worldMeters, seed, solidCrustWeight, elevationJet, sample);
    }
    if (aeolianActive) {
        accumulateAeolianLandforms(query, frame, worldMeters, seed, solidCrustWeight, snowCover, sandPotential,
                                   deflationPotential, elevationJet, sample);
    }
    sample.elevationDeltaMeters = sample.coastalElevationDeltaMeters + sample.aeolianElevationDeltaMeters;
    sample.exposedBedrockBoost = clampUnitFloat(std::max(
        {sample.seaCliffExposureWeight, 0.70f * sample.shorePlatformWeight, 0.85f * sample.yardangScourWeight}));
    return sample;
}

} // namespace derivean::engine::surfaceExplorer
