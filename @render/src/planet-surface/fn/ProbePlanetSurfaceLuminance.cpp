#include "planet-surface/fn/ProbePlanetSurfaceLuminance.hpp"

#include "math/fn/Smoothstep.hpp"
#include "planet-surface/fn/PackSurfaceAlbedo.hpp"
#include "planet-surface/fn/SampleExposureGroundSurface.hpp"
#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"
#include "surface-relief/constant/MagmaOceanCrustConstants.hpp"
#include "world/fn/ComputeAtmosphericOpticalUniforms.hpp"
#include "world/fn/ComputeSurfaceDirectSunTransmittance.hpp"
#include "world/fn/PhysicalCameraExposure.hpp"

#include <algorithm>
#include <cmath>
#include <glm/geometric.hpp>

namespace derivean::render::world {
namespace {

constexpr double minimumExposureFilterWidthMeters = 24.0;
constexpr double exposureFilterDistanceScale = 0.08;

// Computes exact nearest sphere intersection distance, safely clamping grazing tangency roundoff.
[[nodiscard]] double computeReferenceSphereHitDistanceMeters(const glm::dvec3& observerFromCenter,
                                                             const glm::dvec3& rayDirectionUnit,
                                                             double referenceSphereRadiusMeters) noexcept {
    const double projectedDistance = std::max(0.0, -glm::dot(observerFromCenter, rayDirectionUnit));
    const double closestApproachSquared =
        glm::dot(observerFromCenter, observerFromCenter) - projectedDistance * projectedDistance;
    const double discriminant =
        std::max(0.0, referenceSphereRadiusMeters * referenceSphereRadiusMeters - closestApproachSquared);
    return std::max(0.0, projectedDistance - std::sqrt(discriminant));
}

} // namespace

SurfaceExposureAtmosphereProbe evaluateSurfaceExposureAtmosphereProbe(
    const glm::dvec3& nadirWorldDirection, double planetRadiusMeters, double referenceGroundElevationMeters,
    const glm::dvec3& sunDirectionUnit, double solarIrradianceScale, const SpaceSkyLayout& skyLayout,
    const PlanetSurfaceDrawOptions& options) noexcept {
    double atmosphericSkySolarLuminance = 0.0;
    double atmosphericSkyThermalLuminance = 0.0;
    double atmosphericDirectSunTransmission = 1.0;
    double atmosphericDiffuseSkyIrradiance = 0.0;
    float maximumCameraExposureScale = nominalCameraExposureScale;
    if (options.surfaceAtmosphericPressureScale > 0.0f) {
        const auto resolvedOptics =
            resolveAtmosphericOpticalUniforms(options.surfaceAtmosphericPressureScale, options.atmosphericOptics);
        const glm::vec3 rayleigh =
            glm::max(glm::vec3(resolvedOptics.rayleighOpticalDepthAndMieAsymmetry), glm::vec3{0.0f});
        const glm::vec3 mie = glm::max(glm::vec3(resolvedOptics.mieOpticalDepthAndMultiScatterWeight), glm::vec3{0.0f});
        const glm::vec3 absorption =
            glm::max(glm::vec3(resolvedOptics.absorptionOpticalDepthAndSkyIrradianceBoost), glm::vec3{0.0f});
        const float groundFogExtinctionPerMeter =
            std::max(0.0f, resolvedOptics.lowerBoundaryThermalRadianceAndFogExtinction.w);
        const float groundFogScaleHeightMeters = std::max(250.0f, resolvedOptics.groundFogAlbedoAndScaleHeightMeters.w);
        const float groundFogVerticalOpticalDepth = groundFogExtinctionPerMeter * groundFogScaleHeightMeters;
        const glm::vec3 groundFogAlbedo =
            glm::max(glm::vec3(resolvedOptics.groundFogAlbedoAndScaleHeightMeters), glm::vec3{0.0f});
        const glm::vec3 extinction = rayleigh + mie + glm::vec3{groundFogVerticalOpticalDepth} + absorption;
        const float multiScatterWeight = std::clamp(resolvedOptics.mieOpticalDepthAndMultiScatterWeight.w, 0.0f, 1.0f);
        const float mieAsymmetry = std::clamp(resolvedOptics.rayleighOpticalDepthAndMieAsymmetry.w, 0.0f, 0.95f);
        const float cloudCoverage = std::clamp(resolvedOptics.cloudDeckAltitudeCoverageAndExtinction.z, 0.0f, 1.0f);
        const double signedNadirSunCosine = glm::dot(nadirWorldDirection, sunDirectionUnit);
        const double nadirSunCosine = std::max(0.0, signedNadirSunCosine);
        const double safeScaleHeightMeters = std::max(static_cast<double>(options.atmosphericScaleHeightMeters), 100.0);
        const double solarRadiusRadians =
            std::asin(std::clamp(static_cast<double>(skyLayout.solarDiscAndEclipseModes.x), 0.0, 1.0));
        const glm::vec4 directSunRedGreenBlue = computeSurfaceDirectSunTransmittanceRgb(
            nadirWorldDirection * (planetRadiusMeters + referenceGroundElevationMeters), sunDirectionUnit,
            planetRadiusMeters, safeScaleHeightMeters, options.surfaceAtmosphericPressureScale, solarRadiusRadians,
            resolvedOptics);
        const double cloudMeanTransmission = 1.0 - 0.55 * static_cast<double>(cloudCoverage);
        atmosphericDirectSunTransmission = std::clamp(
            computeRec709LinearLuminance(glm::vec3(directSunRedGreenBlue)) * cloudMeanTransmission, 0.0, 1.0);
        const glm::vec3 transportOpticalDepth =
            rayleigh + mie * (1.0f - mieAsymmetry) + glm::vec3{groundFogVerticalOpticalDepth * (1.0f - mieAsymmetry)};
        const double meanTransport =
            (static_cast<double>(transportOpticalDepth.x) + static_cast<double>(transportOpticalDepth.y) +
             static_cast<double>(transportOpticalDepth.z)) /
            3.0;
        const double twoStreamTransmission =
            std::min(1.0, (1.0 + 1.5 * nadirSunCosine) / (1.0 + 0.75 * std::max(meanTransport, 0.0)));
        const double skyIrradianceBoost =
            std::max(0.0, static_cast<double>(resolvedOptics.absorptionOpticalDepthAndSkyIrradianceBoost.w));
        atmosphericDiffuseSkyIrradiance = static_cast<double>(multiScatterWeight) * skyIrradianceBoost *
                                          twoStreamTransmission * (0.18 + 0.55 * nadirSunCosine) * solarIrradianceScale;

        const glm::vec3 singleScatterAlbedo = (rayleigh + mie + groundFogAlbedo * groundFogVerticalOpticalDepth) /
                                              glm::max(extinction, glm::vec3{1.0e-6f});
        const double meanExtinction = (static_cast<double>(extinction.x) + static_cast<double>(extinction.y) +
                                       static_cast<double>(extinction.z)) /
                                      3.0;
        const double skyScatteringOpacity = 1.0 - std::exp(-meanExtinction);
        const double diffuseSolarVisibility = simulation::math::evaluateSmoothStep(-0.18, 0.28, signedNadirSunCosine);
        const glm::vec3 multiScatterTint =
            glm::max(glm::vec3(resolvedOptics.multiScatterTintAndSurfaceSunTransmittance), glm::vec3{0.0f});
        constexpr double referenceSolarIrradianceOverPi = 1.15;
        constexpr double representativeEddingtonSkyFactor = 0.88;
        const double denseOvercastSkySolarLuminance =
            static_cast<double>(multiScatterWeight) * 0.45 * diffuseSolarVisibility * representativeEddingtonSkyFactor *
            referenceSolarIrradianceOverPi * twoStreamTransmission *
            computeRec709LinearLuminance(multiScatterTint * singleScatterAlbedo) * solarIrradianceScale;
        const double thinRayleighSkyOpacity = 1.0 - std::exp(-2.5 * meanExtinction);
        const double thinRayleighSkySolarLuminance =
            (1.0 - static_cast<double>(multiScatterWeight)) * 0.12 * thinRayleighSkyOpacity * diffuseSolarVisibility *
            computeRec709LinearLuminance(singleScatterAlbedo) * solarIrradianceScale;
        atmosphericSkySolarLuminance = denseOvercastSkySolarLuminance + thinRayleighSkySolarLuminance;

        const double sunlitOvercastWeight =
            simulation::math::evaluateSmoothStep(0.35, 0.92, static_cast<double>(multiScatterWeight)) *
            simulation::math::evaluateSmoothStep(-0.04, 0.18, signedNadirSunCosine) *
            simulation::math::evaluateSmoothStep(0.0, 0.10, solarIrradianceScale);
        maximumCameraExposureScale =
            static_cast<float>(static_cast<double>(nominalCameraExposureScale) +
                               sunlitOvercastWeight * (static_cast<double>(maximumOvercastDaylightCameraExposureScale) -
                                                       static_cast<double>(nominalCameraExposureScale)));

        const glm::vec3 lowerThermalRadiance =
            glm::max(glm::vec3(resolvedOptics.lowerBoundaryThermalRadianceAndFogExtinction), glm::vec3{0.0f});
        if (std::max({lowerThermalRadiance.x, lowerThermalRadiance.y, lowerThermalRadiance.z}) > 1.0e-5f) {
            atmosphericSkyThermalLuminance =
                0.45 * skyScatteringOpacity * computeRec709LinearLuminance(lowerThermalRadiance * singleScatterAlbedo);
        }
    }

    return SurfaceExposureAtmosphereProbe{
        .meteredSkyLuminance =
            backgroundSpaceSkyLuminance + atmosphericSkySolarLuminance + atmosphericSkyThermalLuminance,
        .atmosphericDirectSunTransmission = atmosphericDirectSunTransmission,
        .atmosphericDiffuseSkyIrradiance = atmosphericDiffuseSkyIrradiance,
        .maximumCameraExposureScale = maximumCameraExposureScale,
    };
}

double evaluateSurfaceExposureGroundRayLuminance(
    const engine::surfaceExplorer::SurfaceExplorer& explorer, const engine::surfaceExplorer::SurfaceRelief& relief,
    const glm::dvec3& observerFromCenter, double observerRadiusMeters, double planetRadiusMeters,
    double referenceGroundElevationMeters, double referenceSphereRadiusMeters, const glm::dvec3& sunDirectionUnit,
    double solarIrradianceScale, const SurfaceExposureAtmosphereProbe& atmosphereProbe,
    const PlanetSurfaceDrawOptions& options, const glm::dvec3& localRayDirectionUnit,
    std::uint32_t& localTriangleHint) noexcept {
    double hitDistanceMeters =
        computeReferenceSphereHitDistanceMeters(observerFromCenter, localRayDirectionUnit, referenceSphereRadiusMeters);
    glm::dvec3 hitWorldDirection = engine::surfaceExplorer::surfaceDirectionToWorld(
        explorer, glm::normalize(observerFromCenter + localRayDirectionUnit * hitDistanceMeters));
    double sampledElevationMeters = referenceGroundElevationMeters;
    double filterWidthMeters =
        std::max(minimumExposureFilterWidthMeters, hitDistanceMeters * exposureFilterDistanceScale);
    auto sample = detail::sampleExposureGroundSurface(relief, hitWorldDirection, localTriangleHint, filterWidthMeters,
                                                      sampledElevationMeters);
    const double refinedRadiusMeters =
        std::min(planetRadiusMeters + sampledElevationMeters, observerRadiusMeters - 0.05);
    if (std::abs(refinedRadiusMeters - referenceSphereRadiusMeters) > 2.0 &&
        intersectOriginCenteredSphere(observerFromCenter, localRayDirectionUnit, refinedRadiusMeters,
                                      hitDistanceMeters)) {
        hitWorldDirection = engine::surfaceExplorer::surfaceDirectionToWorld(
            explorer, glm::normalize(observerFromCenter + localRayDirectionUnit * hitDistanceMeters));
        filterWidthMeters = std::max(minimumExposureFilterWidthMeters, hitDistanceMeters * exposureFilterDistanceScale);
        sample = detail::sampleExposureGroundSurface(relief, hitWorldDirection, localTriangleHint, filterWidthMeters,
                                                     sampledElevationMeters);
    }

    const double renderedTemperatureKelvin = static_cast<double>(sample.surfaceTemperatureKelvin);
    const double sunCosine = std::max(0.0, glm::dot(hitWorldDirection, sunDirectionUnit));
    const double reflectedIrradiance =
        0.036 + 1.15 * sunCosine * solarIrradianceScale * atmosphereProbe.atmosphericDirectSunTransmission +
        atmosphereProbe.atmosphericDiffuseSkyIrradiance;
    double reflectedLuminance = computeRec709LinearLuminance(sample.matteAlbedoRgb) * reflectedIrradiance;
    const float liquidWaterFraction = computeLiquidWaterSurfaceFraction(
        sample.oceanSurfaceDecomposition.hasWater, sample.oceanSurfaceDecomposition.effectiveWaterDepthMeters,
        sample.oceanSurfaceDecomposition.seaIceBlendWeight, sample.breakingWaveFoamFraction);
    if (liquidWaterFraction > 0.0f && options.surfaceAtmosphericPressureScale > 0.0f) {
        const glm::dvec3 localHitUpUnit =
            glm::normalize(observerFromCenter + localRayDirectionUnit * hitDistanceMeters);
        const double normalDotView = std::clamp(glm::dot(localHitUpUnit, -localRayDirectionUnit), 0.0, 1.0);
        const double significantWaveHeightMeters =
            static_cast<double>(sample.oceanSurfaceDecomposition.oceanSignificantWaveHeightMeters);
        const double unresolvedSlopeVariance =
            significantWaveHeightMeters > 1.0e-4
                ? (0.0015 + 0.018 * simulation::math::evaluateSmoothStep(25.0, 450.0, std::max(hitDistanceMeters, 0.0)))
                : 0.0015;
        const double effectiveRoughness = std::clamp(std::sqrt(0.055 * 0.055 + unresolvedSlopeVariance), 0.035, 0.45);
        const double grazingReflectance = std::max(1.0 - effectiveRoughness, 0.02037);
        const double oneMinusCosine = 1.0 - normalDotView;
        const double oneMinusSquared = oneMinusCosine * oneMinusCosine;
        const double fresnelReflectance =
            0.02037 + (grazingReflectance - 0.02037) * oneMinusSquared * oneMinusSquared * oneMinusCosine;
        const double waterLuminance =
            (1.0 - fresnelReflectance) * reflectedLuminance + fresnelReflectance * atmosphereProbe.meteredSkyLuminance;
        reflectedLuminance += static_cast<double>(liquidWaterFraction) * (waterLuminance - reflectedLuminance);
    }
    double emissionLuminance = computePhysicalBlackbodyLinearLuminance(renderedTemperatureKelvin) *
                               static_cast<double>(referenceSilicateThermalEmissivity);
    const double solidusKelvin = sample.solidusTemperatureKelvin > 0.0f
                                     ? static_cast<double>(sample.solidusTemperatureKelvin)
                                     : engine::surfaceExplorer::defaultMagmaCrustSolidusKelvin;
    const double liquidFraction = std::clamp(static_cast<double>(sample.liquidMassFraction), 0.0, 1.0);
    if (renderedTemperatureKelvin > solidusKelvin && liquidFraction > 0.02 &&
        renderedTemperatureKelvin < engine::surfaceExplorer::magmaCrustSuperheatedMeltoutCompleteKelvin) {
        // Weight exposure metering by the actual crusted ocean area (~70% chilled dark silicate crust vs ~30% open
        // glowing rifts & upwelling pools) so auto-exposure preserves HDR bloom headroom on incandescent melt leads.
        const double superheatSurvival =
            1.0 - simulation::math::evaluateSmoothStep(
                      engine::surfaceExplorer::magmaCrustSuperheatedMeltoutStartKelvin,
                      engine::surfaceExplorer::magmaCrustSuperheatedMeltoutCompleteKelvin, renderedTemperatureKelvin);
        const double riftOpenness = simulation::math::evaluateSmoothStep(0.02, 0.75, liquidFraction);
        const double exposedMoltenFraction = std::lerp(0.38 * riftOpenness, 1.0, 1.0 - superheatSurvival);
        const double chilledCrustKelvin =
            std::min(renderedTemperatureKelvin, std::clamp(renderedTemperatureKelvin * 0.52, 700.0, 1'420.0));
        const double crustLuminance = computePhysicalBlackbodyLinearLuminance(chilledCrustKelvin);
        const double moltenLuminance = computePhysicalBlackbodyLinearLuminance(renderedTemperatureKelvin * 0.96);
        emissionLuminance = ((1.0 - exposedMoltenFraction) * crustLuminance + exposedMoltenFraction * moltenLuminance) *
                            static_cast<double>(referenceSilicateThermalEmissivity);
    }
    return reflectedLuminance + emissionLuminance;
}

} // namespace derivean::render::world
