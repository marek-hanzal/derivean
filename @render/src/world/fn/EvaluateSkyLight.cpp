// Cohesive physical Rayleigh + Mie + Chappuis Ozone + Kasten-Young (1989) air mass + Bennett (1982)
// refraction directional solar irradiance, 3-lobe hemisphere sky fill, sunlit ground bounce, and
// calibrated AgX exposure mirrored in ContinuumSurface.frag.slang for orbit-to-surface parity (324 lines).
#include "world/fn/EvaluateSkyLight.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <glm/geometric.hpp>

namespace derivean::render::world {

namespace {

constexpr double kPi = 3.14159265358979323846;

// --- Physically measured / literature-derived atmospheric optical constants ---
// Sea-level Rayleigh scattering coefficients [m^-1] at RGB effective wavelengths (680, 550, 440 nm)
// and isothermal Rayleigh scale height [m] (Bruneton & Neyret 2008).
// Zenith Rayleigh optical depths: tau_Rayleigh = {0.04872, 0.11340, 0.27804} (dimensionless).
constexpr std::array<double, 3> kRayleighSeaLevelScatteringPerMeter = {5.8e-6, 1.35e-5, 3.31e-5};
constexpr double kRayleighScaleHeightMeters = 8400.0;
// Clear-atmosphere Mie aerosol zenith optical depth at 550 nm (dimensionless) and Angstrom spectral
// ratios across R/G/B (zenith tau_Mie = {0.01968, 0.02400, 0.02976}), single-scattering albedo,
// and Henyey-Greenstein asymmetry parameter g (Henyey & Greenstein 1941).
constexpr double kBaselineAerosolOpticalDepth = 0.024;
constexpr std::array<double, 3> kAerosolSpectralScaling = {0.82, 1.0, 1.24};
constexpr std::array<double, 3> kAerosolSingleScatteringAlbedo = {0.92, 0.90, 0.87};
constexpr double kAerosolPhaseAsymmetry = 0.72;
// Chappuis-band column ozone zenith optical depth (~300 Dobson Units, dimensionless).
constexpr std::array<double, 3> kOzoneChappuisOpticalDepth = {0.022, 0.036, 0.002};
// Maximum horizon relative optical air mass [dimensionless] at -1 deg apparent elevation (Kasten & Young 1989).
constexpr double kMaximumOpticalAirMass = 38.0;

// --- Visual exposure & look-development calibration constants (AgX 16.5 EV display transform) ---
// Direct solar irradiance exposure scale [radiance units] establishing a ~5:1 clear-sky direct-to-sky
// irradiance ratio for AgX 16.5 EV headroom without post-pass SSGI brightening.
constexpr double kDirectSolarIrradianceExposureScale = 4.60;
// Sky dome radiance exposure scale and hemisphere irradiance integration weight [dimensionless].
constexpr double kSkyDomeRadianceExposureScale = 2.85;
constexpr double kSkyHemisphereIrradianceWeight = 0.52;
// Artistic scotopic night sky floor and faint airglow [radiance units] preserving night terrain legibility.
constexpr std::array<double, 3> kNightAirglowRadiance = {0.0028, 0.0044, 0.0082};
constexpr std::array<double, 3> kNightScotopicVisibilityFloor = {0.036, 0.048, 0.072};
// Virtual camera AgX exposure adaptation from crisp midday (0.94) to night (1.48).
constexpr float kAgxMiddayExposure = 0.94f;
constexpr float kAgxNightExposure = 1.48f;

double evaluateSmoothstep(double edgeMinimum, double edgeMaximum, double value) noexcept {
    const double normalized = std::clamp((value - edgeMinimum) / (edgeMaximum - edgeMinimum), 0.0, 1.0);
    return normalized * normalized * (3.0 - 2.0 * normalized);
}

// Dimensionless Kasten & Young (1989) relative optical air mass for apparent elevation [radians].
double evaluateKastenYoungOpticalAirMass(double elevationRadians) noexcept {
    const double elevationDegrees = std::max(-1.0, elevationRadians * 180.0 / kPi);
    const double denominator =
        std::sin(std::max(0.0, elevationDegrees) * kPi / 180.0) +
        0.50572 * std::pow(elevationDegrees + 6.07995, -1.6364);
    return std::min(kMaximumOpticalAirMass, 1.0 / std::max(denominator, 1.0e-3));
}

// Bennett (1982) atmospheric horizon refraction [radians] for true solar elevation [radians].
double evaluateBennettRefractionRadians(double trueElevationRadians) noexcept {
    const double elevationDegrees = trueElevationRadians * 180.0 / kPi;
    if (elevationDegrees <= -2.5 || elevationDegrees > 89.5) {
        return 0.0;
    }
    const double clampedDegrees = std::max(-0.5, elevationDegrees);
    const double fadeRamp = (elevationDegrees >= -0.5) ? 1.0 : (elevationDegrees + 2.5) / 2.0;
    const double smoothFade = fadeRamp * fadeRamp * (3.0 - 2.0 * fadeRamp);
    const double refractionArcminutes =
        1.0 / std::tan((clampedDegrees + 7.31 / (clampedDegrees + 4.4)) * kPi / 180.0);
    return (refractionArcminutes / 60.0) * (kPi / 180.0) * smoothFade;
}

glm::dvec3 applyBennettAtmosphericRefraction(const glm::dvec3& trueDirection) noexcept {
    const double trueElevationRadians = std::asin(std::clamp(trueDirection.y, -1.0, 1.0));
    const double refractionRadians = evaluateBennettRefractionRadians(trueElevationRadians);
    if (refractionRadians <= 1.0e-6) {
        return trueDirection;
    }
    const double apparentElevationRadians = std::min(kPi * 0.5 - 1.0e-5, trueElevationRadians + refractionRadians);
    const double horizontalLength = std::hypot(trueDirection.x, trueDirection.z);
    if (horizontalLength <= 1.0e-6) {
        return trueDirection;
    }
    const double horizontalScale = std::cos(apparentElevationRadians) / horizontalLength;
    return glm::dvec3{
        trueDirection.x * horizontalScale,
        std::sin(apparentElevationRadians),
        trueDirection.z * horizontalScale,
    };
}

// Single + multiple scattering Rayleigh + Mie + Chappuis Ozone sky dome radiance sample.
std::array<double, 3> samplePhysicalSkyRadiance(
    double viewElevationSine,
    double sunElevationSine,
    double scatteringCosine,
    double aerosolOpticalDepth
) noexcept {
    const double sunElevationDegrees = std::asin(std::clamp(sunElevationSine, -1.0, 1.0)) * 180.0 / kPi;
    const double twilightAttenuation = (sunElevationDegrees >= 0.0) ? 1.0 : std::exp(sunElevationDegrees * 0.34);
    if (twilightAttenuation < 1.0e-5) {
        return kNightAirglowRadiance;
    }

    const double solarAirMass =
        evaluateKastenYoungOpticalAirMass(std::max(-0.012, std::asin(std::max(-0.012, sunElevationSine))));
    const double viewAirMass =
        evaluateKastenYoungOpticalAirMass(std::asin(std::max(0.015, viewElevationSine)));

    const double rayleighPhase = 0.75 * (1.0 + scatteringCosine * scatteringCosine);
    const double asymmetrySquared = kAerosolPhaseAsymmetry * kAerosolPhaseAsymmetry;
    const double miePhaseDenominator =
        std::max(0.04, 1.0 + asymmetrySquared - 2.0 * kAerosolPhaseAsymmetry * scatteringCosine);
    const double miePhase = ((1.0 - asymmetrySquared) / std::pow(miePhaseDenominator, 1.5)) * 0.22;

    const double lowSunFactor = std::exp(-std::max(0.0, sunElevationDegrees) / 9.0);
    const double twilightHorizonWindow =
        evaluateSmoothstep(4.2, -0.6, sunElevationDegrees) * evaluateSmoothstep(-6.5, -1.8, sunElevationDegrees);
    const double aerosolReddening = std::min(1.6, 0.35 + aerosolOpticalDepth * 4.5);
    const double radianceScale = kSkyDomeRadianceExposureScale * 0.44 * twilightAttenuation;

    const double ozoneTwilightWindow =
        evaluateSmoothstep(5.0, -0.5, sunElevationDegrees) * evaluateSmoothstep(-16.0, -7.0, sunElevationDegrees);
    const double ozoneTwilightBand =
        std::exp(-std::pow((sunElevationDegrees + 3.8) / 4.2, 2.0)) *
        ozoneTwilightWindow *
        std::exp(-aerosolOpticalDepth * 0.5) *
        (0.38 + 0.62 * viewElevationSine);
    const double twilightHorizonArch =
        twilightHorizonWindow *
        aerosolReddening *
        std::pow(std::max(0.0, scatteringCosine), 2.2) *
        std::exp(-std::max(0.0, viewElevationSine) * 4.8);

    constexpr std::array<double, 3> kTwilightAngstromRatios = {0.78, 1.05, 1.48};
    constexpr std::array<double, 3> kOzoneTwilightTint = {0.006, 0.012, 0.026};
    constexpr std::array<double, 3> kTwilightHorizonArchTint = {0.24, 0.032, 0.055};

    std::array<double, 3> skyRadiance{};
    for (int channelIndex = 0; channelIndex < 3; ++channelIndex) {
        const double rayleighOpticalDepth =
            kRayleighSeaLevelScatteringPerMeter[channelIndex] * kRayleighScaleHeightMeters;
        const double mieOpticalDepth =
            aerosolOpticalDepth *
            kAerosolSpectralScaling[channelIndex] *
            (1.0 + twilightHorizonWindow * (kTwilightAngstromRatios[channelIndex] - 1.0));
        const double ozoneOpticalDepth = kOzoneChappuisOpticalDepth[channelIndex];
        const double solarTransmittance = std::exp(
            -(rayleighOpticalDepth +
              mieOpticalDepth * 0.95 +
              ozoneOpticalDepth * (1.0 + lowSunFactor * 2.1 + twilightHorizonWindow * 1.4)) *
            solarAirMass
        );
        const double rayleighScattering =
            (1.0 - std::exp(-rayleighOpticalDepth * viewAirMass)) * rayleighPhase;
        const double mieScattering =
            (1.0 - std::exp(-mieOpticalDepth * viewAirMass)) *
            miePhase *
            kAerosolSingleScatteringAlbedo[channelIndex] *
            (1.0 + lowSunFactor * 0.65);
        const double multipleScattering =
            (1.0 - std::exp(-(rayleighOpticalDepth * 0.65 + mieOpticalDepth * 0.45) * viewAirMass)) *
            0.28 *
            std::exp(-ozoneOpticalDepth * solarAirMass * 0.8);
        const double ozoneTwilightContribution = ozoneTwilightBand * kOzoneTwilightTint[channelIndex];
        const double horizonArchContribution = twilightHorizonArch * kTwilightHorizonArchTint[channelIndex];
        skyRadiance[channelIndex] =
            (solarTransmittance * (rayleighScattering + mieScattering) +
             multipleScattering * std::max(0.08, solarTransmittance)) *
                radianceScale +
            ozoneTwilightContribution +
            horizonArchContribution +
            kNightAirglowRadiance[channelIndex];
    }
    return skyRadiance;
}

} // namespace

SkyLightingState evaluateSkyLighting(const glm::vec3& sunDirectionEnu) noexcept {
    glm::dvec3 apparentSunDirection{
        static_cast<double>(sunDirectionEnu.x),
        static_cast<double>(sunDirectionEnu.y),
        static_cast<double>(sunDirectionEnu.z),
    };
    if (glm::length(apparentSunDirection) < 1.0e-6) {
        apparentSunDirection = glm::dvec3{0.4, 0.85, 0.35};
    }
    apparentSunDirection = applyBennettAtmosphericRefraction(glm::normalize(apparentSunDirection));

    const double sunElevationSine = apparentSunDirection.y;
    const double sunHorizontalCosine = std::sqrt(std::max(0.0, 1.0 - sunElevationSine * sunElevationSine));

    const auto zenithRadiance = samplePhysicalSkyRadiance(
        1.0, sunElevationSine, std::max(0.0, sunElevationSine), kBaselineAerosolOpticalDepth
    );
    const auto sunwardHorizonRadiance = samplePhysicalSkyRadiance(
        0.14, sunElevationSine, sunHorizontalCosine * 0.62 + sunElevationSine * 0.14, kBaselineAerosolOpticalDepth
    );
    const auto sideHorizonRadiance = samplePhysicalSkyRadiance(
        0.08, sunElevationSine, 0.0, kBaselineAerosolOpticalDepth
    );
    const auto antiSolarHorizonRadiance = samplePhysicalSkyRadiance(
        0.14, sunElevationSine, -sunHorizontalCosine * 0.62 + sunElevationSine * 0.14, kBaselineAerosolOpticalDepth
    );

    const glm::vec3 azimuthWeightedHorizonRadiance{
        static_cast<float>(
            sideHorizonRadiance[0] * 0.68 + sunwardHorizonRadiance[0] * 0.22 + antiSolarHorizonRadiance[0] * 0.10
        ),
        static_cast<float>(
            sideHorizonRadiance[1] * 0.68 + sunwardHorizonRadiance[1] * 0.22 + antiSolarHorizonRadiance[1] * 0.10
        ),
        static_cast<float>(
            sideHorizonRadiance[2] * 0.68 + sunwardHorizonRadiance[2] * 0.22 + antiSolarHorizonRadiance[2] * 0.10
        ),
    };

    // Direct solar Beer-Lambert transmittance through Rayleigh, Mie aerosol, and Chappuis ozone columns
    // using Kasten & Young (1989) optical air mass and smooth solar angular disc horizon gate.
    const double sunElevationRadians = std::asin(std::clamp(sunElevationSine, -1.0, 1.0));
    const double solarDiscVisibility = evaluateSmoothstep(-0.016, 0.008, sunElevationSine);
    const double solarAirMass = evaluateKastenYoungOpticalAirMass(std::max(-0.012, sunElevationRadians));
    const double sunElevationDegrees = sunElevationRadians * 180.0 / kPi;
    const double horizonReddeningFactor = evaluateSmoothstep(3.5, -0.5, sunElevationDegrees);
    const double ozoneTangentMultiplier = 1.0 + horizonReddeningFactor * 1.45;
    constexpr std::array<double, 3> kHorizonAerosolSpectralShift = {-0.18, 0.12, 0.45};

    glm::vec3 directSolarRadiance{0.0f};
    for (int channelIndex = 0; channelIndex < 3; ++channelIndex) {
        const double totalZenithOpticalDepth =
            kRayleighSeaLevelScatteringPerMeter[channelIndex] * kRayleighScaleHeightMeters +
            kBaselineAerosolOpticalDepth *
                kAerosolSpectralScaling[channelIndex] *
                (1.0 + kHorizonAerosolSpectralShift[channelIndex] * horizonReddeningFactor) +
            kOzoneChappuisOpticalDepth[channelIndex] * ozoneTangentMultiplier;
        const double transmittance = std::exp(-totalZenithOpticalDepth * solarAirMass);
        directSolarRadiance[channelIndex] =
            static_cast<float>(transmittance * solarDiscVisibility * kDirectSolarIrradianceExposureScale);
    }

    // Physical sky dome hemisphere irradiance E = pi * L_dome with scotopic night visibility floor
    // (0.52 clear-sky hemisphere weight preserves cool-blue shadow legibility without washing out cast shadows).
    const glm::vec3 rawHemisphereIrradiance{
        static_cast<float>(
            (zenithRadiance[0] * 0.55 + azimuthWeightedHorizonRadiance.r * 0.45) * kPi * kSkyHemisphereIrradianceWeight
        ),
        static_cast<float>(
            (zenithRadiance[1] * 0.55 + azimuthWeightedHorizonRadiance.g * 0.45) * kPi * kSkyHemisphereIrradianceWeight
        ),
        static_cast<float>(
            (zenithRadiance[2] * 0.55 + azimuthWeightedHorizonRadiance.b * 0.45) * kPi * kSkyHemisphereIrradianceWeight
        ),
    };
    const float rawHemisphereLuminance =
        0.2126f * rawHemisphereIrradiance.r +
        0.7152f * rawHemisphereIrradiance.g +
        0.0722f * rawHemisphereIrradiance.b;
    const float nightFloorFadeWeight = std::exp(-rawHemisphereLuminance / 0.08f);
    const glm::vec3 skyAmbientIrradiance{
        rawHemisphereIrradiance.r + static_cast<float>(kNightScotopicVisibilityFloor[0]) * nightFloorFadeWeight,
        rawHemisphereIrradiance.g + static_cast<float>(kNightScotopicVisibilityFloor[1]) * nightFloorFadeWeight,
        rawHemisphereIrradiance.b + static_cast<float>(kNightScotopicVisibilityFloor[2]) * nightFloorFadeWeight,
    };
    const glm::vec3 skySunwardHorizonIrradiance{
        std::min(
            skyAmbientIrradiance.r * 1.50f,
            std::max(static_cast<float>(sunwardHorizonRadiance[0] * kPi * 0.50), skyAmbientIrradiance.r * 0.85f)
        ) + static_cast<float>(kNightScotopicVisibilityFloor[0]) * 0.1f * nightFloorFadeWeight,
        std::min(
            skyAmbientIrradiance.g * 1.50f,
            std::max(static_cast<float>(sunwardHorizonRadiance[1] * kPi * 0.50), skyAmbientIrradiance.g * 0.85f)
        ) + static_cast<float>(kNightScotopicVisibilityFloor[1]) * 0.1f * nightFloorFadeWeight,
        std::min(
            skyAmbientIrradiance.b * 1.50f,
            std::max(static_cast<float>(sunwardHorizonRadiance[2] * kPi * 0.50), skyAmbientIrradiance.b * 0.85f)
        ) + static_cast<float>(kNightScotopicVisibilityFloor[2]) * 0.1f * nightFloorFadeWeight,
    };
    const glm::vec3 skyAntiSolarHorizonIrradiance{
        std::min(
            skyAmbientIrradiance.r * 1.15f,
            std::max(static_cast<float>(antiSolarHorizonRadiance[0] * kPi * 0.44), skyAmbientIrradiance.r * 0.68f)
        ) + static_cast<float>(kNightScotopicVisibilityFloor[0]) * 0.08f * nightFloorFadeWeight,
        std::min(
            skyAmbientIrradiance.g * 1.15f,
            std::max(static_cast<float>(antiSolarHorizonRadiance[1] * kPi * 0.44), skyAmbientIrradiance.g * 0.68f)
        ) + static_cast<float>(kNightScotopicVisibilityFloor[1]) * 0.08f * nightFloorFadeWeight,
        std::min(
            skyAmbientIrradiance.b * 1.15f,
            std::max(static_cast<float>(antiSolarHorizonRadiance[2] * kPi * 0.44), skyAmbientIrradiance.b * 0.68f)
        ) + static_cast<float>(kNightScotopicVisibilityFloor[2]) * 0.08f * nightFloorFadeWeight,
    };

    // Ground bounce irradiance (~16% rock albedo bounce of sky + direct sun illuminating cliffs and concave faces).
    const glm::vec3 groundBounceIrradiance =
        (skyAmbientIrradiance + directSolarRadiance * std::max(static_cast<float>(sunElevationSine), 0.0f) * 0.50f) *
        glm::vec3{0.16f, 0.15f, 0.14f};

    // Calibrated AgX virtual-camera exposure adaptation (0.94 midday -> 1.48 night).
    const float daytimeAdaptationFactor = static_cast<float>(evaluateSmoothstep(-0.08, 0.20, sunElevationSine));
    const float calibratedExposure =
        kAgxNightExposure + (kAgxMiddayExposure - kAgxNightExposure) * daytimeAdaptationFactor;

    SkyLightingState lightingState{};
    lightingState.sunDirectionEnu = glm::vec3{
        static_cast<float>(apparentSunDirection.x),
        static_cast<float>(apparentSunDirection.y),
        static_cast<float>(apparentSunDirection.z),
    };
    lightingState.sunDirect = directSolarRadiance;
    lightingState.skyAmbient = skyAmbientIrradiance;
    lightingState.skySide = skySunwardHorizonIrradiance;
    lightingState.skyAnti = skyAntiSolarHorizonIrradiance;
    lightingState.groundBounce = groundBounceIrradiance;
    lightingState.exposure = calibratedExposure;
    lightingState.sunElevationSine = static_cast<float>(sunElevationSine);
    return lightingState;
}

} // namespace derivean::render::world
