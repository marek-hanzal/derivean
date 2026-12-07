// Cohesive pressure-gated physical Rayleigh + Mie + Chappuis Ozone + Kasten-Young (1989) air mass +
// Bennett (1982) refraction directional solar irradiance, 3-lobe hemisphere sky fill, sunlit ground
// bounce, and calibrated AgX exposure mirrored in ContinuumSurface.frag.slang for orbit-to-surface
// parity across vacuum (0 Pa) through dense atmospheres (Bruneton & Neyret 2008) (494 lines).
#include "world/fn/EvaluateSkyLight.hpp"

#include "world/fn/AtmosphericOpticalDepth.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <glm/geometric.hpp>

namespace derivean::render::world {

namespace {

constexpr double kPi = 3.14159265358979323846;

// --- Physically measured / literature-derived atmospheric optical constants ---
// Aerosol Mie single-scattering albedo and Henyey-Greenstein asymmetry parameter g (Henyey & Greenstein 1941).
constexpr std::array<double, 3> kAerosolSingleScatteringAlbedo = {0.92, 0.90, 0.87};
constexpr double kAerosolPhaseAsymmetry = 0.72;
constexpr double kAerosolPhaseAsymmetrySquared = kAerosolPhaseAsymmetry * kAerosolPhaseAsymmetry;
// Maximum horizon relative optical air mass [dimensionless] at -1 deg apparent elevation (Kasten & Young 1989).
constexpr double kMaximumOpticalAirMass = 38.0;
// IAU 2015 1 AU solar angular radius sine (~0.2665 deg) matching SkyDome.frag.slang.
constexpr double kSolarAngularRadiusSine = 0.00465047;
// Upper clamp on refractive pressure scaling to keep apparent solar elevation bounded under dense atmospheres.
constexpr double kMaximumRefractionPressureScale = 10.0;

// --- Visual exposure & look-development calibration constants (AgX 16.5 EV display transform) ---
// Direct solar irradiance exposure scale [radiance units] establishing a ~5:1 clear-sky direct-to-sky
// irradiance ratio for AgX 16.5 EV headroom without post-pass SSGI brightening.
constexpr double kDirectSolarIrradianceExposureScale = 4.60;
// Sky dome radiance exposure scale and hemisphere irradiance integration weight [dimensionless].
constexpr double kSkyDomeRadianceExposureScale = 2.85;
constexpr double kSkyHemisphereIrradianceWeight = 0.52;
// Atmospheric night airglow and scotopic sky fill [radiance units] scaled strictly by atmospheric presence
// so vacuum (0 Pa) planets receive zero atmospheric night fill on cold terrain.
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

// Bennett (1982) atmospheric horizon refraction [radians] for true solar elevation [radians] at 1 bar.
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

glm::dvec3 applyBennettAtmosphericRefraction(
    const glm::dvec3& trueDirection,
    double atmosphericOpticalDepthScale
) noexcept {
    if (atmosphericOpticalDepthScale <= 1.0e-6) {
        return trueDirection;
    }
    const double trueElevationRadians = std::asin(std::clamp(trueDirection.y, -1.0, 1.0));
    const double refractionPressureScale = std::min(atmosphericOpticalDepthScale, kMaximumRefractionPressureScale);
    const double refractionRadians = evaluateBennettRefractionRadians(trueElevationRadians) * refractionPressureScale;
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

// Sun-dependent optical-depth and scattering factors precomputed once per frame and shared across
// zenith, sunward horizon, side horizon, anti-solar horizon, and direct Beer-Lambert transmittance.
struct PreparedSolarAtmosphereColumn {
    double sunElevationDegrees = 0.0;
    double solarAirMass = 1.0;
    double radianceScale = 0.0;
    double twilightHorizonArchFactor = 0.0;
    double ozoneTwilightBase = 0.0;
    double atmosphericPresence = 0.0;
    bool isNightOnly = true;
    std::array<double, 3> rayleighOpticalDepth{};
    std::array<double, 3> mieOpticalDepth{};
    std::array<double, 3> ozoneOpticalDepth{};
    std::array<double, 3> solarTransmittance{};
    std::array<double, 3> mieScatteringWeight{};
    std::array<double, 3> multiScatterWeight{};
    std::array<double, 3> multiScatterOpticalDepth{};
    std::array<double, 3> scaledNightAirglow{};
};

struct PreparedViewElevationOpticalExtinction {
    double viewElevationSine = 0.0;
    double horizonArchElevationDecay = 0.0;
    std::array<double, 3> rayleighExtinction{};
    std::array<double, 3> mieExtinction{};
    std::array<double, 3> multiScatterExtinction{};
};

PreparedSolarAtmosphereColumn prepareSolarAtmosphereColumn(
    double sunElevationSine,
    double atmosphericOpticalDepthScale,
    double atmosphericPresence,
    double solarIrradianceScale
) noexcept {
    PreparedSolarAtmosphereColumn column{};
    column.atmosphericPresence = atmosphericPresence;
    const double clampedSolarScale = std::max(0.0, solarIrradianceScale);
    const double solarAirglowPresence = atmosphericPresence * std::clamp(clampedSolarScale, 0.0, 1.0);
    const double sunElevationRadians = std::asin(std::clamp(sunElevationSine, -1.0, 1.0));
    column.sunElevationDegrees = sunElevationRadians * 180.0 / kPi;
    column.solarAirMass = evaluateKastenYoungOpticalAirMass(std::max(-0.012, sunElevationRadians));
    for (int channelIndex = 0; channelIndex < 3; ++channelIndex) {
        column.rayleighOpticalDepth[channelIndex] =
            seaLevelRayleighScatteringPerMeter[channelIndex] *
            referenceAtmosphericScaleHeightMeters *
            atmosphericOpticalDepthScale;
        column.ozoneOpticalDepth[channelIndex] =
            ozoneChappuisOpticalDepthAtOneBar[channelIndex] * atmosphericOpticalDepthScale;
        // Atmospheric airglow (UV photodissociation / chemiluminescence) requires a non-zero solar energy source (#126 P2).
        column.scaledNightAirglow[channelIndex] = kNightAirglowRadiance[channelIndex] * solarAirglowPresence;
    }

    const double twilightAttenuation =
        (column.sunElevationDegrees >= 0.0) ? 1.0 : std::exp(column.sunElevationDegrees * 0.34);
    if (twilightAttenuation < 1.0e-5 || clampedSolarScale <= 1.0e-9) {
        column.isNightOnly = true;
        return column;
    }
    column.isNightOnly = false;

    const double aerosolOpticalDepth = baselineAerosolOpticalDepthAtOneBar * atmosphericOpticalDepthScale;
    const double lowSunFactor = std::exp(-std::max(0.0, column.sunElevationDegrees) / 9.0);
    const double twilightHorizonWindow =
        evaluateSmoothstep(4.2, -0.6, column.sunElevationDegrees) *
        evaluateSmoothstep(-6.5, -1.8, column.sunElevationDegrees);
    const double aerosolReddening = std::min(1.6, 0.35 + aerosolOpticalDepth * 4.5);
    column.radianceScale = kSkyDomeRadianceExposureScale * 0.44 * twilightAttenuation * clampedSolarScale;
    column.twilightHorizonArchFactor =
        twilightHorizonWindow * aerosolReddening * atmosphericPresence * clampedSolarScale;

    const double ozoneTwilightWindow =
        evaluateSmoothstep(5.0, -0.5, column.sunElevationDegrees) *
        evaluateSmoothstep(-16.0, -7.0, column.sunElevationDegrees);
    if (ozoneTwilightWindow > 0.0) {
        const double ozoneOffset = (column.sunElevationDegrees + 3.8) / 4.2;
        column.ozoneTwilightBase =
            std::exp(-ozoneOffset * ozoneOffset) *
            ozoneTwilightWindow *
            std::exp(-aerosolOpticalDepth * 0.5) *
            atmosphericPresence *
            clampedSolarScale;
    }

    constexpr std::array<double, 3> kTwilightAngstromRatios = {0.78, 1.05, 1.48};
    const double ozoneSolarMultiplier = 1.0 + lowSunFactor * 2.1 + twilightHorizonWindow * 1.4;
    const double mieLowSunBoost = 1.0 + lowSunFactor * 0.65;
    for (int channelIndex = 0; channelIndex < 3; ++channelIndex) {
        const double mieDepth =
            aerosolOpticalDepth *
            aerosolSpectralScaling[channelIndex] *
            (1.0 + twilightHorizonWindow * (kTwilightAngstromRatios[channelIndex] - 1.0));
        column.mieOpticalDepth[channelIndex] = mieDepth;
        const double transmittance = std::exp(
            -(column.rayleighOpticalDepth[channelIndex] +
              mieDepth * 0.95 +
              column.ozoneOpticalDepth[channelIndex] * ozoneSolarMultiplier) *
            column.solarAirMass
        );
        column.solarTransmittance[channelIndex] = transmittance;
        column.mieScatteringWeight[channelIndex] =
            transmittance * kAerosolSingleScatteringAlbedo[channelIndex] * mieLowSunBoost;
        column.multiScatterOpticalDepth[channelIndex] =
            column.rayleighOpticalDepth[channelIndex] * 0.65 + mieDepth * 0.45;
        column.multiScatterWeight[channelIndex] =
            0.28 *
            std::exp(-column.ozoneOpticalDepth[channelIndex] * column.solarAirMass * 0.8) *
            std::max(0.08, transmittance);
    }
    return column;
}

PreparedViewElevationOpticalExtinction prepareViewElevationOpticalExtinction(
    const PreparedSolarAtmosphereColumn& column,
    double viewElevationSine,
    double viewAirMass,
    double horizonArchElevationDecay
) noexcept {
    PreparedViewElevationOpticalExtinction prepared{};
    prepared.viewElevationSine = viewElevationSine;
    prepared.horizonArchElevationDecay = horizonArchElevationDecay;
    for (int channelIndex = 0; channelIndex < 3; ++channelIndex) {
        prepared.rayleighExtinction[channelIndex] =
            1.0 - std::exp(-column.rayleighOpticalDepth[channelIndex] * viewAirMass);
        prepared.mieExtinction[channelIndex] =
            1.0 - std::exp(-column.mieOpticalDepth[channelIndex] * viewAirMass);
        prepared.multiScatterExtinction[channelIndex] =
            1.0 - std::exp(-column.multiScatterOpticalDepth[channelIndex] * viewAirMass);
    }
    return prepared;
}

std::array<double, 3> evaluatePreparedSkySample(
    const PreparedSolarAtmosphereColumn& column,
    const PreparedViewElevationOpticalExtinction& viewExtinction,
    double scatteringCosine
) noexcept {
    const double rayleighPhase = 0.75 * (1.0 + scatteringCosine * scatteringCosine);
    const double miePhaseDenominator =
        std::max(0.04, 1.0 + kAerosolPhaseAsymmetrySquared - 2.0 * kAerosolPhaseAsymmetry * scatteringCosine);
    const double miePhase =
        ((1.0 - kAerosolPhaseAsymmetrySquared) / (miePhaseDenominator * std::sqrt(miePhaseDenominator))) * 0.22;

    const double ozoneElevationWeight = column.ozoneTwilightBase * (0.38 + 0.62 * viewExtinction.viewElevationSine);
    const double horizonArchWeight =
        (column.twilightHorizonArchFactor > 0.0 && scatteringCosine > 0.0)
            ? (column.twilightHorizonArchFactor *
               std::pow(scatteringCosine, 2.2) *
               viewExtinction.horizonArchElevationDecay)
            : 0.0;

    constexpr std::array<double, 3> kOzoneTwilightTint = {0.006, 0.012, 0.026};
    constexpr std::array<double, 3> kTwilightHorizonArchTint = {0.24, 0.032, 0.055};

    std::array<double, 3> skyRadiance{};
    for (int channelIndex = 0; channelIndex < 3; ++channelIndex) {
        const double singleScatter =
            column.solarTransmittance[channelIndex] * viewExtinction.rayleighExtinction[channelIndex] * rayleighPhase +
            column.mieScatteringWeight[channelIndex] * viewExtinction.mieExtinction[channelIndex] * miePhase;
        const double multipleScatter =
            column.multiScatterWeight[channelIndex] * viewExtinction.multiScatterExtinction[channelIndex];
        skyRadiance[channelIndex] =
            (singleScatter + multipleScatter) * column.radianceScale +
            ozoneElevationWeight * kOzoneTwilightTint[channelIndex] +
            horizonArchWeight * kTwilightHorizonArchTint[channelIndex] +
            column.scaledNightAirglow[channelIndex];
    }
    return skyRadiance;
}

} // namespace

glm::vec3 applyBennettAtmosphericRefractionToDirection(
    const glm::vec3& trueSunDirectionEnu,
    double atmosphericColumnScale
) noexcept {
    glm::dvec3 trueDirection{
        static_cast<double>(trueSunDirectionEnu.x),
        static_cast<double>(trueSunDirectionEnu.y),
        static_cast<double>(trueSunDirectionEnu.z),
    };
    if (glm::length(trueDirection) < 1.0e-6) {
        trueDirection = glm::dvec3{0.4, 0.85, 0.35};
    }
    const glm::dvec3 refracted =
        applyBennettAtmosphericRefraction(glm::normalize(trueDirection), atmosphericColumnScale);
    return glm::vec3{
        static_cast<float>(refracted.x),
        static_cast<float>(refracted.y),
        static_cast<float>(refracted.z),
    };
}

SkyLightingState evaluateSkyLighting(
    const glm::vec3& sunDirectionEnu,
    double surfaceAtmosphericPressurePascals,
    double solarIrradianceScale
) noexcept {
    const double clampedSolarIrradianceScale = std::max(0.0, solarIrradianceScale);
    const double atmosphericOpticalDepthScale =
        computeSurfaceAtmosphericOpticalDepthScale(surfaceAtmosphericPressurePascals);
    const double atmosphericPresence = std::clamp(atmosphericOpticalDepthScale, 0.0, 1.0);

    glm::dvec3 apparentSunDirection{
        static_cast<double>(sunDirectionEnu.x),
        static_cast<double>(sunDirectionEnu.y),
        static_cast<double>(sunDirectionEnu.z),
    };
    if (glm::length(apparentSunDirection) < 1.0e-6) {
        apparentSunDirection = glm::dvec3{0.4, 0.85, 0.35};
    }
    apparentSunDirection =
        applyBennettAtmosphericRefraction(glm::normalize(apparentSunDirection), atmosphericOpticalDepthScale);

    const double sunElevationSine = apparentSunDirection.y;
    const double sunHorizontalCosine = std::sqrt(std::max(0.0, 1.0 - sunElevationSine * sunElevationSine));

    // Solar angular radius at 1 AU = 0.00465047 rad (~0.2665 deg); in vacuum the horizon cut follows the
    // geometric disc directly, while a 1-bar atmosphere adds refractive/twilight limb softening.
    const double horizonFadeLowerSine =
        -kSolarAngularRadiusSine + (-0.016 - (-kSolarAngularRadiusSine)) * atmosphericPresence;
    const double horizonFadeUpperSine =
        kSolarAngularRadiusSine + (0.008 - kSolarAngularRadiusSine) * atmosphericPresence;
    const double solarDiscVisibility =
        evaluateSmoothstep(horizonFadeLowerSine, horizonFadeUpperSine, sunElevationSine);

    std::array<double, 3> zenithRadiance{0.0, 0.0, 0.0};
    std::array<double, 3> sunwardHorizonRadiance{0.0, 0.0, 0.0};
    std::array<double, 3> sideHorizonRadiance{0.0, 0.0, 0.0};
    std::array<double, 3> antiSolarHorizonRadiance{0.0, 0.0, 0.0};
    glm::vec3 directSolarRadiance{0.0f};

    if (atmosphericOpticalDepthScale <= 1.0e-6) {
        if (solarDiscVisibility > 0.0 && clampedSolarIrradianceScale > 0.0) {
            const float unattenuatedSolarIrradiance = static_cast<float>(
                solarDiscVisibility * kDirectSolarIrradianceExposureScale * clampedSolarIrradianceScale
            );
            directSolarRadiance =
                glm::vec3{unattenuatedSolarIrradiance, unattenuatedSolarIrradiance, unattenuatedSolarIrradiance};
        }
    } else {
        const PreparedSolarAtmosphereColumn preparedColumn = prepareSolarAtmosphereColumn(
            sunElevationSine, atmosphericOpticalDepthScale, atmosphericPresence, clampedSolarIrradianceScale
        );

        if (preparedColumn.isNightOnly) {
            zenithRadiance = preparedColumn.scaledNightAirglow;
            sunwardHorizonRadiance = preparedColumn.scaledNightAirglow;
            sideHorizonRadiance = preparedColumn.scaledNightAirglow;
            antiSolarHorizonRadiance = preparedColumn.scaledNightAirglow;
        } else {
            // Process-once exact Kasten & Young (1989) air masses and exp(-4.8 * viewElevationSine) at the
            // three fixed hemisphere sampling elevations: sin(alpha) = 1.0, 0.14, 0.08.
            static const double kZenithViewAirMass = evaluateKastenYoungOpticalAirMass(std::asin(1.0));
            static const double kHorizon14ViewAirMass = evaluateKastenYoungOpticalAirMass(std::asin(0.14));
            static const double kHorizon08ViewAirMass = evaluateKastenYoungOpticalAirMass(std::asin(0.08));
            static const double kZenithArchDecay = std::exp(-4.8 * 1.0);
            static const double kHorizon14ArchDecay = std::exp(-4.8 * 0.14);
            static const double kHorizon08ArchDecay = std::exp(-4.8 * 0.08);

            const PreparedViewElevationOpticalExtinction zenithExtinction =
                prepareViewElevationOpticalExtinction(preparedColumn, 1.0, kZenithViewAirMass, kZenithArchDecay);
            const PreparedViewElevationOpticalExtinction horizon14Extinction =
                prepareViewElevationOpticalExtinction(preparedColumn, 0.14, kHorizon14ViewAirMass, kHorizon14ArchDecay);
            const PreparedViewElevationOpticalExtinction horizon08Extinction =
                prepareViewElevationOpticalExtinction(preparedColumn, 0.08, kHorizon08ViewAirMass, kHorizon08ArchDecay);

            zenithRadiance =
                evaluatePreparedSkySample(preparedColumn, zenithExtinction, std::max(0.0, sunElevationSine));
            sunwardHorizonRadiance = evaluatePreparedSkySample(
                preparedColumn, horizon14Extinction, sunHorizontalCosine * 0.62 + sunElevationSine * 0.14
            );
            sideHorizonRadiance = evaluatePreparedSkySample(preparedColumn, horizon08Extinction, 0.0);
            antiSolarHorizonRadiance = evaluatePreparedSkySample(
                preparedColumn, horizon14Extinction, -sunHorizontalCosine * 0.62 + sunElevationSine * 0.14
            );
        }

        if (solarDiscVisibility > 0.0 && clampedSolarIrradianceScale > 0.0) {
            const double horizonReddeningFactor = evaluateSmoothstep(3.5, -0.5, preparedColumn.sunElevationDegrees);
            const double ozoneTangentMultiplier = 1.0 + horizonReddeningFactor * 1.45;
            const double aerosolOpticalDepth = baselineAerosolOpticalDepthAtOneBar * atmosphericOpticalDepthScale;
            constexpr std::array<double, 3> kHorizonAerosolSpectralShift = {-0.18, 0.12, 0.45};

            for (int channelIndex = 0; channelIndex < 3; ++channelIndex) {
                const double totalZenithOpticalDepth =
                    preparedColumn.rayleighOpticalDepth[channelIndex] +
                    aerosolOpticalDepth *
                        aerosolSpectralScaling[channelIndex] *
                        (1.0 + kHorizonAerosolSpectralShift[channelIndex] * horizonReddeningFactor) +
                    preparedColumn.ozoneOpticalDepth[channelIndex] * ozoneTangentMultiplier;
                const double transmittance = std::exp(-totalZenithOpticalDepth * preparedColumn.solarAirMass);
                directSolarRadiance[channelIndex] = static_cast<float>(
                    transmittance * solarDiscVisibility * kDirectSolarIrradianceExposureScale * clampedSolarIrradianceScale
                );
            }
        }
    }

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

    // Physical sky dome hemisphere irradiance E = pi * L_dome with pressure-gated atmospheric night fill
    // (0.52 clear-sky hemisphere weight preserves cool-blue shadow legibility at 1 bar while vanishing at 0 Pa).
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
    // Couple night atmospheric airglow / scotopic fill strictly to both atmospheric presence AND
    // authoritative solar energy so a 0 W/m^2 world remains completely dark even at 1 bar (#126 P2).
    const double solarDrivenAtmosphericPresence =
        atmosphericPresence * std::clamp(clampedSolarIrradianceScale, 0.0, 1.0);
    const float atmosphericNightFloorWeight =
        std::exp(-rawHemisphereLuminance / 0.08f) * static_cast<float>(solarDrivenAtmosphericPresence);
    const glm::vec3 skyAmbientIrradiance{
        rawHemisphereIrradiance.r + static_cast<float>(kNightScotopicVisibilityFloor[0]) * atmosphericNightFloorWeight,
        rawHemisphereIrradiance.g + static_cast<float>(kNightScotopicVisibilityFloor[1]) * atmosphericNightFloorWeight,
        rawHemisphereIrradiance.b + static_cast<float>(kNightScotopicVisibilityFloor[2]) * atmosphericNightFloorWeight,
    };
    const glm::vec3 skySunwardHorizonIrradiance{
        std::min(
            skyAmbientIrradiance.r * 1.50f,
            std::max(static_cast<float>(sunwardHorizonRadiance[0] * kPi * 0.50), skyAmbientIrradiance.r * 0.85f)
        ) + static_cast<float>(kNightScotopicVisibilityFloor[0]) * 0.1f * atmosphericNightFloorWeight,
        std::min(
            skyAmbientIrradiance.g * 1.50f,
            std::max(static_cast<float>(sunwardHorizonRadiance[1] * kPi * 0.50), skyAmbientIrradiance.g * 0.85f)
        ) + static_cast<float>(kNightScotopicVisibilityFloor[1]) * 0.1f * atmosphericNightFloorWeight,
        std::min(
            skyAmbientIrradiance.b * 1.50f,
            std::max(static_cast<float>(sunwardHorizonRadiance[2] * kPi * 0.50), skyAmbientIrradiance.b * 0.85f)
        ) + static_cast<float>(kNightScotopicVisibilityFloor[2]) * 0.1f * atmosphericNightFloorWeight,
    };
    const glm::vec3 skyAntiSolarHorizonIrradiance{
        std::min(
            skyAmbientIrradiance.r * 1.15f,
            std::max(static_cast<float>(antiSolarHorizonRadiance[0] * kPi * 0.44), skyAmbientIrradiance.r * 0.68f)
        ) + static_cast<float>(kNightScotopicVisibilityFloor[0]) * 0.08f * atmosphericNightFloorWeight,
        std::min(
            skyAmbientIrradiance.g * 1.15f,
            std::max(static_cast<float>(antiSolarHorizonRadiance[1] * kPi * 0.44), skyAmbientIrradiance.g * 0.68f)
        ) + static_cast<float>(kNightScotopicVisibilityFloor[1]) * 0.08f * atmosphericNightFloorWeight,
        std::min(
            skyAmbientIrradiance.b * 1.15f,
            std::max(static_cast<float>(antiSolarHorizonRadiance[2] * kPi * 0.44), skyAmbientIrradiance.b * 0.68f)
        ) + static_cast<float>(kNightScotopicVisibilityFloor[2]) * 0.08f * atmosphericNightFloorWeight,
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
