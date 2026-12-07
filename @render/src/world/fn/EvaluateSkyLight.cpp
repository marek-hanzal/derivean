// Physical Rayleigh + Mie + Chappuis Ozone + Kasten-Young (1989) air mass + Bennett (1982) refraction
// directional solar, 3-lobe hemisphere sky irradiance, sunlit ground bounce, and calibrated AgX exposure
// (1:1 radiometric port of original DeRivean SkyLight.cpp, zero sky-dome draw).
#include "world/fn/EvaluateSkyLight.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <glm/geometric.hpp>

namespace derivean::render::world {

namespace {

constexpr double kPi = 3.14159265358979323846;
// Physical clear-sky direct-to-sky ratio (~5:1 CIE clear sky irradiance) calibrated for AgX 16.5 EV
// without post-pass SSGI/GTAO brightening so cast shadows read crisply against warm direct sunlight.
constexpr double kSunStrength = 4.60;
constexpr double kSkyDomeScale = 2.85;
constexpr std::array<double, 3> kCleanAir = {5.8e-6, 1.35e-5, 3.31e-5};
constexpr double kCleanAirHeight = 8400.0;
constexpr std::array<double, 3> kOzoneTau = {0.022, 0.036, 0.002};
constexpr std::array<double, 3> kNightAirglow = {0.0028, 0.0044, 0.0082};
constexpr std::array<double, 3> kNightFloor = {0.036, 0.048, 0.072};

double smooth(double edge0, double edge1, double value) noexcept {
    const double t = std::clamp((value - edge0) / (edge1 - edge0), 0.0, 1.0);
    return t * t * (3.0 - 2.0 * t);
}

// Dimensionless Kasten & Young (1989) relative optical air mass.
double rawOpticalAirMass(double elevationRadians) noexcept {
    const double deg = std::max(-1.0, elevationRadians * 180.0 / kPi);
    const double denom = std::sin(std::max(0.0, deg) * kPi / 180.0) + 0.50572 * std::pow(deg + 6.07995, -1.6364);
    return std::min(38.0, 1.0 / std::max(denom, 1.0e-3));
}

// Bennett (1982) atmospheric horizon refraction (radians).
double bennettRefractionRadians(double elevationRadians) noexcept {
    const double deg = elevationRadians * 180.0 / kPi;
    if (deg <= -2.5 || deg > 89.5) {
        return 0.0;
    }
    const double clamped = std::max(-0.5, deg);
    const double ramp = (deg >= -0.5) ? 1.0 : (deg + 2.5) / 2.0;
    const double sm = ramp * ramp * (3.0 - 2.0 * ramp);
    const double arcmin = 1.0 / std::tan((clamped + 7.31 / (clamped + 4.4)) * kPi / 180.0);
    return (arcmin / 60.0) * (kPi / 180.0) * sm;
}

glm::dvec3 applyBennettRefraction(const glm::dvec3& dir) noexcept {
    const double trueElev = std::asin(std::clamp(dir.y, -1.0, 1.0));
    const double refr = bennettRefractionRadians(trueElev);
    if (refr <= 1.0e-6) {
        return dir;
    }
    const double appElev = std::min(kPi * 0.5 - 1.0e-5, trueElev + refr);
    const double horiz = std::hypot(dir.x, dir.z);
    if (horiz <= 1.0e-6) {
        return dir;
    }
    const double s = std::cos(appElev) / horiz;
    return glm::dvec3{dir.x * s, std::sin(appElev), dir.z * s};
}

// Single + multiple scattering Rayleigh + Mie + Chappuis Ozone sky dome radiance sample.
std::array<double, 3> samplePhysicalSky(double viewY, double sunY, double cosTheta, double hazeCol) noexcept {
    const double sunDeg = std::asin(std::clamp(sunY, -1.0, 1.0)) * 180.0 / kPi;
    const double twilight = (sunDeg >= 0.0) ? 1.0 : std::exp(sunDeg * 0.34);
    if (twilight < 1.0e-5) {
        return kNightAirglow;
    }

    const double sunMass = rawOpticalAirMass(std::max(-0.012, std::asin(std::max(-0.012, sunY))));
    const double viewMass = rawOpticalAirMass(std::asin(std::max(0.015, viewY)));

    const double pRay = 0.75 * (1.0 + cosTheta * cosTheta);
    constexpr double g = 0.72;
    const double pMie = ((1.0 - g * g) / std::pow(std::max(0.04, 1.0 + g * g - 2.0 * g * cosTheta), 1.5)) * 0.22;

    const double lowSun = std::exp(-std::max(0.0, sunDeg) / 9.0);
    const double crimsonWindow = smooth(4.2, -0.6, sunDeg) * smooth(-6.5, -1.8, sunDeg);
    const double aeroRedden = std::min(1.6, 0.35 + hazeCol * 4.5);
    const double scale = kSkyDomeScale * 0.44 * twilight;

    const double ozWindow = smooth(5.0, -0.5, sunDeg) * smooth(-16.0, -7.0, sunDeg);
    const double ozGauss =
        std::exp(-std::pow((sunDeg + 3.8) / 4.2, 2.0)) * ozWindow * std::exp(-hazeCol * 0.5) * (0.38 + 0.62 * viewY);
    const double cervankyArch =
        crimsonWindow * aeroRedden * std::pow(std::max(0.0, cosTheta), 2.2) * std::exp(-std::max(0.0, viewY) * 4.8);

    constexpr std::array<double, 3> hazeSpec = {0.82, 1.0, 1.24};
    constexpr std::array<double, 3> hazeAlbedo = {0.92, 0.90, 0.87};
    constexpr std::array<double, 3> angstrom = {0.78, 1.05, 1.48};
    constexpr std::array<double, 3> ozTint = {0.006, 0.012, 0.026};
    constexpr std::array<double, 3> cervTint = {0.24, 0.032, 0.055};

    std::array<double, 3> out{};
    for (int c = 0; c < 3; ++c) {
        const double tauR = kCleanAir[c] * kCleanAirHeight;
        const double tauM = hazeCol * hazeSpec[c] * (1.0 + crimsonWindow * (angstrom[c] - 1.0));
        const double tauO3 = kOzoneTau[c];
        const double sunTrans =
            std::exp(-(tauR + tauM * 0.95 + tauO3 * (1.0 + lowSun * 2.1 + crimsonWindow * 1.4)) * sunMass);
        const double rayScat = (1.0 - std::exp(-tauR * viewMass)) * pRay;
        const double mieScat = (1.0 - std::exp(-tauM * viewMass)) * pMie * hazeAlbedo[c] * (1.0 + lowSun * 0.65);
        const double multiScat =
            (1.0 - std::exp(-(tauR * 0.65 + tauM * 0.45) * viewMass)) * 0.28 * std::exp(-tauO3 * sunMass * 0.8);
        const double ozTwi = ozGauss * ozTint[c];
        const double cerv = cervankyArch * cervTint[c];
        out[c] = (sunTrans * (rayScat + mieScat) + multiScat * std::max(0.08, sunTrans)) * scale +
                 ozTwi + cerv + kNightAirglow[c];
    }
    return out;
}

} // namespace

SkyLightingState evaluateSkyLighting(const glm::vec3& sunDirectionEnu) noexcept {
    glm::dvec3 sunRaw{
        static_cast<double>(sunDirectionEnu.x),
        static_cast<double>(sunDirectionEnu.y),
        static_cast<double>(sunDirectionEnu.z),
    };
    if (glm::length(sunRaw) < 1.0e-6) {
        sunRaw = glm::dvec3{0.4, 0.85, 0.35};
    }
    sunRaw = applyBennettRefraction(glm::normalize(sunRaw));

    const double sunY = sunRaw.y;
    const double sunHoriz = std::sqrt(std::max(0.0, 1.0 - sunY * sunY));
    constexpr double kBaselineHazeCol = 0.024;

    const auto zenith = samplePhysicalSky(1.0, sunY, std::max(0.0, sunY), kBaselineHazeCol);
    const auto horSunWide = samplePhysicalSky(0.14, sunY, sunHoriz * 0.62 + sunY * 0.14, kBaselineHazeCol);
    const auto horSide = samplePhysicalSky(0.08, sunY, 0.0, kBaselineHazeCol);
    const auto horAntiWide = samplePhysicalSky(0.14, sunY, -sunHoriz * 0.62 + sunY * 0.14, kBaselineHazeCol);

    const glm::vec3 horizonCol{
        static_cast<float>(horSide[0] * 0.68 + horSunWide[0] * 0.22 + horAntiWide[0] * 0.10),
        static_cast<float>(horSide[1] * 0.68 + horSunWide[1] * 0.22 + horAntiWide[1] * 0.10),
        static_cast<float>(horSide[2] * 0.68 + horSunWide[2] * 0.22 + horAntiWide[2] * 0.10),
    };

    const double sunElevRad = std::asin(std::clamp(sunY, -1.0, 1.0));
    const double discGate = std::clamp((sunY + 0.016) / 0.024, 0.0, 1.0);
    const double discSmooth = discGate * discGate * (3.0 - 2.0 * discGate);
    const double sunMass = rawOpticalAirMass(std::max(-0.012, sunElevRad));
    const double sunDeg = sunElevRad * 180.0 / kPi;
    const double horizonRed = smooth(3.5, -0.5, sunDeg);
    const double o3Tan = 1.0 + horizonRed * 1.45;
    constexpr std::array<double, 3> hazeSpec = {0.82, 1.0, 1.24};
    constexpr std::array<double, 3> redShift = {-0.18, 0.12, 0.45};

    glm::vec3 sunDirect{0.0f};
    for (int c = 0; c < 3; ++c) {
        const double trans = std::exp(-(kCleanAir[c] * kCleanAirHeight +
                                        kBaselineHazeCol * hazeSpec[c] * (1.0 + redShift[c] * horizonRed) +
                                        kOzoneTau[c] * o3Tan) * sunMass);
        sunDirect[c] = static_cast<float>(trans * discSmooth * kSunStrength);
    }

    // Physical sky dome hemisphere irradiance E = pi * L_dome with scotopic night legibility floor
    // (0.52 clear-sky hemisphere weight preserves cool-blue shadow legibility without washing out cast shadows).
    const glm::vec3 rawAmb{
        static_cast<float>((zenith[0] * 0.55 + horizonCol.r * 0.45) * kPi * 0.52),
        static_cast<float>((zenith[1] * 0.55 + horizonCol.g * 0.45) * kPi * 0.52),
        static_cast<float>((zenith[2] * 0.55 + horizonCol.b * 0.45) * kPi * 0.52),
    };
    const float rawLum = 0.2126f * rawAmb.r + 0.7152f * rawAmb.g + 0.0722f * rawAmb.b;
    const float floorFade = std::exp(-rawLum / 0.08f);
    const glm::vec3 skyAmb{
        rawAmb.r + static_cast<float>(kNightFloor[0]) * floorFade,
        rawAmb.g + static_cast<float>(kNightFloor[1]) * floorFade,
        rawAmb.b + static_cast<float>(kNightFloor[2]) * floorFade,
    };
    const glm::vec3 skySide{
        std::min(skyAmb.r * 1.50f, std::max(static_cast<float>(horSunWide[0] * kPi * 0.50), skyAmb.r * 0.85f)) +
            static_cast<float>(kNightFloor[0]) * 0.1f * floorFade,
        std::min(skyAmb.g * 1.50f, std::max(static_cast<float>(horSunWide[1] * kPi * 0.50), skyAmb.g * 0.85f)) +
            static_cast<float>(kNightFloor[1]) * 0.1f * floorFade,
        std::min(skyAmb.b * 1.50f, std::max(static_cast<float>(horSunWide[2] * kPi * 0.50), skyAmb.b * 0.85f)) +
            static_cast<float>(kNightFloor[2]) * 0.1f * floorFade,
    };
    const glm::vec3 skyAnti{
        std::min(skyAmb.r * 1.15f, std::max(static_cast<float>(horAntiWide[0] * kPi * 0.44), skyAmb.r * 0.68f)) +
            static_cast<float>(kNightFloor[0]) * 0.08f * floorFade,
        std::min(skyAmb.g * 1.15f, std::max(static_cast<float>(horAntiWide[1] * kPi * 0.44), skyAmb.g * 0.68f)) +
            static_cast<float>(kNightFloor[1]) * 0.08f * floorFade,
        std::min(skyAmb.b * 1.15f, std::max(static_cast<float>(horAntiWide[2] * kPi * 0.44), skyAmb.b * 0.68f)) +
            static_cast<float>(kNightFloor[2]) * 0.08f * floorFade,
    };

    // Ground bounce irradiance (~16% albedo bounce of sky + sun illuminating cliffs and concave faces).
    const glm::vec3 groundBounce =
        (skyAmb + sunDirect * std::max(static_cast<float>(sunY), 0.0f) * 0.50f) * glm::vec3{0.16f, 0.15f, 0.14f};

    // Calibrated AgX exposure (~0.94 crisp midday -> ~1.48 night adaptation, exact match to original DeRivean).
    const float dayFactor = static_cast<float>(smooth(-0.08, 0.20, sunY));
    const float exposure = 1.48f + (0.94f - 1.48f) * dayFactor;

    SkyLightingState state{};
    state.sunDirectionEnu = glm::vec3{
        static_cast<float>(sunRaw.x),
        static_cast<float>(sunRaw.y),
        static_cast<float>(sunRaw.z),
    };
    state.sunDirect = sunDirect;
    state.skyAmbient = skyAmb;
    state.skySide = skySide;
    state.skyAnti = skyAnti;
    state.groundBounce = groundBounce;
    state.exposure = exposure;
    state.sunElevationSine = static_cast<float>(sunY);
    return state;
}

} // namespace derivean::render::world
