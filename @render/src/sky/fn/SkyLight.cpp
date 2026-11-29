// Cohesive physical Rayleigh + Mie + Chappuis Ozone + cervanky sky radiometry, AgX exposure, ice-halo optics & transient light (~320 lines).
#include "sky/fn/SkyLight.hpp"
#include "weather/fn/VolcanoFx.hpp"

#include <algorithm>
#include <array>
#include <cmath>

namespace derivean::render {
namespace {

constexpr double kPi = 3.14159265358979323846;
constexpr double kSunStrength = 2.85;
constexpr std::array<double, 3> kCleanAir = {5.8e-6, 1.35e-5, 3.31e-5};
constexpr double kCleanAirHeight = 8400.0;
constexpr std::array<double, 3> kOzoneTau = {0.022, 0.036, 0.002};
constexpr std::array<double, 3> kNightAirglow = {0.0028, 0.0044, 0.0082};
constexpr std::array<double, 3> kNightFloor = {0.036, 0.048, 0.072};

double smooth(double a, double b, double x) {
    const double t = std::clamp((x - a) / (b - a), 0.0, 1.0);
    return t * t * (3.0 - 2.0 * t);
}

// Dimensionless Kasten-Young (1989) optical air mass (without altitude density, so callers apply density ONCE; DREV-048).
double rawOpticalAirMass(double elevRad) {
    const double deg = std::max(-1.0, elevRad * 180.0 / kPi);
    const double denom = std::sin(std::max(0.0, deg) * kPi / 180.0) + 0.50572 * std::pow(deg + 6.07995, -1.6364);
    return std::min(38.0, 1.0 / std::max(denom, 1e-3));
}

double bennettRefractionRad(double elevRad, double altitudeM) {
    const double deg = elevRad * 180.0 / kPi;
    if (deg <= -2.5 || deg > 89.5) return 0.0;
    const double pScale = std::exp(-std::max(0.0, altitudeM) / 8500.0);
    if (pScale < 1e-4) return 0.0;
    const double clamped = std::max(-0.5, deg);
    const double ramp = deg >= -0.5 ? 1.0 : (deg + 2.5) / 2.0;
    const double sm = ramp * ramp * (3.0 - 2.0 * ramp);
    const double arcmin = 1.0 / std::tan((clamped + 7.31 / (clamped + 4.4)) * kPi / 180.0);
    return (arcmin / 60.0) * (kPi / 180.0) * pScale * sm;
}

// Shared Bennett atmospheric refraction applied identically to Sun and Moon so low-horizon eclipses coincide (DREV-030).
glm::dvec3 applyBennettRefraction(glm::dvec3 dir, double altitudeM) {
    const double trueElev = std::asin(std::clamp(dir.y, -1.0, 1.0));
    const double refr = bennettRefractionRad(trueElev, altitudeM);
    if (refr <= 1e-6) return dir;
    const double appElev = std::min(kPi * 0.5 - 1e-5, trueElev + refr);
    const double horiz = std::hypot(dir.x, dir.z);
    if (horiz <= 1e-6) return dir;
    const double s = std::cos(appElev) / horiz;
    return glm::dvec3(dir.x * s, std::sin(appElev), dir.z * s);
}

std::array<double, 3> samplePhysicalSky(double viewY, double sunY, double cosTheta, double altitude,
                                        double hazeCol, double veil, double eclipseFactor) {
    const double above = std::max(0.0, altitude);
    const double density = std::exp(-above / kCleanAirHeight);
    if (density < 1e-4) return {0.0, 0.0, 0.0};

    const double sunDeg = std::asin(std::clamp(sunY, -1.0, 1.0)) * 180.0 / kPi;
    const double twilight = sunDeg >= 0.0 ? 1.0 : std::exp(sunDeg * 0.34);
    if (twilight < 1e-5) {
        return {kNightAirglow[0] * density, kNightAirglow[1] * density, kNightAirglow[2] * density};
    }

    const double sunMass = rawOpticalAirMass(std::max(-0.012, std::asin(std::max(-0.012, sunY))));
    const double viewMass = rawOpticalAirMass(std::asin(std::max(0.015, viewY)));

    const double pRay = 0.75 * (1.0 + cosTheta * cosTheta);
    constexpr double g = 0.72;
    const double pMie = ((1.0 - g * g) / std::pow(std::max(0.04, 1.0 + g * g - 2.0 * g * cosTheta), 1.5)) * 0.22;

    const double lowSun = std::exp(-std::max(0.0, sunDeg) / 9.0);
    const double crimsonWindow = smooth(4.2, -0.6, sunDeg) * smooth(-6.5, -1.8, sunDeg);
    const double aeroRedden = std::min(1.6, 0.35 + hazeCol * 4.5 + veil * 6.0);
    const double scale = kSunStrength * 0.44 * twilight * eclipseFactor;

    const double ozWindow = smooth(5.0, -0.5, sunDeg) * smooth(-16.0, -7.0, sunDeg);
    const double ozGauss = std::exp(-std::pow((sunDeg + 3.8) / 4.2, 2.0)) * ozWindow * std::exp(-hazeCol * 0.5) * (0.38 + 0.62 * viewY);
    const double cervankyArch = crimsonWindow * aeroRedden * std::pow(std::max(0.0, cosTheta), 2.2)
                              * std::exp(-std::max(0.0, viewY) * 4.8) * density * eclipseFactor;

    constexpr std::array<double, 3> hazeSpec = {0.82, 1.0, 1.24};
    constexpr std::array<double, 3> hazeAlbedo = {0.92, 0.90, 0.87};
    constexpr std::array<double, 3> angstrom = {0.78, 1.05, 1.48};
    constexpr std::array<double, 3> ozTint = {0.006, 0.012, 0.026};
    constexpr std::array<double, 3> cervTint = {0.24, 0.032, 0.055};

    std::array<double, 3> out{};
    for (int c = 0; c < 3; ++c) {
        const double tauR = kCleanAir[c] * kCleanAirHeight * density;
        const double tauM = hazeCol * hazeSpec[c] * (1.0 + crimsonWindow * (angstrom[c] - 1.0));
        const double tauO3 = kOzoneTau[c] * density;
        const double sunTrans = std::exp(-(tauR + tauM * 0.95 + tauO3 * (1.0 + lowSun * 2.1 + crimsonWindow * 1.4)) * sunMass);
        const double rayScat = (1.0 - std::exp(-tauR * viewMass)) * pRay;
        const double mieScat = (1.0 - std::exp(-tauM * viewMass)) * pMie * hazeAlbedo[c] * (1.0 + lowSun * 0.65);
        const double multiScat = (1.0 - std::exp(-(tauR * 0.65 + tauM * 0.45) * viewMass)) * 0.28 * std::exp(-tauO3 * sunMass * 0.8);
        const double ozTwi = ozGauss * ozTint[c] * density * eclipseFactor;
        const double cerv = cervankyArch * cervTint[c];
        out[c] = (sunTrans * (rayScat + mieScat) + multiScat * std::max(0.08, sunTrans)) * scale + ozTwi + cerv + kNightAirglow[c] * density;
    }
    return out;
}

} // namespace

glm::vec3 bvToLinearRgb(float bv) {
    const float c = std::clamp(bv, -0.4f, 2.2f);
    const float t = 4600.0f * (1.0f / (0.92f * c + 1.7f) + 1.0f / (0.92f * c + 0.62f));
    const float k = t / 100.0f;
    float r = 1.0f, g = 1.0f, b = 1.0f;
    if (k <= 66.0f) {
        r = 1.0f;
        g = std::clamp((99.4708025861f * std::log(std::max(1.0f, k)) - 161.1195681661f) / 255.0f, 0.0f, 1.0f);
        b = k <= 19.0f ? 0.0f : std::clamp((138.5177312231f * std::log(std::max(1.0f, k - 10.0f)) - 305.0447927307f) / 255.0f, 0.0f, 1.0f);
    } else {
        r = std::clamp(329.698727446f * std::pow(k - 60.0f, -0.1332047592f) / 255.0f, 0.0f, 1.0f);
        g = std::clamp(288.1221695283f * std::pow(k - 60.0f, -0.0755148492f) / 255.0f, 0.0f, 1.0f);
        b = 1.0f;
    }
    auto lin = [](float v) { return v <= 0.04045f ? v / 12.92f : std::pow((v + 0.055f) / 1.055f, 2.4f); };
    glm::vec3 out{lin(r), lin(g), lin(b)};
    return out / std::max({out.r, out.g, out.b, 1e-4f});
}

SkyLightResult buildSkyUniforms(const derivean::Frame& frame, const CameraMatrices& cam, const SkyBuildOptions& opts) {
    SkyLightResult res{};
    auto& u = res.uniforms;

    const double altitude = std::max(0.0, frame.sphere.altitude);
    const double humidity = std::clamp(frame.weather.humidity, 0.0, 1.0);
    const double cloudCover = std::clamp(frame.weather.cloudCover, 0.0, 1.0);
    const double hazeCol = (0.012 + 0.028 * humidity + std::min(0.06, frame.sphere.dust * 10.0)) * std::exp(-altitude / 1800.0);
    const double veil = cloudCover * 0.06;
    const double eclipseCov = std::clamp(frame.celestial.solarEclipseCoverage, 0.0, 1.0);
    const double eclipseDirect = std::max(0.0, 1.0 - eclipseCov);
    const double eclipseSky = 0.004 + 0.996 * eclipseDirect;

    glm::dvec3 sunRaw(frame.sun[0], frame.sun[1], frame.sun[2]);
    if (glm::length(sunRaw) < 1e-6) sunRaw = glm::dvec3(0.0, 1.0, 0.0);
    sunRaw = applyBennettRefraction(glm::normalize(sunRaw), altitude);

    const double sunY = sunRaw.y;
    const double sunHoriz = std::sqrt(std::max(0.0, 1.0 - sunY * sunY));

    const auto zenith = samplePhysicalSky(1.0, sunY, std::max(0.0, sunY), altitude, hazeCol, veil, eclipseSky);
    const auto horSun = samplePhysicalSky(0.05, sunY, sunHoriz * 0.92, altitude, hazeCol, veil, eclipseSky);
    const auto horSunWide = samplePhysicalSky(0.14, sunY, sunHoriz * 0.62 + sunY * 0.14, altitude, hazeCol, veil, eclipseSky);
    const auto horSide = samplePhysicalSky(0.08, sunY, 0.0, altitude, hazeCol, veil, eclipseSky);
    const auto horAntiWide = samplePhysicalSky(0.14, sunY, -sunHoriz * 0.62 + sunY * 0.14, altitude, hazeCol, veil, eclipseSky);

    glm::vec3 horizonCol(
        float(horSide[0] * 0.68 + horSunWide[0] * 0.22 + horAntiWide[0] * 0.10),
        float(horSide[1] * 0.68 + horSunWide[1] * 0.22 + horAntiWide[1] * 0.10),
        float(horSide[2] * 0.68 + horSunWide[2] * 0.22 + horAntiWide[2] * 0.10));
    glm::vec3 glowCol(
        float(std::min(1.8, std::max(0.0, horSun[0] - horSide[0] * 0.7))),
        float(std::min(1.4, std::max(0.0, horSun[1] - horSide[1] * 0.7))),
        float(std::min(1.1, std::max(0.0, horSun[2] - horSide[2] * 0.7))));

    const double sunElevRad = std::asin(std::clamp(sunY, -1.0, 1.0));
    const double discGate = std::clamp((sunY + 0.016) / 0.024, 0.0, 1.0);
    const double discSmooth = discGate * discGate * (3.0 - 2.0 * discGate);
    const double sunMass = rawOpticalAirMass(std::max(-0.012, sunElevRad));
    const double density = std::exp(-altitude / kCleanAirHeight);
    const double sunDeg = sunElevRad * 180.0 / kPi;
    const double horizonRed = smooth(3.5, -0.5, sunDeg);
    const double o3Tan = 1.0 + horizonRed * 1.45;
    constexpr std::array<double, 3> hazeSpec = {0.82, 1.0, 1.24};
    constexpr std::array<double, 3> redShift = {-0.18, 0.12, 0.45};

    glm::vec3 sunDisc(0.0f);
    glm::vec3 sunDirect(0.0f);
    for (int c = 0; c < 3; ++c) {
        const double trans = std::exp(-(kCleanAir[c] * kCleanAirHeight * density
                                      + hazeCol * hazeSpec[c] * (1.0 + redShift[c] * horizonRed)
                                      + kOzoneTau[c] * density * o3Tan) * sunMass);
        const float unattenuated = float(trans * discSmooth * kSunStrength);
        sunDisc[c] = unattenuated;
        sunDirect[c] = unattenuated * float(eclipseDirect);
    }

    // Physical sky dome hemisphere irradiance E = pi * L_dome with scotopic night legibility floor.
    glm::vec3 rawAmb(
        float((zenith[0] * 0.55 + horizonCol.r * 0.45) * kPi * 0.85),
        float((zenith[1] * 0.55 + horizonCol.g * 0.45) * kPi * 0.85),
        float((zenith[2] * 0.55 + horizonCol.b * 0.45) * kPi * 0.85));
    const float rawLum = 0.2126f * rawAmb.r + 0.7152f * rawAmb.g + 0.0722f * rawAmb.b;
    const float floorFade = std::exp(-rawLum / 0.08f);
    glm::vec3 skyAmb(
        rawAmb.r + float(kNightFloor[0]) * floorFade,
        rawAmb.g + float(kNightFloor[1]) * floorFade,
        rawAmb.b + float(kNightFloor[2]) * floorFade);
    glm::vec3 skySide(
        std::min(skyAmb.r * 1.45f, std::max(float(horSunWide[0] * kPi * 0.78), skyAmb.r * 0.82f)) + float(kNightFloor[0]) * 0.1f * floorFade,
        std::min(skyAmb.g * 1.45f, std::max(float(horSunWide[1] * kPi * 0.78), skyAmb.g * 0.82f)) + float(kNightFloor[1]) * 0.1f * floorFade,
        std::min(skyAmb.b * 1.45f, std::max(float(horSunWide[2] * kPi * 0.78), skyAmb.b * 0.82f)) + float(kNightFloor[2]) * 0.1f * floorFade);
    glm::vec3 skyAnti(
        std::min(skyAmb.r * 1.15f, std::max(float(horAntiWide[0] * kPi * 0.72), skyAmb.r * 0.70f)) + float(kNightFloor[0]) * 0.08f * floorFade,
        std::min(skyAmb.g * 1.15f, std::max(float(horAntiWide[1] * kPi * 0.72), skyAmb.g * 0.70f)) + float(kNightFloor[1]) * 0.08f * floorFade,
        std::min(skyAmb.b * 1.15f, std::max(float(horAntiWide[2] * kPi * 0.72), skyAmb.b * 0.70f)) + float(kNightFloor[2]) * 0.08f * floorFade);

    // Apply identical Bennett atmospheric refraction to Moon so low-horizon solar eclipses coincide (DREV-030).
    glm::dvec3 moonRaw(frame.moon[0], frame.moon[1], frame.moon[2]);
    if (glm::length(moonRaw) > 1e-4) moonRaw = applyBennettRefraction(glm::normalize(moonRaw), altitude);
    const glm::vec3 moonDir(float(moonRaw.x), float(moonRaw.y), float(moonRaw.z));
    const float moonPhase = std::pow(float(std::clamp(frame.celestial.moonIllumination, 0.0, 1.0)), 1.35f)
                          * (1.0f - float(frame.celestial.lunarEclipseUmbra) * 0.92f);
    const float moonElev = float(smooth(0.0, 0.25, moonDir.y));
    const float moonClear = 1.0f - float(cloudCover) * 0.80f;
    const float moonBoost = moonPhase * moonElev * float(smooth(0.02, -0.08, sunY)) * moonClear;
    skyAmb += glm::vec3(0.028f, 0.038f, 0.060f) * moonBoost;

    // Ground bounce irradiance (~18% albedo bounce of sky + sun).
    glm::vec3 groundBounce = (skyAmb + sunDirect * std::max(float(sunY), 0.0f) * 0.65f) * glm::vec3(0.16f, 0.15f, 0.14f);

    const float zenLum = float(0.2126 * zenith[0] + 0.7152 * zenith[1] + 0.0722 * zenith[2]);
    const float horLum = 0.2126f * horizonCol.r + 0.7152f * horizonCol.g + 0.0722f * horizonCol.b;
    res.skyLuminance = 0.5f * (zenLum + horLum);

    // Calibrated AgX exposure: ~0.92 at bright noon, smoothly rising to ~1.48 at night.
    const float dayFactor = float(smooth(-0.08, 0.20, sunY)) * float(eclipseSky);
    res.exposure = opts.plain ? 1.0f : glm::mix(1.48f, 0.94f, dayFactor);
    res.apparentSunDir = glm::vec3(sunRaw);
    res.directSunColor = sunDirect;

    const float sunLum = 0.2126f * sunDirect.r + 0.7152f * sunDirect.g + 0.0722f * sunDirect.b;
    // sunDirect already includes `eclipseDirect`, so glareStrength scales linearly with direct beam (DREV-030).
    res.glareStrength = opts.plain ? 0.0f : std::clamp(sunLum / 2.2f, 0.0f, 1.15f);

    // Populate GPU SkyUniforms.
    u.sunDirAndEclipse = glm::vec4(res.apparentSunDir, float(eclipseCov));
    u.moonDirAndIllum = glm::vec4(moonDir, float(frame.celestial.moonIllumination));
    u.moonSunwardAndUmbra = glm::vec4(
        float(frame.celestial.moonSunward[0]),
        float(frame.celestial.moonSunward[1]),
        float(frame.celestial.moonSunward[2]),
        float(frame.celestial.lunarEclipseUmbra));
    u.sunLightAndExp = glm::vec4(sunDirect, res.exposure);
    // Keep photospheric sunDisc unattenuated by eclipse coverage so partial crescents stay blazingly bright (DREV-030).
    u.sunDiscAndPlain = glm::vec4(sunDisc * 8.5f + glm::vec3(0.6f, 0.25f, 0.08f) * float(discSmooth), opts.plain ? 1.0f : 0.0f);
    u.skyZenithAndScale = glm::vec4(float(zenith[0]), float(zenith[1]), float(zenith[2]), float(density));
    u.skyHorizonAndAlt = glm::vec4(horizonCol, float(altitude));
    u.skyGlowAndRadius = glm::vec4(glowCol, float(frame.sphere.radius));
    u.skyAmbientAndSea = glm::vec4(skyAmb, float(frame.sphere.seaLevel));
    u.skySideAndTime = glm::vec4(skySide, opts.elapsedSec);
    u.skyAntiAndBright = glm::vec4(skyAnti, res.skyLuminance);
    u.groundLightAndVeil = glm::vec4(groundBounce, float(cloudCover * 0.55));
    u.airClean = glm::vec4(float(kCleanAir[0]), float(kCleanAir[1]), float(kCleanAir[2]), float(kCleanAirHeight));
    u.airHaze = glm::vec4(float(hazeCol / 1800.0), 1800.0f, float(veil), opts.viewDistance);
    u.airHazeSpectrum = glm::vec4(0.82f, 1.0f, 1.24f, float(frame.celestial.moonAngularRadius));
    u.airVeilColor = glm::vec4(horizonCol * 0.85f, float(frame.celestial.lunarEclipsePenumbra));
    u.j2000X = glm::vec4(float(frame.celestial.j2000X[0]), float(frame.celestial.j2000X[1]), float(frame.celestial.j2000X[2]), 0.0f);
    u.j2000Y = glm::vec4(float(frame.celestial.j2000Y[0]), float(frame.celestial.j2000Y[1]), float(frame.celestial.j2000Y[2]), 0.0f);
    u.j2000Z = glm::vec4(float(frame.celestial.j2000Z[0]), float(frame.celestial.j2000Z[1]), float(frame.celestial.j2000Z[2]), 0.0f);
    // Gate polar aurora cleanly to dark skies & non-plain mode so zero aurora green bleeds into daytime fog/clouds (DREV-047).
    const float auroraActive = (!opts.plain && sunY < 0.04 && frame.celestial.aurora.localIntensity > 0.01)
        ? float(frame.celestial.aurora.localIntensity * smooth(0.04, -0.08, sunY))
        : 0.0f;
    u.auroraParams = glm::vec4(0.18f, 0.92f, 0.48f, auroraActive);

    // Handheld flashlight modes (Off / Pocket LED / Searchlight / Overdrive Flood).
    float fPower = 0.0f, fRange = 0.0f, fInner = 0.95f, fOuter = 0.82f, fRef = 12.0f;
    switch (opts.flashlight) {
        case FlashlightMode::Off: break;
        case FlashlightMode::Pocket:      fPower = 3.2f;  fRange = 48.0f;  fInner = 0.95f; fOuter = 0.82f; fRef = 9.0f;  break;
        case FlashlightMode::Searchlight: fPower = 9.5f;  fRange = 160.0f; fInner = 0.97f; fOuter = 0.88f; fRef = 22.0f; break;
        case FlashlightMode::Flood:       fPower = 18.0f; fRange = 320.0f; fInner = 0.88f; fOuter = 0.65f; fRef = 36.0f; break;
    }
    const glm::vec3 flashPos = cam.eyeRender + cam.right * 0.16f - cam.up * 0.14f;
    u.flashOrigin = glm::vec4(flashPos, fRange);
    u.flashDir = glm::vec4(cam.forward, fPower);
    u.flashCone = glm::vec4(fInner, fOuter, fRef, 0.0f);
    if (!opts.plain) u.volcano = volcanoGpu(frame.geodynamics, cam);

    return res;
}

void applyTransientSkyLight(SkyUniforms& uniforms, const TransientSkyLight& light) {
    if (uniforms.sunDiscAndPlain.w > 0.5f || light.strength <= 1e-4f) return;
    const float s = std::clamp(light.strength, 0.0f, 3.0f);
    const float elev = std::clamp(light.dir.y, 0.05f, 1.0f);
    const glm::vec3 add = light.color * (s * (0.45f + 0.55f * elev));
    uniforms.skyAmbientAndSea = glm::vec4(glm::vec3(uniforms.skyAmbientAndSea) + add * 0.72f, uniforms.skyAmbientAndSea.w);
    uniforms.skySideAndTime = glm::vec4(glm::vec3(uniforms.skySideAndTime) + add * 0.85f, uniforms.skySideAndTime.w);
    uniforms.skyAntiAndBright = glm::vec4(glm::vec3(uniforms.skyAntiAndBright) + add * 0.42f, uniforms.skyAntiAndBright.w);
    uniforms.groundLightAndVeil = glm::vec4(glm::vec3(uniforms.groundLightAndVeil) + add * 0.16f, uniforms.groundLightAndVeil.w);
}

IceOpticsState computeIceOptics(float cirrusCover, float cirrusDepth, float lowMidDepth,
                                double tempC, double humidity, double snowMmH,
                                double windSpdMs, double altitudeM) {
    // Lower/mid optically thick liquid clouds block direct collimated rays and suppress ice halos (Tape 1994).
    const double lowMidTrans = std::exp(-std::max(0.0, double(lowMidDepth)) * 0.45);
    const double tropoFade = 1.0 - smooth(10500.0, 14500.0, std::max(0.0, altitudeM));

    // Pathway 1: High-tropospheric thin-to-moderate Cirrus / Cirrostratus ice-crystal veil (tau ~ 0.25..1.1).
    const double b2Cov = std::clamp(double(cirrusCover), 0.0, 1.0);
    const double b2Tau = std::max(0.0, double(cirrusDepth));
    const double tauPeak = smooth(0.04, 0.28, b2Tau) * (1.0 - 0.72 * smooth(1.15, 3.4, b2Tau));
    const double cirrusHalo = smooth(0.08, 0.42, b2Cov) * tauPeak * lowMidTrans * tropoFade;
    const double calmPlate = 1.0 - smooth(7.0, 22.0, std::max(0.0, windSpdMs));
    const double cirrusParhelia = cirrusHalo * (0.42 + 0.58 * calmPlate);

    // Pathway 2: Near-surface diamond dust (suspended hexagonal plates in frigid humid or light-snow air; Tape 1994).
    const double coldDrive = smooth(-6.5, -18.0, tempC);
    const double humDrive = smooth(0.60, 0.86, std::clamp(humidity, 0.0, 1.0));
    const double lightSnowDrive = smooth(0.005, 0.14, std::max(0.0, snowMmH))
                                * (1.0 - 0.78 * smooth(1.0, 3.8, std::max(0.0, snowMmH)));
    const double lowAirFade = 1.0 - smooth(4500.0, 7500.0, std::max(0.0, altitudeM));
    const double diamondDust = coldDrive * std::max(humDrive, lightSnowDrive) * lowMidTrans * lowAirFade;
    const double diamondParhelia = diamondDust * (0.68 + 0.32 * (1.0 - smooth(3.0, 12.0, std::max(0.0, windSpdMs))));

    return {
        float(std::clamp(std::max(cirrusHalo, diamondDust * 0.92), 0.0, 1.0)),
        float(std::clamp(std::max(cirrusParhelia, diamondParhelia), 0.0, 1.0)),
    };
}

} // namespace derivean::render
