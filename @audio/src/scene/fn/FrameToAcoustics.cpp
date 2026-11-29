// Cohesive physical frame-to-acoustics interpreter & 3D multi-segment thunder scheduler (~415 lines):
// Maps Frame telemetry (waves, rain, wind, storms, sand avalanches, aurora, enclosure & shelter) into smooth targets.
#include "scene/fn/FrameToAcoustics.hpp"

#include "physics/fn/Acoustics.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::audio {
namespace {

uint32_t nextU32(uint32_t& s) noexcept {
    s = s * 1664525u + 1013904223u;
    return s;
}

float nextUnit(uint32_t& s) noexcept {
    return float(nextU32(s) >> 8) * (1.0f / 16777216.0f);
}

} // namespace

AcousticSnapshot interpretFrame(const derivean::Frame& frame, const ListenerPose& listener,
                                float masterVolume, bool muted, bool paused) noexcept {
    AcousticSnapshot s{};
    s.masterGain = (muted || paused) ? 0.0f : std::clamp(masterVolume, 0.0f, 1.5f);
    s.muted = muted || paused;

    const double tempC = std::isfinite(frame.weather.temperature) ? frame.weather.temperature : 15.0;
    const double humidity = std::clamp(std::isfinite(frame.weather.humidity) ? frame.weather.humidity : 0.5, 0.05, 1.0);
    // Preserve genuine high-altitude stratospheric pressures (< 1000 Pa above ~37 km); only default unset <= 0 Pa.
    const double pressurePa = (std::isfinite(frame.weather.pressure) && frame.weather.pressure > 0.0)
        ? frame.weather.pressure
        : 101325.0;
    const double cMs = speedOfSound(tempC, humidity);
    const double rainMmH = std::max(0.0, frame.weather.rain);
    const double windSpd = std::hypot(frame.weather.windX, frame.weather.windZ);
    s.speedOfSoundMs = static_cast<float>(cMs);

    const float enclosure = float(std::clamp(frame.acoustics.canyonEnclosure, 0.0, 1.0));
    const float shelter = float(std::clamp(frame.acoustics.overheadShelter, 0.0, 1.0));

    // 1. Ear-level underwater submersion from BOTH natural water surfaces (ocean/lakes via waterLevel)
    // and voxel water (feet-based waterDepth offset by PlayerEyeHeight = 1.62 m - 0.035 m in Game.cpp:474).
    constexpr float kFeetToEarMeters = 1.62f - 0.035f;
    const float naturalSub = frame.waterLevel.has_value()
        ? static_cast<float>(*frame.waterLevel - listener.eye[1])
        : 0.0f;
    const float voxelSub = frame.waterDepth.has_value()
        ? (*frame.waterDepth - kFeetToEarMeters)
        : 0.0f;
    const float earDepth = std::max(naturalSub, voxelSub);
    s.underwater = earDepth > 0.02f;
    if (s.underwater) {
        const float sub = std::clamp((earDepth - 0.02f) / 0.28f, 0.0f, 1.0f);
        // Logarithmic/exponential frequency sweep so 10 cm submersion already muffles high frequencies naturally.
        s.surfaceLowpassHz = 19500.0f * std::pow(420.0f / 19500.0f, sub);
        s.underwaterGain = (0.28f + 0.14f * std::min(1.0f, float(frame.waves.significantHeight * 0.4))) * sub;
        // Nystuen (1986) 14-15 kHz underwater rainfall micro-bubble shimmer (attenuated inside sea caves!).
        if (rainMmH > 0.05) {
            const float rainLog = float(std::clamp(std::log1p(rainMmH) / std::log1p(18.0), 0.0, 1.0));
            const float depthFade = std::exp(-std::max(0.0f, earDepth) / 10.0f);
            s.underwaterRainGain = 0.55f * rainLog * depthFade * sub * (1.0f - 0.85f * shelter);
        }
    } else {
        s.surfaceLowpassHz = 19500.0f;
        s.underwaterGain = 0.0f;
        s.underwaterRainGain = 0.0f;
    }

    // Count active coastal foam & airborne/flowing voxel water particles at ANY altitude (including alpine streams).
    size_t foamCount = 0;
    size_t waterCount = 0;
    const auto& p = frame.particles;
    for (size_t i = 4; i < p.size(); i += 5) {
        const int kind = static_cast<int>(p[i] + 0.5f);
        if (kind == static_cast<int>(ParticleKind::Foam)) ++foamCount;
        else if (kind == static_cast<int>(ParticleKind::Water)) ++waterCount;
    }

    // 2. Continuous ocean & coastal surf driven by shoreline distance, Maekawa (1968) ridge diffraction,
    // exact ISO 9613-1 air absorption, Brown & Duda binaural shore steering, and Gerstner swell surge.
    const bool hasOcean = frame.waves.seaLevel > -50000.0 && frame.waves.significantHeight > 0.01;
    const double seaY = frame.waves.seaLevel + frame.waves.tideHeight;
    const double heightAboveSea = std::max(0.0, listener.eye[1] - seaY);
    double oceanHorizDist = frame.acoustics.oceanDistance;
    if (oceanHorizDist > 1e6 && hasOcean && (foamCount > 0 || (frame.waterLevel.has_value() && std::abs(*frame.waterLevel - seaY) < 4.0))) {
        oceanHorizDist = 0.0;
    }
    // Delany-Bazley (1970) surface absorption combining base mineral ground with live snowpack (updates on melt too).
    const float baseGroundAbs = float(std::clamp(frame.acoustics.groundAbsorption, 0.03, 0.85));
    const float snowCov = float(std::clamp(frame.weather.snowpack / 25.0, 0.0, 1.0));
    const float groundAbs = std::clamp(baseGroundAbs + (0.82f - baseGroundAbs) * snowCov, 0.03f, 0.85f);
    const double tClock = frame.waves.time;

    // Dominant Gerstner wave period drives natural surf surge/recede sets (never monotonous flat volume).
    const double domLambda = std::max(6.0, frame.waves.components[0].wavelength);
    const double domSpeed = std::max(1.5, frame.waves.components[0].speed);
    const double waveFreq = std::clamp(domSpeed / domLambda, 0.07, 0.22); // ~4.5..14 s period
    const double primarySwell = 0.5 + 0.5 * std::sin(tClock * waveFreq * 6.283185307179586);
    const double setBeat = 0.5 + 0.5 * std::sin(tClock * waveFreq * 2.31 + 1.1);
    s.waveSurgeMod = float(0.62 + 0.48 * primarySwell + 0.22 * setBeat);

    if (hasOcean && oceanHorizDist < 320.0 && heightAboveSea < 320.0) {
        const double surfDist = std::hypot(oceanHorizDist, heightAboveSea);
        const float barrierGain = maekawaBarrierGain(frame.acoustics.oceanBarrierDelta, cMs);
        const float barrierCut = maekawaBarrierCutoffHz(frame.acoustics.oceanBarrierDelta, cMs);
        const float surfFade = float(std::exp(-surfDist / 65.0)) * barrierGain;
        const float hs = float(std::max(0.0, frame.waves.significantHeight));
        const float seaEnergy = std::clamp(0.24f + hs * 0.30f, 0.22f, 1.0f);
        const float foamBoost = std::clamp(float(foamCount) / 35.0f, 0.0f, 0.28f);

        const float gentleW = std::clamp(1.10f - hs * 0.38f, 0.20f, 1.0f);
        const float mainW = std::clamp(0.35f + hs * 0.38f, 0.30f, 0.95f);
        const float stormW = std::clamp((hs - 1.45f) / 2.2f, 0.0f, 1.0f);

        s.oceanBeachGain = surfFade * (0.28f * gentleW + 0.12f * foamBoost);
        s.oceanWavesGain = surfFade * (0.34f * mainW * seaEnergy);
        s.oceanCliffGain = surfFade * (0.40f * stormW);
        s.surfBubbleRate = s.underwater ? 0.45f : (surfFade * foamBoost * 0.85f);

        // Combine exact ISO 9613-1 molecular absorption with Maekawa cliff diffraction & snow hush.
        const float airCut = airAbsorptionCutoffHz(surfDist * 1.4, humidity, tempC, pressurePa);
        const float baseCut = std::min(airCut, barrierCut);
        const float snowSoft = 1.0f - 0.30f * groundAbs;
        s.oceanCutoffHz = std::clamp(baseCut * float(0.78 + 0.36 * primarySwell) * (1.0f - 0.55f * shelter) * snowSoft, 180.0f, 19500.0f);

        // Binaural horizon steering toward the ocean when on shore; directional coherence naturally
        // collapses to centered immersion on small islands surrounded by sea or when standing in water.
        if (oceanHorizDist > 1.0) {
            const double dirLen = std::hypot(frame.acoustics.oceanDirX, frame.acoustics.oceanDirZ);
            if (dirLen > 0.05) {
                const double ux = frame.acoustics.oceanDirX / dirLen;
                const double uz = frame.acoustics.oceanDirZ / dirLen;
                const double rx = std::cos(double(listener.yaw));
                const double rz = -std::sin(double(listener.yaw));
                const double sinTh = std::clamp(ux * rx + uz * rz, -1.0, 1.0);
                s.oceanAzimuthRad = static_cast<float>(std::asin(sinTh));
                const float coherence = static_cast<float>(std::clamp(dirLen, 0.0, 1.0));
                s.oceanBinauralWidth = float(std::clamp(oceanHorizDist / 14.0, 0.0, 1.0)) * 0.62f * coherence;
            }
        }
    }

    // Flowing inland voxel water / mountain stream + Minnaert (1933) / van den Doel (2005) bubbles.
    if (oceanHorizDist >= 18.0 && (waterCount > 0 || frame.water.airborne > 4)) {
        const float flow = std::clamp(float(waterCount) / 45.0f + float(frame.water.airborne) / 200.0f, 0.0f, 1.0f);
        s.streamGain = 0.24f * flow;
        s.streamBubbleRate = flow;
    }

    // 3. Natural open-air rain progression (diffuse light drizzle -> steady rain -> heavy downpour)
    // with subtle squall breathing, rock-overhang muffling, and overhang lip Minnaert drips.
    const double agl = frame.ground.has_value() ? std::max(0.0, listener.eye[1] - *frame.ground) : 0.0;
    s.rainSquallMod = float(0.84 + 0.16 * std::sin(tClock * 0.41) + 0.10 * std::sin(tClock * 0.17 + 2.3));
    if (rainMmH > 0.02) {
        const float lightEnv = float(std::clamp(rainMmH / 1.2, 0.0, 1.0))
            * float(std::clamp(1.0 - (rainMmH - 3.0) / 7.0, 0.20, 1.0));
        const float steadyEnv = float(std::clamp((rainMmH - 1.0) / 3.5, 0.0, 1.0))
            * float(std::clamp(1.0 - (rainMmH - 7.0) / 9.0, 0.25, 1.0));
        const float heavyEnv = float(std::clamp((rainMmH - 4.5) / 9.5, 0.0, 1.0));
        const float altAtten = float(std::exp(-agl / 900.0));
        const float shelterAtten = 1.0f - 0.52f * shelter;

        s.rainLightGain = 0.28f * lightEnv * altAtten * shelterAtten;
        s.rainSteadyGain = 0.30f * steadyEnv * altAtten * shelterAtten;
        s.rainHeavyGain = 0.44f * heavyEnv * altAtten * shelterAtten;
        // Dripping only occurs under deep cave ceilings/overhangs (shelter > 0.85), never in open-air rain.
        if (shelter > 0.85f) {
            const float dripDrive = std::clamp((shelter - 0.85f) / 0.15f, 0.0f, 1.0f) * float(std::clamp(rainMmH / 3.0, 0.0, 1.0));
            s.waterDropsGain = 0.08f * dripDrive;
            s.dripBubbleRate = 0.45f * dripDrive;
        }
        s.rainPitch = 0.96f + 0.08f * heavyEnv;
        s.rainCutoffHz = 18500.0f * std::pow(1250.0f / 18500.0f, shelter) * (1.0f - 0.22f * groundAbs);
    }

    // 4. Wind, Kaimal (1972) boundary-layer turbulence, Selfridge (2018) Strouhal Aeolian canyon singing,
    // aerodynamic flight/free-fall airspeed rush, and Arctic blizzard spindrift.
    // Atmospheric density ratio derived from local air pressure (works identically on dry planets and fades to 0 in near-space!).
    const double atmoDensity = std::clamp(pressurePa / 101325.0, 0.0, 2.0);
    const double vx = std::isfinite(frame.playerVelocity[0]) ? frame.playerVelocity[0] : 0.0;
    const double vy = std::isfinite(frame.playerVelocity[1]) ? frame.playerVelocity[1] : 0.0;
    const double vz = std::isfinite(frame.playerVelocity[2]) ? frame.playerVelocity[2] : 0.0;
    const double playerSpd = std::sqrt(vx * vx + vy * vy + vz * vz);
    const bool airborneFast = !s.underwater && (frame.flying || (!frame.onGround && vy < -5.0));
    const float flightRush = airborneFast
        ? float(std::clamp((playerSpd - 9.0) / 55.0, 0.0, 1.0) * std::min(1.15, atmoDensity))
        : 0.0f;
    const float highAltWind = (!s.underwater && frame.flying)
        ? float(std::clamp((agl - 120.0) / 1200.0, 0.0, 0.55) * std::min(1.0, atmoDensity))
        : 0.0f;
    const float windNorm = std::clamp(float(windSpd / 24.0) * float(std::min(1.2, atmoDensity)) + highAltWind * 0.6f, 0.0f, 1.0f);
    const double rawHurr = std::isfinite(frame.storm.hurricaneWind) ? frame.storm.hurricaneWind : 0.0;
    const double rawDust = std::isfinite(frame.storm.dustStorm) ? frame.storm.dustStorm : 0.0;
    const float hurricane = float(std::clamp(rawHurr, 0.0, 1.0) * std::min(1.2, atmoDensity));
    const float dust = float(std::clamp(rawDust, 0.0, 1.0) * std::exp(-agl / 90.0));
    const float windShelter = 1.0f - 0.48f * shelter;

    s.procWindNorm = std::clamp(windNorm + flightRush * 0.55f, 0.0f, 1.0f);
    s.procWindMs = static_cast<float>(windSpd * atmoDensity + double(flightRush) * 26.0);
    s.procAglMeters = static_cast<float>(std::max(2.0, agl));
    s.procHurricane01 = hurricane;
    s.procEnclosure01 = enclosure;
    s.procWindGain = (0.34f * std::pow(windNorm, 1.2f) + 0.24f * hurricane) * (1.0f + 0.35f * highAltWind) * windShelter
        + 0.30f * flightRush;
    s.windSampleGain = std::clamp(
        0.22f * std::clamp((windNorm - 0.06f) / 0.94f, 0.0f, 1.0f) * windShelter + 0.28f * flightRush,
        0.0f, 0.48f);
    const float whistleDrive = std::max(
        (windNorm - (0.44f - 0.18f * enclosure)) / 0.56f,
        std::max(hurricane * 0.9f, std::max(enclosure * windNorm * 0.72f, flightRush * 0.78f)));
    s.windWhistleGain = 0.20f * std::clamp(whistleDrive, 0.0f, 1.0f) * (airborneFast ? 1.0f : windShelter);
    s.windPitch = (0.86f + 0.30f * windNorm + 0.16f * hurricane + 0.34f * flightRush) * (1.0f - 0.10f * enclosure);
    s.procDustGain = dust * (0.45f + 0.55f * windNorm) * windShelter;

    // Arctic snowstorm / blizzard spindrift wind (real CC0 Arctic blizzard recording).
    const double snowMmH = std::max(0.0, frame.weather.snow);
    if (snowMmH > 0.04) {
        const float snowLog = float(std::clamp(std::log1p(snowMmH) / std::log1p(8.0), 0.0, 1.0));
        s.blizzardGain = 0.34f * snowLog * (0.30f + 0.70f * windNorm) * windShelter;
        s.blizzardPitch = 0.92f + 0.18f * windNorm;
        s.blizzardCutoffHz = 18500.0f * std::pow(1400.0f / 18500.0f, shelter);
    }

    // 5. Physically-scaled canyon reflections & stone cave reverberation:
    // Reflection round-trip time scales with actual wallDistance (2*d/c), reflection amplitude drops
    // with 1/d geometric spreading & Delany-Bazley (1970) surface absorption, and continuous open-air
    // ambient (wind/rain) is NOT fed into the FDN (eliminating hallway comb-filtering in wide valleys).
    const float wallDist = float(std::clamp(frame.acoustics.wallDistance, 2.5, 220.0));
    const float reflectFactor = 1.0f - 0.72f * groundAbs; // granite ~0.96, sand/soil ~0.75, deep snow ~0.40
    const float caveFactor = std::clamp((shelter - 0.35f) / 0.65f, 0.0f, 1.0f);
    const float invWallSpread = 16.0f / (16.0f + wallDist); // ~0.80 at 4 m cave, ~0.50 at 16 m gorge, ~0.16 at 85 m valley
    const float openCanyon = (enclosure > 0.12f) ? std::clamp((enclosure - 0.12f) / 0.88f, 0.0f, 1.0f) : 0.0f;
    const float baseWet = std::max(caveFactor * 0.34f, openCanyon * invWallSpread * 0.22f);

    s.reverbWallDistM = wallDist;
    s.reverbWet = baseWet * reflectFactor;
    s.reverbAmbientSend = caveFactor * 0.25f; // 0 in open valleys; subtle ambience resonance inside true roofed caves
    const float airDamp = std::clamp(wallDist / 160.0f, 0.0f, 0.30f); // distant cliff echoes lose treble through air
    s.reverbFeedback = std::clamp((0.30f + 0.26f * caveFactor + 0.22f * openCanyon * invWallSpread) * (1.0f - 0.45f * groundAbs), 0.16f, 0.70f);
    s.reverbDamp = std::clamp(0.26f + 0.20f * shelter + 0.38f * groundAbs + airDamp, 0.20f, 0.88f);

    // 6. Spatialized 3D Supercell Tornado "freight train" roar (Bedard 2005 vortex radius/rope-out scaling +
    // real CC0 sub-bass StormRumble + ISO 9613-1 distance low-pass + Brown & Duda binaural ITD)
    // AND continuous Hurricane Eyewall fury <-> eerie 360-degree distant "Eye of the Storm" surround rumble.
    const double rawTorStr = std::isfinite(frame.storm.tornadoStrength) ? frame.storm.tornadoStrength : 0.0;
    const float torStrength = float(std::clamp(rawTorStr, 0.0, 1.0));
    if (torStrength > 0.02f) {
        const Position tPos = frame.storm.tornadoPos;
        const double dist = std::sqrt(
            (tPos[0] - listener.eye[0]) * (tPos[0] - listener.eye[0]) +
            (tPos[1] - listener.eye[1]) * (tPos[1] - listener.eye[1]) +
            (tPos[2] - listener.eye[2]) * (tPos[2] - listener.eye[2]));
        const double rawRad = std::isfinite(frame.storm.tornadoRadius) ? frame.storm.tornadoRadius : 25.0;
        const double radiusM = std::clamp(rawRad, 8.0, 400.0);
        const double refRadius = std::clamp(radiusM * 3.5, 60.0, 2000.0);
        const float atten = distanceGain(dist, refRadius, 9500.0);
        const float td = float(std::clamp(std::isfinite(frame.storm.tornadoTouchdown) ? frame.storm.tornadoTouchdown : 0.0, 0.0, 1.0));
        const float ropeOut = float(std::clamp(std::isfinite(frame.storm.tornadoRopeOut) ? frame.storm.tornadoRopeOut : 0.0, 0.0, 1.0));
        const float tdBoost = 0.42f + 0.58f * td;
        // Bedard (2005): larger funnel radius resonates deeper; thinning rope-out rises in pitch.
        const float radiusNorm = float(std::clamp(std::log(radiusM / 12.0) / std::log(180.0 / 12.0), 0.0, 1.0));
        s.tornadoPitch = std::clamp(1.08f - 0.34f * radiusNorm + 0.32f * ropeOut, 0.68f, 1.42f);
        s.tornadoSampleGain = torStrength * tdBoost * atten * 0.68f;
        s.procTornadoGain = torStrength * tdBoost * atten * 0.32f; // subtle turbulent swirl texture layered on sample
        const float airCut = airAbsorptionCutoffHz(dist, humidity, tempC, pressurePa);
        s.tornadoCutoffHz = std::clamp(airCut * (0.45f + 0.55f * td), 180.0f, 18500.0f);
        s.tornadoAzimuthRad = spatialAzimuthRad(listener.eye, listener.yaw, tPos);
    }

    const double rawStInt = std::isfinite(frame.storm.intensity) ? frame.storm.intensity : 0.0;
    if (frame.storm.kind == 1 && rawStInt > 0.10) {
        // Continuous crossfade between eyewall fury and the eerie calm Eye of the Storm (zero step discontinuities).
        const float intRamp = float(std::clamp((rawStInt - 0.10) / 0.25, 0.0, 1.0));
        const float wallW = std::clamp((hurricane - 0.12f) / 0.30f, 0.0f, 1.0f);
        const double rMax = (std::isfinite(frame.storm.radiusMax) && frame.storm.radiusMax > 200.0) ? frame.storm.radiusMax : 0.0;
        const double stDist = std::isfinite(frame.storm.distance) ? frame.storm.distance : 1e9;
        const float eyeZone = (rMax > 200.0)
            ? float(std::clamp((rMax * 1.25 - stDist) / (rMax * 0.30), 0.0, 1.0))
            : 0.0f;
        const float eyeW = eyeZone * (1.0f - wallW);

        const float wallGain = 0.38f * intRamp * wallW * std::clamp(hurricane * 1.15f, 0.0f, 1.0f) * windShelter;
        const float eyeGain = 0.28f * intRamp * eyeW * (1.0f - 0.35f * shelter);
        s.eyewallRumbleGain = wallGain + eyeGain;

        const double distToWall = (rMax > 200.0) ? std::max(250.0, rMax - stDist) : 1000.0;
        const float eyeCut = std::clamp(airAbsorptionCutoffHz(distToWall, humidity, tempC, pressurePa), 180.0f, 750.0f);
        const float wallCut = std::clamp(1400.0f * (1.0f - 0.50f * shelter), 260.0f, 1600.0f);
        const float sumW = wallW + eyeW;
        const float wallFrac = (sumW > 1e-4f) ? (wallW / sumW) : 0.0f;
        s.eyewallCutoffHz = std::exp(std::log(eyeCut) * (1.0f - wallFrac) + std::log(wallCut) * wallFrac);
    }

    // 7. Granular sand avalanche cascade & Song of the Dunes (Douady et al. 2006):
    // Singing/booming requires dry, unfrozen above-water desert sand; moisture/snow suppress grain synchronization.
    if (frame.sandAirborne > 0) {
        const float altFade = float(std::exp(-agl / 50.0));
        const float sandLog = float(std::clamp(std::log1p(double(frame.sandAirborne)) / std::log1p(90.0), 0.0, 1.0));
        s.sandSlideGain = 0.38f * sandLog * altFade * (1.0f - 0.35f * shelter);
        if (frame.sandAirborne >= 16 && !s.underwater && rainMmH < 0.05
            && frame.weather.snowpack < 1.0 && tempC > 0.0) {
            const float dryness = float(std::clamp((0.62 - humidity) / 0.35, 0.0, 1.0));
            const float avalanche = float(std::clamp(std::log1p(double(frame.sandAirborne - 15)) / std::log1p(120.0), 0.0, 1.0));
            s.duneSongGain = 0.30f * avalanche * dryness * altFade * (1.0f - 0.35f * shelter);
        }
    }

    // 8. Auroral Acoustics (Laine 2016, Aalto University): faint overhead Temperature Inversion Layer
    // electrostatic micro-crackles during intense geomagnetic aurora under calm, cold, clear night skies.
    const double rawAurora = std::isfinite(frame.celestial.aurora.localIntensity) ? frame.celestial.aurora.localIntensity : 0.0;
    const float auroraLocal = float(std::clamp(rawAurora, 0.0, 1.5));
    if (auroraLocal > 0.35f && frame.sun[1] < -0.08 && !s.underwater
        && shelter < 0.25f && tempC < 2.0 && windSpd < 7.0 && rainMmH < 0.05) {
        const float calm = float(std::clamp(1.0 - windSpd / 7.0, 0.0, 1.0));
        const float auroraEnv = std::clamp((auroraLocal - 0.35f) / 0.65f, 0.0f, 1.0f);
        s.auroraCrackleGain = 0.045f * auroraEnv * calm * (1.0f - shelter * 4.0f);
    }

    return s;
}

void enqueuePhysicalThunder(std::vector<PendingThunder>& queue,
                            const derivean::LightningBolt& bolt,
                            const Position& listenerEye,
                            double tempC,
                            double humidity01,
                            double pressurePa,
                            uint32_t& rngState) {
    constexpr size_t kMaxPendingThunder = 48;
    if (queue.size() >= kMaxPendingThunder) return;

    const double vx = bolt.top[0] - bolt.base[0];
    const double vy = bolt.top[1] - bolt.base[1];
    const double vz = bolt.top[2] - bolt.base[2];
    const double channelLen = std::sqrt(vx * vx + vy * vy + vz * vz);
    const int segCount = (channelLen < 150.0)
        ? 1
        : std::clamp(int(std::round(channelLen / 650.0)) + 1, 3, 6);

    const double c = speedOfSound(tempC, humidity01);
    const float baseIntensity = std::clamp(bolt.intensity, 0.15f, 1.5f) * (bolt.sheetOnly ? 0.72f : 1.0f);
    // Normalize energy across N channel segments so traveling waves sum cleanly without clipping.
    const float segEnergyNorm = 1.0f / std::sqrt(float(segCount));
    const double maxLateral = std::min(260.0, channelLen * 0.08);

    // Deterministic per-bolt PRNG seeded from authoritative bolt.seed (falls back to rngState if 0).
    uint32_t segRng = (bolt.seed != 0u) ? (bolt.seed ^ 0x9E3779B9u) : nextU32(rngState);
    SoundId prevSound = SoundId::Count;

    // Acoustic propagation along a tortuous 3D lightning channel (Few 1969; Ribner & Roy 1982;
    // Blanco et al. 2009; Reiss et al. 2021): each segment radiates a shock wave that travels
    // at c(T, humidity) and arrives from its true 3D azimuth, making thunder travel across the sky.
    for (int k = 0; k < segCount && queue.size() < kMaxPendingThunder; ++k) {
        const double u = (segCount == 1) ? 0.0 : (double(k) / double(segCount - 1));
        const double bendEnv = std::sin(3.14159265358979323846 * u) * maxLateral;
        const double jx = (double(nextUnit(segRng)) * 2.0 - 1.0) * bendEnv;
        const double jz = (double(nextUnit(segRng)) * 2.0 - 1.0) * bendEnv;

        const Position segPos{
            bolt.base[0] + vx * u + jx,
            bolt.base[1] + vy * u,
            bolt.base[2] + vz * u + jz,
        };
        const double dx = segPos[0] - listenerEye[0];
        const double dy = segPos[1] - listenerEye[1];
        const double dz = segPos[2] - listenerEye[2];
        const double dist = std::sqrt(dx * dx + dy * dy + dz * dz);
        if (dist > 14000.0) continue;

        const uint32_t pick = nextU32(segRng);
        SoundId clip = SoundId::Thunder04;
        if (dist < 850.0 && !bolt.sheetOnly && u < 0.45) {
            constexpr SoundId closePool[3] = {SoundId::Thunder01, SoundId::Thunder02, SoundId::Thunder03};
            clip = closePool[pick % 3];
            if (clip == prevSound) clip = closePool[(pick + 1u) % 3];
        } else if (dist < 2800.0 && u < 0.72) {
            constexpr SoundId midPool[3] = {SoundId::Thunder04, SoundId::Thunder05, SoundId::Thunder06};
            clip = midPool[pick % 3];
            if (clip == prevSound) clip = midPool[(pick + 1u) % 3];
        } else {
            constexpr SoundId farPool[3] = {SoundId::Thunder06, SoundId::Thunder07, SoundId::Thunder08};
            clip = farPool[pick % 3];
            if (clip == prevSound) clip = farPool[(pick + 1u) % 3];
        }
        prevSound = clip;

        const float pitchJitter = 0.90f + 0.18f * nextUnit(segRng);
        const float distPitch = float(std::clamp(1.04 - dist * 0.000035 - 0.14 * u, 0.72, 1.06));
        float cutoff = airAbsorptionCutoffHz(dist, humidity01, tempC, pressurePa);
        if (bolt.sheetOnly) cutoff = std::min(cutoff, 1400.0f);
        if (u > 0.65) cutoff = std::min(cutoff, 950.0f);

        // Lower return-stroke segments carry sharper energy & snappier attack; upper cloud segments roll softly.
        const float heightWeight = float(1.08 - 0.36 * u);
        PendingThunder seg{};
        seg.delayRemainingSec = dist / c;
        seg.sourcePos = segPos;
        seg.distanceMeters = dist;
        seg.intensity = baseIntensity * segEnergyNorm * heightWeight;
        seg.pitchRatio = pitchJitter * distPitch;
        seg.cutoffHz = cutoff;
        seg.sound = clip;
        seg.attackSec = (dist < 650.0 && !bolt.sheetOnly && u < 0.35)
            ? 0.002f
            : float(0.025 + 0.18 * u);
        queue.push_back(seg);
    }
}

} // namespace derivean::audio
