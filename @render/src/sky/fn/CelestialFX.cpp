#include "sky/type/CelestialFX.hpp"
#include "sky/fn/SkyLight.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::render {
namespace {

constexpr float kTwoPi = 6.28318530718f;

float nextRand01(uint32_t& rng) {
    rng = rng * 1664525u + 1013904223u;
    return float(rng >> 8) * (1.0f / 16777216.0f);
}

// Samples meteor magnitude from IMO population index r (N(m) ~ r^m), allowing occasional brilliant fireballs.
float sampleMeteorMagnitude(float popIndex, uint32_t& rng) {
    const float r = std::clamp(popIndex, 1.8f, 3.6f);
    const float u = std::clamp(nextRand01(rng), 1e-6f, 0.99999f);
    const float raw = 5.5f + std::log(u) / std::log(r);
    return std::clamp(raw, -9.5f, 5.2f);
}

void spawnMeteor(MeteorFieldState& state, const derivean::Position& radiantPos, float speedKmS, float popIndex) {
    if (state.active.size() >= MaxMeteorsGpu) return;
    glm::vec3 rad{float(radiantPos[0]), float(radiantPos[1]), float(radiantPos[2])};
    const float radLen = glm::length(rad);
    if (radLen < 1e-4f) return;
    rad /= radLen;

    // Pick a random direction in the upper sky hemisphere at angular offset 15..75 deg from the radiant.
    const glm::vec3 ref = std::abs(rad.y) < 0.92f ? glm::vec3(0.0f, 1.0f, 0.0f) : glm::vec3(1.0f, 0.0f, 0.0f);
    const glm::vec3 t1 = glm::normalize(glm::cross(ref, rad));
    const glm::vec3 t2 = glm::cross(rad, t1);

    const float az = nextRand01(state.rng) * kTwoPi;
    const float sep = 0.26f + nextRand01(state.rng) * 1.05f;
    const glm::vec3 start = glm::normalize(rad * std::cos(sep) + (t1 * std::cos(az) + t2 * std::sin(az)) * std::sin(sep));
    if (start.y < 0.06f) return;

    // Trail vector points away from the radiant along the great circle passing through `start`.
    glm::vec3 away = start - rad * glm::dot(start, rad);
    const float awayLen = glm::length(away);
    if (awayLen < 1e-4f) return;
    away /= awayLen;

    const float spd = std::max(12.0f, speedKmS);
    const float duration = std::clamp((28.0f / spd) * (0.65f + nextRand01(state.rng) * 0.70f), 0.18f, 1.40f);
    const float arcRad = std::min(0.42f, (spd * duration) / 145.0f) * (0.55f + nextRand01(state.rng) * 0.60f);
    const glm::vec3 end = glm::normalize(start + away * arcRad);
    if (end.y < 0.04f) return;

    const float mag = sampleMeteorMagnitude(popIndex, state.rng);
    // Fast meteors (>50 km/s: Perseids/Leonids/Orionids) emit green [O I] 557.7 nm wake; slower ones warm sodium/iron.
    const float fast = std::clamp((spd - 25.0f) / 40.0f, 0.0f, 1.0f);
    const glm::vec3 color = (mag < -4.0f)
        ? glm::vec3(0.78f, 1.0f, 0.88f)
        : glm::vec3(0.85f + 0.15f * (1.0f - fast), 0.95f + 0.05f * fast, 0.72f + 0.28f * fast);

    state.active.push_back({start, end, 0.0f, duration, mag, color});
}

} // namespace

uint32_t packPlanets(const derivean::CelestialFrame& celestial, std::array<PlanetGpuData, MaxPlanetsGpu>& out) {
    uint32_t count = 0;
    for (const auto& p : celestial.planets) {
        if (count >= MaxPlanetsGpu) break;
        glm::vec3 dir{float(p.dir[0]), float(p.dir[1]), float(p.dir[2])};
        const float len = glm::length(dir);
        if (len < 1e-5f) continue;
        dir /= len;

        const float mag = float(p.magnitude);
        // Physical Pogson flux curve: Venus (V ~ -4.4) shines brightly even in twilight; Uranus/Neptune stay faint.
        const float flux = std::min(std::pow(10.0f, -0.36f * (mag - 1.4f)), 16.0f);
        const float sizePx = std::clamp(2.0f + std::max(0.0f, 3.2f - mag) * 0.58f, 1.8f, 5.8f);
        const glm::vec3 col = bvToLinearRgb(float(p.bv));

        out[count].dirAndMag = glm::vec4(dir, mag);
        out[count].colorAndSize = glm::vec4(col * flux, sizePx);
        ++count;
    }
    return count;
}

uint32_t packComets(const derivean::CelestialFrame& celestial, std::array<CometRibbonGpuData, MaxCometRibbonsGpu>& out) {
    uint32_t count = 0;
    for (const auto& cm : celestial.comets) {
        if (count + 3u > MaxCometRibbonsGpu) break;
        if (cm.magnitude > 9.0) continue;

        glm::vec3 dir{float(cm.dir[0]), float(cm.dir[1]), float(cm.dir[2])};
        glm::vec3 ion{float(cm.ionTail[0]), float(cm.ionTail[1]), float(cm.ionTail[2])};
        glm::vec3 dust{float(cm.dustTail[0]), float(cm.dustTail[1]), float(cm.dustTail[2])};
        const float dirLen = glm::length(dir);
        if (dirLen < 1e-5f) continue;
        dir /= dirLen;

        const float flux = std::clamp(std::pow(10.0f, -0.36f * (float(cm.magnitude) - 2.6f)), 0.05f, 3.8f);
        const float tailLen = std::clamp(float(cm.tailRad), 0.012f, 0.34f);

        // 0: Isotropic circular coma & pseudo-nucleus billboard (originAndLen.w == 0 -> circular at all phase angles).
        out[count++] = {
            glm::vec4(dir, 0.0f),
            glm::vec4(0.0f, 1.0f, 0.0f, std::max(0.0065f, tailLen * 0.095f)),
            glm::vec4(0.86f, 0.96f, 1.00f, flux * 1.15f),
        };

        // Project 3D anti-solar/orbital tail vectors onto the sky tangent plane orthogonal to `dir`
        // so `sinPhase = length(tangent)` gives physical foreshortening without collapsing near opposition.
        auto emitTail = [&](const glm::vec3& rawAxis, float lenScale, float widthMin, float widthScale,
                            const glm::vec3& tint, float fluxScale) {
            const float aLen = glm::length(rawAxis);
            if (aLen < 1e-5f) return;
            const glm::vec3 aUnit = rawAxis / aLen;
            const glm::vec3 tang = aUnit - dir * glm::dot(aUnit, dir);
            const float sinPhase = glm::length(tang);
            if (sinPhase <= 0.02f) return;
            out[count++] = {
                glm::vec4(dir, tailLen * lenScale * sinPhase),
                glm::vec4(tang / sinPhase, std::max(widthMin, tailLen * widthScale)),
                glm::vec4(tint, flux * fluxScale),
            };
        };

        // 1: Straight pale-blue ionized CO+ plasma tail pointing anti-solar
        emitTail(ion, 1.0f, 0.0038f, 0.055f, {0.48f, 0.74f, 1.00f}, 0.62f);
        // 2: Broader warm-ivory dust tail lagging along the orbit
        emitTail(glm::length(dust) > 1e-5f ? dust : ion, 0.78f, 0.0065f, 0.115f, {1.00f, 0.90f, 0.72f}, 0.48f);
    }
    return count;
}

uint32_t stepMeteors(MeteorFieldState& state, const derivean::CelestialFrame& celestial,
                     float skyBrightness, float dt,
                     std::array<MeteorStreakGpuData, MaxMeteorsGpu>& out,
                     std::optional<TransientSkyLight>& outFireball) {
    outFireball.reset();
    const float stepDt = std::clamp(dt, 0.0f, 0.1f);
    const float darkFactor = std::clamp((0.28f - skyBrightness) / 0.24f, 0.0f, 1.0f);

    if (stepDt > 0.0f && darkFactor > 0.05f) {
        // 1. Annual IMO meteor showers scaled by radiant altitude sin(h_R) and sky darkness.
        for (const auto& sh : celestial.showers) {
            const float sinH = std::max(0.0f, float(sh.radiant[1]));
            if (sinH < 0.04f) continue;
            const float ratePerSec = (float(sh.zhr) * sinH * darkFactor) / 3600.0f;
            if (nextRand01(state.rng) < ratePerSec * stepDt) {
                spawnMeteor(state, sh.radiant, float(sh.speedKmS), float(sh.popIndex));
            }
        }
        // 2. Sporadic background (~12/hr base, doubling after midnight when Earth's orbital apex rises).
        const float apexY = std::max(0.0f, float(celestial.earthApex[1]));
        const float sporadicPerSec = (12.0f * (1.0f + 1.2f * apexY) * darkFactor) / 3600.0f;
        if (nextRand01(state.rng) < sporadicPerSec * stepDt) {
            const float az = nextRand01(state.rng) * kTwoPi;
            const float el = 0.2f + nextRand01(state.rng) * 0.75f;
            const float ce = std::sqrt(std::max(0.0f, 1.0f - el * el));
            const derivean::Position rad{
                std::cos(az) * ce * 0.6 + celestial.earthApex[0] * 0.4,
                el * 0.6 + double(apexY) * 0.4,
                std::sin(az) * ce * 0.6 + celestial.earthApex[2] * 0.4,
            };
            spawnMeteor(state, rad, 20.0f + nextRand01(state.rng) * 42.0f, 2.8f);
        }
    }

    uint32_t count = 0;
    float bestMag = 100.0f;
    for (int i = int(state.active.size()) - 1; i >= 0; --i) {
        auto& m = state.active[size_t(i)];
        m.age += stepDt;
        if (m.age >= m.duration) {
            state.active.erase(state.active.begin() + i);
            continue;
        }
        if (count >= MaxMeteorsGpu) continue;

        const float frac = std::clamp(m.age / std::max(m.duration, 1e-3f), 0.0f, 1.0f);
        const float headT = frac;
        const float tailT = std::max(0.0f, frac - 0.38f);
        const float env = std::sin(frac * 3.14159265f) * (0.70f + 0.30f * std::sin(frac * 3.14159265f * 3.0f));
        const float instMag = m.magnitude - 2.5f * std::log10(std::max(0.05f, env));
        const float flux = std::pow(10.0f, -0.4f * instMag);

        // Moonlight and twilight suppress faint streaks through the same sky brightness as the stars.
        if (flux * 120.0f < skyBrightness * 14.0f) continue;

        const glm::vec3 tailDir = glm::normalize(glm::mix(m.start, m.end, tailT));
        const glm::vec3 headDir = glm::normalize(glm::mix(m.start, m.end, headT));
        const float widthRad = (instMag < -4.0f) ? 0.0042f : 0.0017f;
        const float visualGain = std::min(8.0f, std::sqrt(flux * 180.0f) * 0.42f);

        out[count].startAndWidth = glm::vec4(tailDir, widthRad);
        out[count].endAndGain = glm::vec4(headDir, visualGain);
        out[count].colorAndHead = glm::vec4(m.color, instMag < -3.0f ? 2.4f : 1.1f);
        ++count;

        // Unified sky-light rule: bright fireballs (V < -4.5; mag -10 rivals near-full Moon) light the ground.
        if (instMag < -4.5f && instMag < bestMag) {
            bestMag = instMag;
            const float groundIrrad = std::clamp(std::pow(10.0f, -0.4f * (instMag + 10.0f)) * 0.16f, 0.0f, 2.4f);
            outFireball = TransientSkyLight{headDir, m.color, groundIrrad};
        }
    }
    return count;
}

} // namespace derivean::render
