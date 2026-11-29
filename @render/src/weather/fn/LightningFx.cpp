#include "weather/type/LightningState.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::render {
namespace {

constexpr double kTwoPi = 6.28318530717958647692;

double nextRand(uint32_t& rng) {
    rng = rng * 1664525u + 1013904223u;
    return double(rng >> 8) * (1.0 / 16777216.0);
}

void subdivideBolt(const glm::dvec3& a, const glm::dvec3& b, int depth, double jitter,
                   float width, float glow, int branchBudget, uint32_t& rng,
                   std::vector<BoltSegmentWorld>& out, uint32_t maxSegs) {
    if (out.size() >= maxSegs) return;
    if (depth <= 0) {
        out.push_back({a, b, width, glow});
        return;
    }

    const glm::dvec3 mid(
        0.5 * (a.x + b.x) + (nextRand(rng) - 0.5) * jitter,
        0.5 * (a.y + b.y) + (nextRand(rng) - 0.5) * jitter * 0.28,
        0.5 * (a.z + b.z) + (nextRand(rng) - 0.5) * jitter);

    subdivideBolt(a, mid, depth - 1, jitter * 0.56, width, glow, branchBudget, rng, out, maxSegs);
    subdivideBolt(mid, b, depth - 1, jitter * 0.56, width * 0.94f, glow, branchBudget, rng, out, maxSegs);

    // Forked downward & outward side leaders peeling from major kinks.
    if (branchBudget > 0 && depth >= 2 && nextRand(rng) < 0.44 && out.size() + 4u < maxSegs) {
        const glm::dvec3 d = b - a;
        const double len = glm::length(d);
        const double ang = nextRand(rng) * kTwoPi;
        const double reach = len * (0.45 + nextRand(rng) * 0.45);
        const glm::dvec3 end(
            mid.x + std::cos(ang) * reach * 0.65,
            mid.y - std::abs(d.y) * (0.55 + nextRand(rng) * 0.35),
            mid.z + std::sin(ang) * reach * 0.65);
        subdivideBolt(mid, end, std::max(1, depth - 2), jitter * 0.45,
                      width * 0.54f, glow * 0.55f, branchBudget - 1, rng, out, maxSegs);
    }
}

// Smooth multi-return-stroke intensity curve: crisp initial peak + diminishing restrike pulses + soft exponential afterglow.
float boltEnvelope(float age, float duration, int strokes) {
    if (age < 0.0f || age >= duration) return 0.0f;
    const float u = age / std::max(duration, 1e-3f);
    float env = std::exp(-u * 4.2f);
    // Primary return stroke ramps fast in first ~25 ms then cools smoothly (avoids harsh strobe flicker).
    const float attack = std::clamp(age / 0.022f, 0.0f, 1.0f);
    env *= attack;

    for (int s = 1; s < strokes; ++s) {
        const float tPeak = 0.16f + 0.19f * float(s);
        const float du = u - tPeak;
        if (du > -0.04f && du < 0.25f) {
            const float pulse = std::exp(-std::pow(du / 0.055f, 2.0f)) * (0.68f / float(s));
            env = std::max(env, pulse);
        }
    }
    return std::clamp(env, 0.0f, 1.0f);
}

} // namespace

void buildFractalBolt(const derivean::LightningBolt& bolt, std::vector<BoltSegmentWorld>& out, uint32_t maxSegments) {
    out.clear();
    if (bolt.sheetOnly || maxSegments == 0u) return;

    uint32_t rng = bolt.seed ^ 0x9E3779B9u;
    if (rng == 0u) rng = 0xA5A5A5A5u;

    const glm::dvec3 top(bolt.top[0], bolt.top[1], bolt.top[2]);
    const glm::dvec3 base(bolt.base[0], bolt.base[1], bolt.base[2]);
    const double span = std::max(300.0, glm::length(top - base));
    const double jitter = std::clamp(span * 0.095, 95.0, 260.0);

    out.reserve(std::min<uint32_t>(maxSegments, 64u));
    subdivideBolt(top, base, 4, jitter, 4.2f, 1.0f, 2, rng, out, maxSegments);
}

LightningFrameOutput stepLightning(LightningFieldState& state, const derivean::Frame& frame,
                                   const std::array<double, 3>& renderOrigin, float dt) {
    LightningFrameOutput out{};
    if (frame.sphere.recentered || frame.timeJumped) {
        state.bolts.clear();
        return out;
    }

    const float stepDt = std::clamp(dt, 0.0f, 0.1f);

    // 1. Ingest authoritative 3D strikes emitted by @engine this frame (keeping at most 2 concurrent bolts).
    for (const auto& lb : frame.lightningBolts) {
        if (state.bolts.size() >= 2u) state.bolts.erase(state.bolts.begin());
        uint32_t rng = lb.seed ^ 0x3C6EF372u;
        ActiveLightningBolt active{};
        active.midWorld = glm::dvec3(
            0.5 * (lb.base[0] + lb.top[0]),
            lb.sheetOnly ? (0.5 * (lb.base[1] + lb.top[1])) : (lb.base[1] + 0.65 * (lb.top[1] - lb.base[1])),
            0.5 * (lb.base[2] + lb.top[2]));
        active.age = 0.0f;
        active.duration = float(0.46 + 0.28 * nextRand(rng));
        active.intensity = std::clamp(lb.intensity, 0.35f, 1.8f);
        active.strokes = 2 + int(nextRand(rng) * 2.5);
        active.sheetOnly = lb.sheetOnly;
        buildFractalBolt(lb, active.segments, MaxLightningSegmentsGpu / 2u);
        state.bolts.push_back(std::move(active));
    }

    // 2. Step active bolts, pack render-space 3D plasma ribbons, and accumulate cloud/fog/ground illumination.
    const glm::dvec3 eye(frame.eye[0], frame.eye[1], frame.eye[2]);
    float bestCloudFlash = 0.0f;
    float bestGroundStrength = 0.0f;

    for (int i = int(state.bolts.size()) - 1; i >= 0; --i) {
        auto& b = state.bolts[size_t(i)];
        b.age += stepDt;
        if (b.age >= b.duration) {
            state.bolts.erase(state.bolts.begin() + i);
            continue;
        }

        const float env = boltEnvelope(b.age, b.duration, b.strokes);
        const float flash = env * b.intensity;
        if (flash <= 0.005f) continue;

        // Cloud illumination: both sheet flashes and cloud-to-ground strokes illuminate surrounding clouds locally.
        const float cloudStrength = flash * (b.sheetOnly ? 1.35f : 1.15f);
        if (cloudStrength > bestCloudFlash) {
            bestCloudFlash = cloudStrength;
            out.cloudFlashPos = glm::vec4(
                float(b.midWorld.x - renderOrigin[0]),
                float(b.midWorld.y - renderOrigin[1]),
                float(b.midWorld.z - renderOrigin[2]),
                cloudStrength);
        }

        const glm::dvec3 toBolt = b.midWorld - eye;
        const double dist = std::max(80.0, glm::length(toBolt));
        const float distAtt = float(1.0 / (1.0 + std::pow(dist / 2600.0, 2.0)));
        out.fogFlash = std::min(1.4f, out.fogFlash + flash * distAtt * 0.85f);

        // Ground illumination: only cloud-to-ground strikes light the terrain around the strike (no global flash).
        if (!b.sheetOnly) {
            const float gStr = flash * distAtt * 1.15f;
            if (gStr > bestGroundStrength && gStr > 0.015f) {
                bestGroundStrength = gStr;
                const glm::dvec3 dir = toBolt / dist;
                out.groundFlash = TransientSkyLight{
                    glm::vec3(float(dir.x), float(std::max(0.12, dir.y)), float(dir.z)),
                    glm::vec3(0.76f, 0.86f, 1.35f),
                    gStr,
                };
            }

            // Pack camera-shifted 3D bolt segments for HDR additive plasma rendering.
            for (const auto& seg : b.segments) {
                if (out.segmentCount >= MaxLightningSegmentsGpu) break;
                const glm::vec3 a(
                    float(seg.a.x - renderOrigin[0]),
                    float(seg.a.y - renderOrigin[1]),
                    float(seg.a.z - renderOrigin[2]));
                const glm::vec3 bb(
                    float(seg.b.x - renderOrigin[0]),
                    float(seg.b.y - renderOrigin[1]),
                    float(seg.b.z - renderOrigin[2]));
                // Slight plasma channel thinning as the return stroke cools.
                const float w = seg.width * (0.65f + 0.55f * env);
                const float g = seg.glow * flash * 9.5f;
                out.segments[out.segmentCount++] = {glm::vec4(a, w), glm::vec4(bb, g)};
            }
        }
    }
    return out;
}

} // namespace derivean::render
