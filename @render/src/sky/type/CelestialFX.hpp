#pragma once

#include "game/type/Frame.hpp"

#include <glm/glm.hpp>

#include <array>
#include <cstdint>
#include <optional>
#include <vector>

namespace derivean::render {

inline constexpr uint32_t MaxPlanetsGpu = 8;
inline constexpr uint32_t MaxCometRibbonsGpu = 24;
inline constexpr uint32_t MaxMeteorsGpu = 32;

// Unified transient sky light source (bright ground lightning strikes or magnitude < -4.5 fireballs).
struct TransientSkyLight {
    glm::vec3 dir{0.0f, 1.0f, 0.0f};   // ENU unit direction toward light source
    glm::vec3 color{0.80f, 0.90f, 1.0f};
    float strength{};                   // linear irradiance boost at eye/ground
};

// GPU-packed planet entry (32 bytes, 16-byte aligned).
struct alignas(16) PlanetGpuData {
    glm::vec4 dirAndMag{};    // xyz = ENU unit dir, w = visual magnitude V
    glm::vec4 colorAndSize{}; // rgb = linear B-V color * flux, w = angular/pixel boost
};

// GPU-packed comet ribbon (coma, straight CO+ ion tail, or curved dust tail; 48 bytes).
struct alignas(16) CometRibbonGpuData {
    glm::vec4 originAndLen{}; // xyz = coma ENU unit dir, w = angular length (rad)
    glm::vec4 axisAndWidth{}; // xyz = tail ENU unit dir, w = angular half-width (rad)
    glm::vec4 styleAndFlux{}; // rgb = linear tint, w = flux scale
};

// GPU-packed meteor streak (48 bytes).
struct alignas(16) MeteorStreakGpuData {
    glm::vec4 startAndWidth{}; // xyz = wake start ENU dir, w = angular half-width (rad)
    glm::vec4 endAndGain{};    // xyz = head ENU dir, w = HDR radiance gain
    glm::vec4 colorAndHead{};  // rgb = spectral emission color, w = head hotness boost
};

struct ActiveMeteor {
    glm::vec3 start{0.0f, 1.0f, 0.0f};
    glm::vec3 end{0.0f, 1.0f, 0.0f};
    float age{};
    float duration{0.5f};
    float magnitude{1.0f};
    glm::vec3 color{1.0f, 0.95f, 0.85f};
};

// Persistent stateful field for statistical IMO shower + sporadic meteor arrivals.
struct MeteorFieldState {
    std::vector<ActiveMeteor> active;
    uint32_t rng{0x51A7F31Bu};
};

// Packs up to 7 planets (Mercury..Neptune) from S2's CelestialFrame.
uint32_t packPlanets(const derivean::CelestialFrame& celestial, std::array<PlanetGpuData, MaxPlanetsGpu>& out);

// Packs active periodic & long-period comets (coma + blue CO+ ion tail + warm dust tail).
uint32_t packComets(const derivean::CelestialFrame& celestial, std::array<CometRibbonGpuData, MaxCometRibbonsGpu>& out);

// Steps statistical IMO meteor showers & sporadic background, packing visible streaks and returning the brightest fireball.
uint32_t stepMeteors(MeteorFieldState& state, const derivean::CelestialFrame& celestial,
                     float skyBrightness, float dt,
                     std::array<MeteorStreakGpuData, MaxMeteorsGpu>& out,
                     std::optional<TransientSkyLight>& outFireball);

} // namespace derivean::render
