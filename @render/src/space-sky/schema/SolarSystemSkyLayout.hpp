#pragma once

#include <array>
#include <cstddef>
#include <glm/vec4.hpp>

namespace derivean::render::world {

inline constexpr std::size_t spaceSkyPlanetCount = 7U;

// Matches SolarSystemSkyLayout in SpaceSkyLayout.slang byte-for-byte.
// Planet order: 0=Mercury, 1=Venus, 2=Mars, 3=Jupiter, 4=Saturn, 5=Uranus, 6=Neptune.
struct alignas(16) SolarSystemSkyLayout {
    // xyz: geocentric unit direction in planet-fixed frame, w: display core angular radius [rad].
    std::array<glm::vec4, spaceSkyPlanetCount> planetDirectionAndAngularRadius{};
    // rgb: boosted linear radiance for planetary beacon, w: subtle optical glint/aureole weight.
    std::array<glm::vec4, spaceSkyPlanetCount> planetColorAndGlintScale{};
    // xyz: Saturn ring plane north unit axis (planet-fixed), w: abs(sin(ringOpeningAngle)).
    glm::vec4 saturnRingNorthAndOpeningSine{};
    // xyz: planet-fixed ecliptic north pole unit direction, w: Zodiacal Light intensity scale.
    glm::vec4 eclipticNorthAndZodiacalScale{};
    // xyz: periodic Great Comet unit direction (planet-fixed), w: coma angular radius [rad].
    glm::vec4 cometDirectionAndComaRadius{};
    // xyz: tangent-plane unit anti-sunward Type I ion tail axis, w: apparent tail length [rad].
    glm::vec4 cometIonTailAxisAndLength{};
    // xyz: tangent-plane unit trailing Type II dust tail axis, w: linear activity brightness.
    glm::vec4 cometDustTailAxisAndIntensity{};
    // xyz: IAU J2000 Galactic unit direction of rare supernova/SNR, w: active combined intensity scale.
    glm::vec4 supernovaGalacticDirectionAndIntensity{};
    // rgb: linear optical outburst chromaticity, w: expanding remnant shell apparent radius [rad].
    glm::vec4 supernovaColorAndRemnantRadius{};
    // x: Hadean protoplanetary zodiacal warmth [0..1], y: supernova outburst weight,
    // z: supernova remnant shell weight, w: deterministic filament phase [rad].
    glm::vec4 zodiacalWarmthAndSupernovaPhase{};
};

static_assert(sizeof(SolarSystemSkyLayout) == 352U);
static_assert(offsetof(SolarSystemSkyLayout, saturnRingNorthAndOpeningSine) == 224U);
static_assert(offsetof(SolarSystemSkyLayout, eclipticNorthAndZodiacalScale) == 240U);
static_assert(offsetof(SolarSystemSkyLayout, cometDirectionAndComaRadius) == 256U);
static_assert(offsetof(SolarSystemSkyLayout, supernovaGalacticDirectionAndIntensity) == 304U);
static_assert(offsetof(SolarSystemSkyLayout, supernovaColorAndRemnantRadius) == 320U);
static_assert(offsetof(SolarSystemSkyLayout, zodiacalWarmthAndSupernovaPhase) == 336U);

} // namespace derivean::render::world
