#pragma once

#include <cstdint>
#include <glm/vec4.hpp>

namespace derivean::render::volumetricFog {

inline constexpr float volumetricFogLocalLightKindPoint = 0.0f;
inline constexpr float volumetricFogLocalLightKindLineSegment = 1.0f;
inline constexpr float volumetricFogLocalLightKindSpotCone = 2.0f;

// Authoritative GPU local dynamic volumetric light (80 bytes, std140) evaluated inside Froxel Pass 1 using
// Henyey-Greenstein + Draine Mie forward scattering (Jendersie & d'Eon SIGGRAPH 2023) and Lagarde & de Rousiers
// (2014) smooth windowed inverse-square attenuation. Supports point lights (flares, bolides, flames), capsule/line
// segments (lightning channels), and directional cones (handheld flashlight).
struct alignas(16) VolumetricFogLocalLight {
    // xyz: light origin or segment start relative to camera eye [m], w: finite influence radius [m].
    glm::vec4 positionStartAndRangeMeters{0.0f, 0.0f, 0.0f, 0.0f};
    // xyz: segment end relative to camera eye [m] (equals positionStart for point/spot), w: core softening radius [m].
    glm::vec4 positionEndAndCoreRadiusMeters{0.0f, 0.0f, 0.0f, 0.25f};
    // xyz: linear HDR radiant intensity [W/sr equivalent in engine radiance units], w: light kind selector (0/1/2).
    glm::vec4 radianceColorAndLightKind{0.0f, 0.0f, 0.0f, volumetricFogLocalLightKindPoint};
    // xyz: unit spotlight cone axis in chart coordinates, w: inner cone cosine (spot only).
    glm::vec4 spotDirectionAndInnerCosine{0.0f, -1.0f, 0.0f, 1.0f};
    // x: outer cone cosine (spot only), y: phase droplet diameter [micrometers], z: volumetric gain multiplier, w: 0.
    glm::vec4 spotOuterCosineAndScatteringParameters{0.0f, 10.0f, 1.0f, 0.0f};
};

static_assert(sizeof(VolumetricFogLocalLight) == 80U);
static_assert(alignof(VolumetricFogLocalLight) == 16U);

} // namespace derivean::render::volumetricFog
