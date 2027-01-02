#pragma once

#include <glm/vec4.hpp>

namespace derivean::render::world {

// Matches SolarOpticsLayout in SpaceSkyLayout.slang byte-for-byte (64 bytes, std140 aligned).
struct alignas(16) SolarOpticsLayout {
    glm::vec4 coronaNorthAndMinimumRadius{};
    glm::vec4 coronaPrimeMeridianAndMaximumRadius{};
    glm::vec4 coronaPositiveLongitudeAndSolarRadiusMeters{};
    glm::vec4 photosphereCenterRadianceAndLimbDarkening{};
};

static_assert(sizeof(SolarOpticsLayout) == 64U);

} // namespace derivean::render::world
