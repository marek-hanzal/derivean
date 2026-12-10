#pragma once

#include <array>
#include <glm/vec4.hpp>

namespace derivean::render::world {

struct alignas(16) SolarOpticsLayout {
    glm::vec4 coronaNorthAndMinimumRadius{};
    glm::vec4 maximumCoronaRadiusAndSolarRadiusMeters{};
    glm::vec4 photosphereCenterRadianceAndLimbDarkening{};
    std::array<glm::vec4, 3> electronDensityTerms{}; // Equatorial density in m⁻³, radial exponent, latitude reduction and latitude exponent.
};

static_assert(sizeof(SolarOpticsLayout) == 96U);

} // namespace derivean::render::world
