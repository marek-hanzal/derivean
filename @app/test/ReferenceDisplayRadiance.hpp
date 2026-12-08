#pragma once

#include <algorithm>
#include <cmath>
#include <glm/vec3.hpp>

namespace derivean::application::test {

// Reference AgX 16.5 EV tone map and IEC 61966-2-1 linear-to-sRGB transform matching ContinuumSurface.frag.slang
// so CPU BlackbodyRadiation.cpp and rendered GPU pixels are compared in the exact same color space & exposure.
inline glm::dvec3 applyReferenceAgxToneMapAndSrgb(const glm::dvec3& linearRadiance, double exposure) noexcept {
    constexpr double srgbToRec2020[3][3] = {
        {0.6274, 0.3293, 0.0433},
        {0.0691, 0.9195, 0.0113},
        {0.0164, 0.0880, 0.8956},
    };
    constexpr double rec2020ToSrgb[3][3] = {
        {1.6605, -0.5876, -0.0728},
        {-0.1246, 1.1329, -0.0083},
        {-0.0182, -0.1006, 1.1187},
    };
    constexpr double agxInset[3][3] = {
        {0.856627153315983, 0.0951212405381588, 0.0482516061458583},
        {0.137318972929847, 0.761241990602591, 0.101439036467562},
        {0.11189821299995, 0.0767994186031903, 0.811302368396859},
    };
    constexpr double agxOutset[3][3] = {
        {1.1271005818144368, -0.11060664309660323, -0.016493938717834573},
        {-0.1413297634984383, 1.157823702216272, -0.016493938717834257},
        {-0.14132976349843826, -0.11060664309660294, 1.2519364065950405},
    };
    const auto multiplyMatrix = [](const double matrix[3][3], const glm::dvec3& vector) noexcept -> glm::dvec3 {
        return glm::dvec3{
            matrix[0][0] * vector.x + matrix[0][1] * vector.y + matrix[0][2] * vector.z,
            matrix[1][0] * vector.x + matrix[1][1] * vector.y + matrix[1][2] * vector.z,
            matrix[2][0] * vector.x + matrix[2][1] * vector.y + matrix[2][2] * vector.z,
        };
    };

    glm::dvec3 color{
        std::max(linearRadiance.x * exposure, 0.0),
        std::max(linearRadiance.y * exposure, 0.0),
        std::max(linearRadiance.z * exposure, 0.0),
    };
    color = multiplyMatrix(agxInset, multiplyMatrix(srgbToRec2020, color));
    for (int channel = 0; channel < 3; ++channel) {
        const double clamped = std::max(color[channel], 1.0e-10);
        const double normalized = std::clamp((std::log2(clamped) - (-12.47393)) / (4.026069 - (-12.47393)), 0.0, 1.0);
        const double x2 = normalized * normalized;
        const double x4 = x2 * x2;
        color[channel] =
            15.5 * x4 * x2 - 40.14 * x4 * normalized + 31.96 * x4 - 6.868 * x2 * normalized +
            0.4298 * x2 + 0.1191 * normalized - 0.00232;
    }
    color = multiplyMatrix(agxOutset, color);
    for (int channel = 0; channel < 3; ++channel) {
        color[channel] = std::pow(std::max(color[channel], 0.0), 2.2);
    }
    color = multiplyMatrix(rec2020ToSrgb, color);
    glm::dvec3 srgbBytes{};
    for (int channel = 0; channel < 3; ++channel) {
        const double linear = std::clamp(color[channel], 0.0, 1.0);
        const double encoded =
            (linear <= 0.0031308) ? (linear * 12.92) : (1.055 * std::pow(linear, 1.0 / 2.4) - 0.055);
        srgbBytes[channel] = std::clamp(encoded, 0.0, 1.0) * 255.0;
    }
    return srgbBytes;
}

} // namespace derivean::application::test
