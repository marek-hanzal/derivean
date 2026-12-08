#include "surface/color/fn/BuildSurfaceGrainUniforms.hpp"

#include "voxel/constant/VoxelConstants.hpp"

#include <array>
#include <cmath>
#include <glm/vec2.hpp>
#include <numbers>

namespace derivean::render::world {

SurfaceGrainUniforms buildSurfaceGrainUniforms(double originEastMeters, double originNorthMeters) noexcept {
    constexpr int latticePeriod = 2048;
    constexpr double voxelsPerMeter = 1.0 / engine::voxel::voxelSizeMeters;
    constexpr double octaveRotationRadians = 37.0 * std::numbers::pi_v<double> / 180.0;
    constexpr std::array frequencies{0.77f, 0.133f, 0.024f};
    constexpr std::array offsets{
        glm::dvec2{3.1f, 7.4f}, glm::dvec2{17.3f, 9.1f}, glm::dvec2{43.7f, 29.4f},
    };

    // Surface coordinates use east for X and minus north for Z. Keep the anchor in double
    // precision until it has been transformed and reduced in the corresponding lattice.
    const glm::dvec2 originMeters{originEastMeters, -originNorthMeters};
    const auto wrapLatticePhase = [](double coordinate) noexcept {
        return static_cast<float>(std::remainder(coordinate, static_cast<double>(latticePeriod)));
    };
    SurfaceGrainUniforms uniforms{};
    uniforms.voxelLattice = glm::vec4{
        wrapLatticePhase(originMeters.x * voxelsPerMeter),
        wrapLatticePhase(originMeters.y * voxelsPerMeter),
        static_cast<float>(voxelsPerMeter),
        static_cast<float>(latticePeriod - 1),
    };
    for (std::size_t octave = 0U; octave < frequencies.size(); ++octave) {
        const double rotationRadians = static_cast<double>(octave + 1U) * octaveRotationRadians;
        const float cosine = static_cast<float>(std::cos(rotationRadians));
        const float sine = static_cast<float>(std::sin(rotationRadians));
        const float frequency = frequencies[octave];
        const glm::dvec2 coordinate = originMeters * static_cast<double>(frequency) + offsets[octave];
        uniforms.octaveTransforms[octave] = glm::vec4{
            wrapLatticePhase(cosine * coordinate.x - sine * coordinate.y),
            wrapLatticePhase(sine * coordinate.x + cosine * coordinate.y),
            cosine,
            sine,
        };
        uniforms.octaveFrequencies[static_cast<glm::vec4::length_type>(octave)] = frequency;
    }
    return uniforms;
}

} // namespace derivean::render::world
