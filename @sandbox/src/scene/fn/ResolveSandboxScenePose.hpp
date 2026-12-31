#pragma once

#include "sample-time/schema/SampleTime.hpp"
#include "scene/schema/SandboxLightingPreset.hpp"

#include <cstdint>
#include <glm/vec3.hpp>

namespace derivean::sandbox {

// Searches one planetary solar day so any showcase island receives crisp, physically consistent lighting immediately.
[[nodiscard]] double resolveSandboxSolarElapsedSeconds(const simulation::time::SampleTime& sampleTime,
                                                       std::uint64_t astronomySeed, const glm::dvec3& unitDirection,
                                                       SandboxLightingPreset preset) noexcept;

[[nodiscard]] double computeSandboxSolarElevationDegrees(const simulation::time::SampleTime& sampleTime,
                                                         std::uint64_t astronomySeed, const glm::dvec3& unitDirection,
                                                         double localElapsedSeconds) noexcept;

} // namespace derivean::sandbox
