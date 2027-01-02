#pragma once

#include "sample-time/schema/SampleTime.hpp"
#include "scene/schema/SandboxLightingPreset.hpp"
#include "surface-explorer/schema/SurfaceExplorer.hpp"

#include <cstdint>
#include <glm/vec3.hpp>
#include <optional>

namespace derivean::sandbox {

// Searches one planetary solar day (optionally shifted by seasonalDayOffset for #747 Winter/Summer checks) so any
// showcase island or checklist scene receives physically consistent lighting immediately.
[[nodiscard]] double resolveSandboxSolarElapsedSeconds(
    const simulation::time::SampleTime& sampleTime, std::uint64_t astronomySeed, const glm::dvec3& unitDirection,
    SandboxLightingPreset preset, double seasonalDayOffset = 0.0,
    std::optional<double> explicitTargetSolarElevationDegrees = std::nullopt,
    bool preferWesternHemisphereSun = false) noexcept;

[[nodiscard]] double computeSandboxSolarElevationDegrees(const simulation::time::SampleTime& sampleTime,
                                                         std::uint64_t astronomySeed, const glm::dvec3& unitDirection,
                                                         double localElapsedSeconds) noexcept;

[[nodiscard]] glm::dvec3 computeSandboxSunDirectionUnit(const simulation::time::SampleTime& sampleTime,
                                                        std::uint64_t astronomySeed,
                                                        double localElapsedSeconds) noexcept;

// Computes explorer yaw and pitch looking directly along targetWorldDirectionUnit (plus optional pitch offset).
void computeSandboxOrientationTowardWorldDirection(const engine::surfaceExplorer::SurfaceExplorer& explorer,
                                                   const glm::dvec3& targetWorldDirectionUnit,
                                                   double pitchOffsetRadians, double& yawRadiansOut,
                                                   double& pitchRadiansOut) noexcept;

} // namespace derivean::sandbox
