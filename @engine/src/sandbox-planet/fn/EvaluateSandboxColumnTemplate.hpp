#pragma once

#include "sandbox-planet/schema/SandboxColumnTemplate.hpp"
#include "vector/schema/Vector3Double.hpp"

namespace derivean::engine::sandboxPlanet {

[[nodiscard]] SandboxColumnTemplate interpolateSandboxColumnTemplate(const SandboxColumnTemplate& first,
                                                                     const SandboxColumnTemplate& second,
                                                                     double blendWeight) noexcept;

[[nodiscard]] SandboxColumnTemplate evaluateSandboxColumnTemplateAtDirection(
    const core::Vector3Double& unitDirection) noexcept;

} // namespace derivean::engine::sandboxPlanet
