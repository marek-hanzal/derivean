#pragma once
#include "hydrostatic/schema/RadialIteration.hpp"
#include "hydrostatic/schema/ShellTrial.hpp"

namespace derivean::simulation::hydrostatic {
[[nodiscard]] std::expected<MaterialResponse, RadialError> evaluateShellMaterial(const RadialIteration& iteration,
                                                                                 const RadialShell& shell,
                                                                                 const MaterialRequest& request);

[[nodiscard]] std::expected<void, RadialError> checkInteriorFaces(const RadialIteration& iteration,
                                                                  std::span<const ShellTrial> trials);
} // namespace derivean::simulation::hydrostatic
