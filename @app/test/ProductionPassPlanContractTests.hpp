#pragma once

#include "device/service/GraphicsDevice.hpp"

namespace derivean::application::test {

// Verifies that production GPU dispatch (PlanetStep, RadiativeJump, SurfaceStep) executes strictly from
// the validated CompiledProductionSimulationPlan across toggle combinations and rejects mutated production
// plans missing mandatory phase equilibration (#136).
bool verifyProductionPassPlanContracts136(const render::device::GraphicsDevice& graphicsDevice);

} // namespace derivean::application::test
