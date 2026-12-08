#pragma once

namespace derivean::render::device { class GraphicsDevice; }

namespace derivean::application::test::interior::conduction {

bool verifyConductiveEnergyClosure(const render::device::GraphicsDevice& graphicsDevice);
bool verifyConductiveStepInvariance(const render::device::GraphicsDevice& graphicsDevice);
bool verifyCoolWaterDoesNotMeltCrust(const render::device::GraphicsDevice& graphicsDevice);
bool verifyPiecewiseGeothermalExchange(const render::device::GraphicsDevice& graphicsDevice);

} // namespace derivean::application::test::interior::conduction
