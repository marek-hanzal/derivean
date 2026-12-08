#pragma once

namespace derivean::render::device { class GraphicsDevice; }

namespace derivean::application::test::interior::convection {

bool verifyMantlePlumeDevelopment(const render::device::GraphicsDevice& graphicsDevice);
bool verifyMantlePlumeCrustRemelt(const render::device::GraphicsDevice& graphicsDevice);
bool verifyDefaultMantleWarp(const render::device::GraphicsDevice& graphicsDevice);
bool verifyBasalCrustErosion(const render::device::GraphicsDevice& graphicsDevice);
bool verifyMantleConvectionSwitch(const render::device::GraphicsDevice& graphicsDevice);

} // namespace derivean::application::test::interior::convection
