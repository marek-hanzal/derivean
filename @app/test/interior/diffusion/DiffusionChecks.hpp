#pragma once

namespace derivean::render::device { class GraphicsDevice; }

namespace derivean::application::test::interior::diffusion {

bool verifyLateralMantleDiffusion(const render::device::GraphicsDevice& graphicsDevice);
bool verifyMantleDiffusivityInvariance(const render::device::GraphicsDevice& graphicsDevice);

} // namespace derivean::application::test::interior::diffusion
