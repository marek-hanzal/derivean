#pragma once

namespace derivean::render::device { class GraphicsDevice; }

namespace derivean::application::test::surface::horizon {

bool verifySurfaceHorizonRendering107(const render::device::GraphicsDevice& graphicsDevice);
bool verifySpatialPlanetSamplingOnTravel107(const render::device::GraphicsDevice& graphicsDevice);
bool verifyDistantHorizonsSmoothLod108(const render::device::GraphicsDevice& graphicsDevice);
bool verifyCrustReliefPathIndependenceVolumeAndHighProbe108(const render::device::GraphicsDevice& graphicsDevice);

} // namespace derivean::application::test::surface::horizon
