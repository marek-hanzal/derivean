#pragma once

namespace derivean::render::device { class GraphicsDevice; }

namespace derivean::application::test::clock::warp {

bool verifyIceAlbedoAndOrbitalWarpDeterminism83(const render::device::GraphicsDevice& graphicsDevice);

bool verifyPlanetLiveClockAtGeologicalAges(const render::device::GraphicsDevice& graphicsDevice);

} // namespace derivean::application::test::clock::warp
