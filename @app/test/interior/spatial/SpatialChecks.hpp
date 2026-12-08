#pragma once

namespace derivean::render::device { class GraphicsDevice; }

namespace derivean::application::test::interior::spatial {

bool verifySurfaceInteriorBoundary(const render::device::GraphicsDevice& graphicsDevice);
bool verifyNearbyInteriorAnchors(const render::device::GraphicsDevice& graphicsDevice);

} // namespace derivean::application::test::interior::spatial
