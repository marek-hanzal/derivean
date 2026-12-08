#pragma once

namespace derivean::render::device { class GraphicsDevice; }

namespace derivean::application::test::surface::seams {

bool verifySeamRenderingZeroHoles88(const render::device::GraphicsDevice& graphicsDevice);
bool verifySilicateMagmaIdentityPreserved89(const render::device::GraphicsDevice& graphicsDevice);
bool verifyDomain3PhysicalBoundaryNoWrap90(const render::device::GraphicsDevice& graphicsDevice);

} // namespace derivean::application::test::surface::seams
