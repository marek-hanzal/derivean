#pragma once

namespace derivean::render::device { class GraphicsDevice; }

namespace derivean::application::test::clock::radiation {

bool verifyNoDeferredSurfaceRadiationShift84(const render::device::GraphicsDevice& graphicsDevice);
bool verifyPhysicalThermalColumnDepthAcrossDomains85(const render::device::GraphicsDevice& graphicsDevice);
bool verifyDoubleSingleSurfaceRadiationPrecision86(const render::device::GraphicsDevice& graphicsDevice);
bool verifyColdRadiativeWarmingSemigroup(const render::device::GraphicsDevice& graphicsDevice);

} // namespace derivean::application::test::clock::radiation
