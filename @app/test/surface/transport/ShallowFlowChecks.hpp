#pragma once

namespace derivean::render::device { class GraphicsDevice; }

namespace derivean::application::test::surface::transport {

bool verifyShallowDepthConservationAndRunoff131(const render::device::GraphicsDevice& graphicsDevice);
bool verifyDonorSumPositivityLimiterCourant131(const render::device::GraphicsDevice& graphicsDevice);
bool verifyElevatedBedElevationShiftInvariance131(const render::device::GraphicsDevice& graphicsDevice);

} // namespace derivean::application::test::surface::transport
