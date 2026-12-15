#pragma once

#include "device/service/GraphicsDevice.hpp"

namespace derivean::application::test {

bool verifyCaptureRecovery();
bool verifyDesktop(render::device::GraphicsDevice& graphicsDevice);
bool measureFlightTerrain(render::device::GraphicsDevice& graphicsDevice);
bool verifyTerrainLighting(render::device::GraphicsDevice& graphicsDevice);
bool verifyFlightNativeSeam(render::device::GraphicsDevice& graphicsDevice);
bool verifyFlightTerrain(render::device::GraphicsDevice& graphicsDevice);
bool verifyVoxelTerrain(render::device::GraphicsDevice& graphicsDevice);
bool verifyGlobe(render::device::GraphicsDevice& graphicsDevice);
bool verifyGlobeOcclusion(render::device::GraphicsDevice& graphicsDevice);
bool verifyDryBasin(render::device::GraphicsDevice& graphicsDevice);
bool verifyHudUploadRecovery(const render::device::GraphicsDevice& graphicsDevice);

} // namespace derivean::application::test
