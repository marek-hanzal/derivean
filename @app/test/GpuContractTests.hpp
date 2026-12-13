#pragma once

#include "device/service/GraphicsDevice.hpp"

namespace derivean::application::test {

bool verifyRegionalSurfaceRelief();
bool verifyPlanetTicks();
bool verifyPlanetEventMap(const render::device::GraphicsDevice& graphicsDevice);
bool verifySurfaceHudLayout(const render::device::GraphicsDevice& graphicsDevice);
bool verifyGenerationLifecycleHud(const render::device::GraphicsDevice& graphicsDevice);
bool verifyPlanetSurface(render::device::GraphicsDevice& graphicsDevice);
bool verifyThermalGlobeSky(const render::device::GraphicsDevice& graphicsDevice);
bool verifyFaultMap(const render::device::GraphicsDevice& graphicsDevice);
bool verifyReliefMap(const render::device::GraphicsDevice& graphicsDevice);
bool verifyPlateMap(const render::device::GraphicsDevice& graphicsDevice);
bool verifyMagmaInspector(const render::device::GraphicsDevice& graphicsDevice);
bool verifyLavaInspector(const render::device::GraphicsDevice& graphicsDevice);
bool verifyLavaMap(const render::device::GraphicsDevice& graphicsDevice);
bool verifyMagmaMap(const render::device::GraphicsDevice& graphicsDevice);
bool verifyGlobeStorage(const render::device::GraphicsDevice& graphicsDevice);
bool verifyEclipseOptics(const render::device::GraphicsDevice& graphicsDevice);
bool verifyHudUploadRecovery(const render::device::GraphicsDevice& graphicsDevice);

} // namespace derivean::application::test
