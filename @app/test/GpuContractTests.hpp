#pragma once

#include "device/service/GraphicsDevice.hpp"

namespace derivean::application::test {

bool verifyRegionalSurfaceRelief();
bool verifySurfaceCoolingSession();
bool verifyPlanetTicks();
bool verifyPlanetEventMap(const render::device::GraphicsDevice& graphicsDevice);
bool verifySurfaceHudLayout(const render::device::GraphicsDevice& graphicsDevice);
bool verifyGenerationLifecycleHud(const render::device::GraphicsDevice& graphicsDevice);
bool verifyPlanetSurface(render::device::GraphicsDevice& graphicsDevice);
bool verifyThermalGlobeSky(const render::device::GraphicsDevice& graphicsDevice);
bool verifyVoronoiGlobeStorage(const render::device::GraphicsDevice& graphicsDevice);
bool verifyEclipseOptics(const render::device::GraphicsDevice& graphicsDevice);
bool verifyHudUploadRecovery(const render::device::GraphicsDevice& graphicsDevice);

} // namespace derivean::application::test
