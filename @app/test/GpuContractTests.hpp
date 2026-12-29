#pragma once

#include "device/service/GraphicsDevice.hpp"

namespace derivean::application::test {

bool verifyCaptureRecovery();
bool verifyDesktop(render::device::GraphicsDevice& graphicsDevice);
bool verifyDesktopUiInteractions(render::device::GraphicsDevice& graphicsDevice);
bool verifyOrbitalGlobe(render::device::GraphicsDevice& graphicsDevice);
bool verifyPlanetSurface(render::device::GraphicsDevice& graphicsDevice);
bool verifySurfaceLighting(render::device::GraphicsDevice& graphicsDevice);
bool verifySurfaceFlowStress(render::device::GraphicsDevice& graphicsDevice);
bool verifyHighSpeedFlight2000MetersPerSecond(render::device::GraphicsDevice& graphicsDevice);
bool verifyUnifiedSixRockTerrainGpu(render::device::GraphicsDevice& graphicsDevice);
bool verifyRendererPerformance(render::device::GraphicsDevice& graphicsDevice);
bool verifySolarOptics(render::device::GraphicsDevice& graphicsDevice);
bool verifyHudUploadRecovery(const render::device::GraphicsDevice& graphicsDevice);
bool verifySelfHealingChunkCacheAndCullingBounds(render::device::GraphicsDevice& graphicsDevice);
bool verifyVolumetricPlumeGpu(render::device::GraphicsDevice& graphicsDevice);
bool verifyAtmosphereOpticsGpu(render::device::GraphicsDevice& graphicsDevice);
bool verifyMagmaOceanCrustGpu(render::device::GraphicsDevice& graphicsDevice);
bool verifyCascadeShadowsAndOcclusionGpu(render::device::GraphicsDevice& graphicsDevice);
bool verifyVolumetricTerrainGpu(render::device::GraphicsDevice& graphicsDevice);
bool verifyStratigraphicShellParityGpu(const render::device::GraphicsDevice& graphicsDevice);
bool verifyThreeBandTerrainGpu(render::device::GraphicsDevice& graphicsDevice);
bool verifyArchetypeInstancesGpu(render::device::GraphicsDevice& graphicsDevice);
bool runTerrainVisualAuditGpu(render::device::GraphicsDevice& graphicsDevice);
bool runTerrainFoundationAuditGpu(render::device::GraphicsDevice& graphicsDevice);
bool runTerrainArchetypeShowcaseGpu(render::device::GraphicsDevice& graphicsDevice);

} // namespace derivean::application::test
