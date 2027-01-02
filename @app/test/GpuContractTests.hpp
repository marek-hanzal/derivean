#pragma once

#include "device/service/GraphicsDevice.hpp"

namespace derivean::application::test {

bool verifyCaptureRecovery();
bool verifyEmbeddedResourceBundles(render::device::GraphicsDevice& graphicsDevice);
bool verifyDesktop(render::device::GraphicsDevice& graphicsDevice);
bool verifyDesktopUiInteractions(render::device::GraphicsDevice& graphicsDevice);
bool verifyOrbitalGlobe(render::device::GraphicsDevice& graphicsDevice);
bool verifyPlanetSurface(render::device::GraphicsDevice& graphicsDevice);
bool verifySurfaceLighting(render::device::GraphicsDevice& graphicsDevice);
bool verifySurfaceFlowStress(render::device::GraphicsDevice& graphicsDevice);
bool verifyHighSpeedFlight2000MetersPerSecond(render::device::GraphicsDevice& graphicsDevice);
bool verifyGpuMeshletsHiZFluidGpu(render::device::GraphicsDevice& graphicsDevice);
bool verifyGpuDrivenIndirectGpu(render::device::GraphicsDevice& graphicsDevice);
bool verifyRendererPerformance(render::device::GraphicsDevice& graphicsDevice);
bool verifySolarOptics(render::device::GraphicsDevice& graphicsDevice);
bool verifyHudUploadRecovery(const render::device::GraphicsDevice& graphicsDevice);
bool verifySelfHealingChunkCacheAndCullingBounds(render::device::GraphicsDevice& graphicsDevice);
bool verifyVolumetricPlumeGpu(render::device::GraphicsDevice& graphicsDevice);
bool verifyVolumetricCloudsGpu(render::device::GraphicsDevice& graphicsDevice);
bool verifyAtmosphereOpticsGpu(render::device::GraphicsDevice& graphicsDevice);
bool verifyAuroraAirglowGpu(render::device::GraphicsDevice& graphicsDevice);
bool verifyGpuSurfelRasterizerGpu(render::device::GraphicsDevice& graphicsDevice);
bool verifyProceduralPbrCacheGpu(render::device::GraphicsDevice& graphicsDevice);
bool verifyTerrainPolishGpu(render::device::GraphicsDevice& graphicsDevice);
bool verifyLiveMesoPlanetIntegrationGpu(render::device::GraphicsDevice& graphicsDevice);
bool verifyAsyncJoltDmaReadbackGpu(render::device::GraphicsDevice& graphicsDevice);
bool verifySurfaceAnchorSlotsGpu(render::device::GraphicsDevice& graphicsDevice);
bool verifyMaterialInventoryGpu(render::device::GraphicsDevice& graphicsDevice);
bool verifyHorizonPanoramaGpu(render::device::GraphicsDevice& graphicsDevice);
bool verifyPerformanceBenchmarkGate(render::device::GraphicsDevice& graphicsDevice);
bool verifyPlanetTourVerifierContracts(render::device::GraphicsDevice& graphicsDevice);
bool verifyVirtualShadowMapsGpu(render::device::GraphicsDevice& graphicsDevice);
bool verifyVirtualTerrainTexturingGpu(render::device::GraphicsDevice& graphicsDevice);
bool verifyFilmicPostProcessGpu(render::device::GraphicsDevice& graphicsDevice);
bool verifyTemporalSuperResolutionGpu(render::device::GraphicsDevice& graphicsDevice);
bool verifyPipelineCacheAndPrewarmGpu(render::device::GraphicsDevice& graphicsDevice);
bool verifyVisibilityBitmaskOcclusionGpu(render::device::GraphicsDevice& graphicsDevice);
bool verifyOctahedralNormalsAndFp16Gpu(render::device::GraphicsDevice& graphicsDevice);
bool verifyQuantizedMeshletVerticesGpu(render::device::GraphicsDevice& graphicsDevice);
bool verifyFramePacingAndQuietModeGpu(render::device::GraphicsDevice& graphicsDevice);
bool verifyEpipolarGodRaysGpu(render::device::GraphicsDevice& graphicsDevice);
bool verifyVolumetricFogGpu(render::device::GraphicsDevice& graphicsDevice);
bool verifyWaveTileClassificationGpu(render::device::GraphicsDevice& graphicsDevice);
bool verifyUnifiedMemoryFastPathGpu(render::device::GraphicsDevice& graphicsDevice);
bool verifyRadianceCascadesGpu(render::device::GraphicsDevice& graphicsDevice);
bool verifyRenderGraphTransientAliasingGpu(render::device::GraphicsDevice& graphicsDevice);
bool verifyAsyncComputeOverlapGpu(render::device::GraphicsDevice& graphicsDevice);
bool verifyHdrDisplayOutputGpu(render::device::GraphicsDevice& graphicsDevice);
bool verifyVariableRateShadingGpu(render::device::GraphicsDevice& graphicsDevice);
bool verifyGpuSoftwareRasterizerGpu(render::device::GraphicsDevice& graphicsDevice);
bool verifyUnifiedGpuFluidPipelineGpu(render::device::GraphicsDevice& graphicsDevice);
bool verifyZeroGrowthExtremeLodGpu(render::device::GraphicsDevice& graphicsDevice);
bool runTerrainVisualAuditGpu(render::device::GraphicsDevice& graphicsDevice);
bool runTerrainFoundationAuditGpu(render::device::GraphicsDevice& graphicsDevice);
bool runTerrainArchetypeShowcaseGpu(render::device::GraphicsDevice& graphicsDevice);

} // namespace derivean::application::test
