// Cohesive GPU contract suite (315 lines) for Issue #855: Karis et al. (SIGGRAPH 2021, Nanite) 8-byte quantized
// meshlet vertex compression + Cigolle et al. (JCGT 2014) 16-bit snorm8x2 octahedral normals, exact boundary snapping,
// virtual skirt parity, live AdaptiveTerrain GPU readback + normal/seam audit, and VRAM savings verification.
#include "GpuContractTests.hpp"

#include "AdaptiveTerrainReadbackSnapshot.hpp"
#include "AdaptiveTerrainTriangleCollisionParityCheck.hpp"
#include "TemporalSuperResolutionTestHelpers.hpp"
#include "desktop/schema/DesktopScene.hpp"
#include "gpu-meshlets/constant/GpuTerrainMeshletConstants.hpp"
#include "gpu-meshlets/fn/QuantizeGpuTerrainMeshletVertex.hpp"
#include "gpu-meshlets/schema/GpuTerrainMeshletQuantizationBounds.hpp"
#include "gpu-meshlets/schema/GpuTerrainMeshletVertex.hpp"
#include "ui/DesktopUiTestHelpers.hpp"
#include "world/fn/OctahedralNormalEncoding.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <glm/geometric.hpp>
#include <glm/vec3.hpp>
#include <limits>
#include <numbers>
#include <vector>

namespace derivean::application::test {
namespace {

static_assert(sizeof(render::gpuMeshlets::GpuTerrainMeshletVertex) == 8U);
static_assert(alignof(render::gpuMeshlets::GpuTerrainMeshletVertex) == 8U);
static_assert(sizeof(render::gpuMeshlets::GpuTerrainMeshletQuantizationBounds) == 32U);
static_assert(alignof(render::gpuMeshlets::GpuTerrainMeshletQuantizationBounds) == 16U);

[[nodiscard]] bool verifyQuantizedPositionAndSeamContract() {
    using namespace render::gpuMeshlets;
    constexpr float patchEdgeMeters = 10.0f;
    constexpr float patchWestMeters = -128.0f;
    constexpr float patchNorthMeters = 256.0f;
    constexpr float minimumElevationMeters = 412.5f;
    constexpr float maximumElevationMeters = 421.25f;
    constexpr float skirtDropMeters = 0.8f;

    const GpuTerrainMeshletQuantizationBounds westBounds =
        buildGpuTerrainMeshletQuantizationBounds(patchWestMeters, patchNorthMeters, patchEdgeMeters,
                                                 minimumElevationMeters, maximumElevationMeters, skirtDropMeters, 14U);
    const GpuTerrainMeshletQuantizationBounds eastNeighborBounds = buildGpuTerrainMeshletQuantizationBounds(
        patchWestMeters + patchEdgeMeters, patchNorthMeters, patchEdgeMeters, minimumElevationMeters - 1.5f,
        maximumElevationMeters + 2.0f, skirtDropMeters, 14U);

    double maximumPositionErrorMillimeters = 0.0;
    bool exactBoundarySnapping = true;
    bool sharedEdgeHorizontalMatch = true;
    bool virtualSkirtParity = true;

    for (std::uint32_t southIndex = 0U; southIndex < gpuTerrainMeshletGridPointsPerSide; ++southIndex) {
        for (std::uint32_t eastIndex = 0U; eastIndex < gpuTerrainMeshletGridPointsPerSide; ++eastIndex) {
            const float normalizedEast =
                static_cast<float>(eastIndex) / static_cast<float>(gpuTerrainMeshletQuadsPerSide);
            const float normalizedSouth =
                static_cast<float>(southIndex) / static_cast<float>(gpuTerrainMeshletQuadsPerSide);
            const float trueEast = patchWestMeters + normalizedEast * patchEdgeMeters;
            const float trueSouth = patchNorthMeters + normalizedSouth * patchEdgeMeters;
            const float wavePhase = normalizedEast * 2.1f + normalizedSouth * 3.4f;
            const float trueElevation = minimumElevationMeters + (maximumElevationMeters - minimumElevationMeters) *
                                                                     (0.5f + 0.5f * std::sin(wavePhase));
            const glm::vec3 referenceNormal = glm::normalize(glm::vec3{0.25f, 0.92f, -0.30f});

            const GpuTerrainMeshletVertex packed = packGpuTerrainMeshletVertexNormalized(
                normalizedEast, normalizedSouth, trueElevation, referenceNormal, westBounds);
            const std::uint32_t quantizedEast = packed.packedChartEastAndSouth & 0xFFFFU;
            const std::uint32_t quantizedSouth = (packed.packedChartEastAndSouth >> 16U) & 0xFFFFU;
            if (eastIndex == 0U && quantizedEast != 0U) {
                exactBoundarySnapping = false;
            }
            if (eastIndex == gpuTerrainMeshletQuadsPerSide && quantizedEast != 65535U) {
                exactBoundarySnapping = false;
            }
            if (southIndex == 0U && quantizedSouth != 0U) {
                exactBoundarySnapping = false;
            }
            if (southIndex == gpuTerrainMeshletQuadsPerSide && quantizedSouth != 65535U) {
                exactBoundarySnapping = false;
            }

            const glm::vec3 unpacked = unpackGpuTerrainMeshletChartPosition(packed, westBounds, false);
            const double errorEastMeters = std::abs(static_cast<double>(unpacked.x) - static_cast<double>(trueEast));
            const double errorElevationMeters =
                std::abs(static_cast<double>(unpacked.y) - static_cast<double>(trueElevation));
            const double errorSouthMeters = std::abs(static_cast<double>(unpacked.z) - static_cast<double>(trueSouth));
            const double pointErrorMillimeters =
                1000.0 * std::sqrt(errorEastMeters * errorEastMeters + errorElevationMeters * errorElevationMeters +
                                   errorSouthMeters * errorSouthMeters);
            maximumPositionErrorMillimeters = std::max(maximumPositionErrorMillimeters, pointErrorMillimeters);

            if (eastIndex == gpuTerrainMeshletQuadsPerSide) {
                const GpuTerrainMeshletVertex neighborPacked = packGpuTerrainMeshletVertexNormalized(
                    0.0f, normalizedSouth, trueElevation, referenceNormal, eastNeighborBounds);
                const glm::vec3 neighborUnpacked =
                    unpackGpuTerrainMeshletChartPosition(neighborPacked, eastNeighborBounds, false);
                if (unpacked.x != neighborUnpacked.x || unpacked.z != neighborUnpacked.z) {
                    sharedEdgeHorizontalMatch = false;
                }
            }
        }
    }

    for (std::uint32_t skirtOffset = 0U; skirtOffset < gpuTerrainMeshletSkirtVertexCount; ++skirtOffset) {
        bool isSkirt = false;
        const std::uint32_t storageSlot =
            resolveTerrainMeshletStorageVertexSlot(gpuTerrainMeshletSurfaceVertexCount + skirtOffset, isSkirt);
        const std::uint32_t eastIndex = storageSlot % gpuTerrainMeshletGridPointsPerSide;
        const std::uint32_t southIndex = storageSlot / gpuTerrainMeshletGridPointsPerSide;
        const GpuTerrainMeshletVertex topVertex = packGpuTerrainMeshletVertexNormalized(
            static_cast<float>(eastIndex) / 8.0f, static_cast<float>(southIndex) / 8.0f, 416.0f, {0.0f, 1.0f, 0.0f},
            westBounds);
        const glm::vec3 topPosition = unpackGpuTerrainMeshletChartPosition(topVertex, westBounds, false);
        const glm::vec3 bottomPosition = unpackGpuTerrainMeshletChartPosition(topVertex, westBounds, isSkirt);
        if (!isSkirt || topPosition.x != bottomPosition.x || topPosition.z != bottomPosition.z ||
            std::abs((topPosition.y - bottomPosition.y) - skirtDropMeters) > 1.0e-4f) {
            virtualSkirtParity = false;
        }
    }

    const bool passed = exactBoundarySnapping && sharedEdgeHorizontalMatch && virtualSkirtParity &&
                        maximumPositionErrorMillimeters < 0.20;
    std::printf("[quantized-meshlet-vertices] position10m maxError=%.4fmm boundarySnap=%d sharedEdgeExact=%d "
                "virtualSkirt=%d -> %s\n",
                maximumPositionErrorMillimeters, exactBoundarySnapping ? 1 : 0, sharedEdgeHorizontalMatch ? 1 : 0,
                virtualSkirtParity ? 1 : 0, passed ? "PASS" : "FAIL");
    return passed;
}

[[nodiscard]] bool verifyOctahedralSnorm8x2Contract() {
    using namespace render::world;
    constexpr std::uint32_t fibonacciDirectionCount = 10000U;
    double maximumAngularErrorDegrees = 0.0;
    std::uint32_t invalidNormalCount = 0U;
    const double goldenAngleRadians = std::numbers::pi * (3.0 - std::sqrt(5.0));

    for (std::uint32_t sampleIndex = 0U; sampleIndex < fibonacciDirectionCount; ++sampleIndex) {
        const double heightY =
            1.0 - (2.0 * (static_cast<double>(sampleIndex) + 0.5)) / static_cast<double>(fibonacciDirectionCount);
        const double radialRing = std::sqrt(std::max(0.0, 1.0 - heightY * heightY));
        const double azimuthRadians = goldenAngleRadians * static_cast<double>(sampleIndex);
        const glm::vec3 referenceNormal = glm::normalize(glm::vec3{
            static_cast<float>(std::cos(azimuthRadians) * radialRing),
            static_cast<float>(heightY),
            static_cast<float>(std::sin(azimuthRadians) * radialRing),
        });
        const glm::vec3 decodedNormal = unpackOctahedralNormalSnorm8x2(packOctahedralNormalSnorm8x2(referenceNormal));
        if (!std::isfinite(decodedNormal.x) || !std::isfinite(decodedNormal.y) || !std::isfinite(decodedNormal.z) ||
            std::abs(static_cast<double>(glm::length(decodedNormal)) - 1.0) > 1.0e-5) {
            ++invalidNormalCount;
            continue;
        }
        const double deltaX = static_cast<double>(referenceNormal.x) - static_cast<double>(decodedNormal.x);
        const double deltaY = static_cast<double>(referenceNormal.y) - static_cast<double>(decodedNormal.y);
        const double deltaZ = static_cast<double>(referenceNormal.z) - static_cast<double>(decodedNormal.z);
        const double chordLength = std::sqrt(deltaX * deltaX + deltaY * deltaY + deltaZ * deltaZ);
        const double angularErrorDegrees =
            2.0 * std::asin(std::clamp(0.5 * chordLength, 0.0, 1.0)) * (180.0 / std::numbers::pi);
        maximumAngularErrorDegrees = std::max(maximumAngularErrorDegrees, angularErrorDegrees);
    }

    // Exhaustively audit all 65,536 possible 16-bit snorm8x2 patterns plus NaN/Inf/zero encode inputs.
    for (std::uint32_t bitPattern = 0U; bitPattern <= 0xFFFFU; ++bitPattern) {
        const glm::vec3 decodedNormal = unpackOctahedralNormalSnorm8x2(bitPattern);
        if (!std::isfinite(decodedNormal.x) || !std::isfinite(decodedNormal.y) || !std::isfinite(decodedNormal.z) ||
            std::abs(glm::length(decodedNormal) - 1.0f) > 1.0e-5f) {
            ++invalidNormalCount;
        }
    }
    const float quietNotANumber = std::numeric_limits<float>::quiet_NaN();
    const float positiveInfinity = std::numeric_limits<float>::infinity();
    for (const glm::vec3& brokenInput : std::array<glm::vec3, 3U>{
             {{0.0f, 0.0f, 0.0f}, {quietNotANumber, 0.0f, 0.0f}, {positiveInfinity, -positiveInfinity, 0.0f}}}) {
        const glm::vec3 fallback = unpackOctahedralNormalSnorm8x2(packOctahedralNormalSnorm8x2(brokenInput));
        if (!std::isfinite(fallback.x) || !std::isfinite(fallback.y) || !std::isfinite(fallback.z)) {
            ++invalidNormalCount;
        }
    }

    const bool passed = invalidNormalCount == 0U && maximumAngularErrorDegrees < 1.0;
    std::printf("[quantized-meshlet-vertices] snorm8x2 directions=%u allBitPatterns=65536 maxAngularErrorDeg=%.4f "
                "invalid=%u -> %s\n",
                fibonacciDirectionCount, maximumAngularErrorDegrees, invalidNormalCount, passed ? "PASS" : "FAIL");
    return passed;
}

} // namespace

bool verifyQuantizedMeshletVerticesGpu(render::device::GraphicsDevice& graphicsDevice) {
    bool passed = verifyQuantizedPositionAndSeamContract() && verifyOctahedralSnorm8x2Contract();
    DesktopScene scene;
    if (!scene.planet.start(makeFastSandboxTestConfiguration(2U, 42U, 10U)) || !waitPlanetReady(scene.planet)) {
        return false;
    }
    const auto orbitalPrepared = scene.planet.prepare(false);
    if (!orbitalPrepared || !(*orbitalPrepared)->status.snapshot) {
        return false;
    }
    const auto sunDirection = (*orbitalPrepared)->spaceSky.sunDirectionAndIrradianceScale;
    const core::Vector3Double sunlitLanding{sunDirection.x, sunDirection.y, sunDirection.z};
    if (!scene.planet.enterLocalSurface(sunlitLanding, true, 160.0, 0.35, -0.18).has_value()) {
        return false;
    }
    const auto surfacePrepared = scene.planet.prepare(false);
    if (!surfacePrepared || !(*surfacePrepared)->status.snapshot) {
        return false;
    }
    const auto& frame = **surfacePrepared;
    const double radiusMeters = frame.status.snapshot->reference.meanSurfaceRadiusMeters;
    render::world::SpaceSkyTextures skyTextures;
    render::world::PlanetSurfaceRenderer renderer;
    OffscreenGpuReadbackTarget offscreenTarget;
    if (!skyTextures.initialize(graphicsDevice) || !renderer.initialize(graphicsDevice)) {
        return false;
    }
    renderer.setSharedWorkQueue(scene.planet.sharedInteractiveWorkQueue());
    renderer.setSurfaceLandingGeneration(frame.surface.surfaceLandingGeneration);
    render::world::PlanetSurfaceDrawOptions options{
        .allowProgressiveChunkStreaming = false,
        .allowStaggeredClipmapReset = false,
        .surfaceAtmosphericPressureScale =
            static_cast<float>(frame.surfaceAtmosphericRendering.surfaceAtmosphericPressureScale),
        .atmosphericScaleHeightMeters =
            static_cast<float>(frame.surfaceAtmosphericRendering.atmosphericScaleHeightMeters),
        .atmosphericOptics = frame.surfaceAtmosphericRendering.atmosphericOptics,
        .exposureAdaptationDeltaSeconds = 0.0f,
    };

    const auto highDefinitionFrame = renderTimedTemporalSurfaceFrame(
        graphicsDevice, renderer, skyTextures, offscreenTarget, frame.surface.explorer, radiusMeters, frame.spaceSky,
        frame.surface.relief.get(), options, 1280U, 720U, false);
    const double adaptiveTerrainMegabytes =
        static_cast<double>(renderer.adaptiveTerrainRenderer().allocatedGpuBytes()) / (1024.0 * 1024.0);
    const auto liveHighDynamicRangeAudit = planetTour::downloadAndAuditHighDynamicRangeTexture(
        graphicsDevice.deviceHandle(), renderer.filmicPostProcess().hdrSceneTexture(),
        renderer.filmicPostProcess().hdrSceneFormat(), renderer.filmicPostProcess().hdrSceneWidthPixels(),
        renderer.filmicPostProcess().hdrSceneHeightPixels(), "QuantizedMeshletLiveHdr");

    // Read back synthesized GPU vertices and quantization bounds from active leaves to verify exact border snapping,
    // finite reconstructed positions, and unit-length unpacked snorm8x2 octahedral normals across all surface slots.
    const AdaptiveTerrainReadbackSnapshot snapshot =
        downloadAdaptiveTerrainQuadtreeSnapshot(graphicsDevice, renderer.adaptiveTerrainRenderer());
    bool gpuBorderSnapAndBoundsValid = snapshot.valid && snapshot.activeLeafCount > 0U;
    std::uint32_t invalidGpuNormalCount = 0U;
    if (gpuBorderSnapAndBoundsValid) {
        const std::uint32_t sampleLeafCount = std::min(snapshot.activeLeafCount, 16U);
        constexpr std::uint32_t verticesPerPatch = render::gpuMeshlets::gpuTerrainMeshletSurfaceVertexCount;
        std::vector<render::gpuMeshlets::GpuTerrainMeshletVertex> gpuVertices(
            static_cast<std::size_t>(sampleLeafCount) * verticesPerPatch);
        std::vector<render::gpuMeshlets::GpuTerrainMeshletQuantizationBounds> gpuBounds(sampleLeafCount);
        gpuBorderSnapAndBoundsValid =
            downloadAdaptiveTerrainBufferRange(
                graphicsDevice.deviceHandle(), renderer.adaptiveTerrainRenderer().activePatchVerticesBuffer(), 0U,
                static_cast<std::uint32_t>(gpuVertices.size() * sizeof(render::gpuMeshlets::GpuTerrainMeshletVertex)),
                gpuVertices.data()) &&
            downloadAdaptiveTerrainBufferRange(
                graphicsDevice.deviceHandle(), renderer.adaptiveTerrainRenderer().activePatchQuantizationBoundsBuffer(),
                0U,
                static_cast<std::uint32_t>(gpuBounds.size() *
                                           sizeof(render::gpuMeshlets::GpuTerrainMeshletQuantizationBounds)),
                gpuBounds.data());
        for (std::uint32_t leafIndex = 0U; leafIndex < sampleLeafCount && gpuBorderSnapAndBoundsValid; ++leafIndex) {
            const auto* patch = gpuVertices.data() + static_cast<std::size_t>(leafIndex) * verticesPerPatch;
            const auto& bounds = gpuBounds[leafIndex];
            const bool boundsFinite = std::isfinite(bounds.originAndHorizontalEdgeMeters.x) &&
                                      std::isfinite(bounds.originAndHorizontalEdgeMeters.y) &&
                                      std::isfinite(bounds.originAndHorizontalEdgeMeters.z) &&
                                      bounds.originAndHorizontalEdgeMeters.w > 0.0f &&
                                      bounds.elevationSpanSkirtAndMetadata.x > 0.0f;
            const bool cornersSnapped = (patch[0U].packedChartEastAndSouth == 0U) &&
                                        ((patch[8U].packedChartEastAndSouth & 0xFFFFU) == 65535U) &&
                                        (((patch[72U].packedChartEastAndSouth >> 16U) & 0xFFFFU) == 65535U) &&
                                        (patch[80U].packedChartEastAndSouth == 0xFFFFFFFFU);
            for (std::uint32_t vertexSlot = 0U; vertexSlot < verticesPerPatch; ++vertexSlot) {
                const glm::vec3 position =
                    render::gpuMeshlets::unpackGpuTerrainMeshletChartPosition(patch[vertexSlot], bounds, false);
                const glm::vec3 normal = render::gpuMeshlets::unpackGpuTerrainMeshletChartNormal(patch[vertexSlot]);
                if (!std::isfinite(position.x) || !std::isfinite(position.y) || !std::isfinite(position.z) ||
                    !std::isfinite(normal.x) || !std::isfinite(normal.y) || !std::isfinite(normal.z) ||
                    std::abs(glm::length(normal) - 1.0f) > 1.0e-4f) {
                    ++invalidGpuNormalCount;
                }
            }
            if (!boundsFinite || !cornersSnapped) {
                gpuBorderSnapAndBoundsValid = false;
            }
        }
    }

    // Issue #867 expands adaptiveTerrainMaximumLeafPatches to 20,480 (8,192 queue nodes -> 28.07 MiB total VRAM).
    const bool livePassed = highDefinitionFrame.succeeded && liveHighDynamicRangeAudit.present &&
                            liveHighDynamicRangeAudit.isZeroNotANumberAndInfinity() && gpuBorderSnapAndBoundsValid &&
                            invalidGpuNormalCount == 0U && adaptiveTerrainMegabytes > 1.0 &&
                            adaptiveTerrainMegabytes < 30.0;
    passed &= livePassed;
    std::printf("[quantized-meshlet-vertices] live-gpu adaptiveTerrain=%.2fMB(<30MB) leaves=%u borderSnap=%d "
                "invalidNormals=%u hdrNaN=%llu hdrInf=%llu -> %s\n",
                adaptiveTerrainMegabytes, snapshot.activeLeafCount, gpuBorderSnapAndBoundsValid ? 1 : 0,
                invalidGpuNormalCount, static_cast<unsigned long long>(liveHighDynamicRangeAudit.notANumberPixelCount),
                static_cast<unsigned long long>(liveHighDynamicRangeAudit.infinityPixelCount),
                livePassed ? "PASS" : "FAIL");

    offscreenTarget.release();
    renderer.release();
    skyTextures.release();
    scene.releaseRenderResources();
    return passed;
}

} // namespace derivean::application::test
