#include "GpuContractTests.hpp"
#include "OffscreenGpuReadbackTarget.hpp"
#include "SurfaceLightingFixtures.hpp"
#include "ThreeBandLiveOverlayAndSolarChecks.hpp"
#include "ThreeBandShellReliefAuditChecks.hpp"
#include "ThreeBandStratigraphyParityChecks.hpp"
#include "ThreeBandTerrainTestFixtures.hpp"

#include "planet-surface/service/PlanetSurfaceRenderer.hpp"
#include "space-sky/service/SpaceSkyTextures.hpp"
#include "surface-chunk-stream/fn/UpdateSurfaceChunkStream.hpp"
#include "surface-relief/fn/SphericalTangentFrame.hpp"

#include <SDL3/SDL_gpu.h>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <glm/geometric.hpp>
#include <numbers>

namespace derivean::application::test {
namespace {

[[nodiscard]] bool setsAreDisjoint(const render::world::CoveredThreeBandStaticChunkSet& first,
                                   const render::world::CoveredThreeBandStaticChunkSet& second) noexcept {
    for (const auto& key : first) {
        if (second.contains(key)) {
            return false;
        }
    }
    return true;
}

} // namespace

bool verifyThreeBandTerrainGpu(render::device::GraphicsDevice& graphicsDevice) {
    using namespace engine::surfaceExplorer;
    using namespace render::world;

    SurfaceExplorer explorer{};
    explorer.up = glm::normalize(glm::dvec3{0.60, 0.48, 0.64});
    glm::dvec3 eastAxis{};
    glm::dvec3 northAxis{};
    engine::surfaceExplorer::detail::computeSphericalEastNorthAxes(explorer.up, eastAxis, northAxis);
    explorer.east = eastAxis;
    explorer.south = -northAxis;
    explorer.flying = true;
    explorer.altitudeMeters = 85.0;
    explorer.yawRadians = 0.5 * std::numbers::pi;
    explorer.pitchRadians = -0.04;

    const SurfaceRelief relief = buildThreeBandSyntheticRelief(explorer);
    SurfaceChunkStream stream{};
    updateSurfaceChunkStream(stream, explorer.chartMeters, explorer.altitudeMeters);

    SpaceSkyTextures skyTextures{};
    PlanetSurfaceRenderer surfaceRenderer{};
    OffscreenGpuReadbackTarget readbackTarget{};
    constexpr std::uint32_t widthPixels = 640U;
    constexpr std::uint32_t heightPixels = 360U;
    if (!skyTextures.initialize(graphicsDevice) || !surfaceRenderer.initialize(graphicsDevice) ||
        !readbackTarget.initialize(graphicsDevice, widthPixels, heightPixels, true)) {
        std::fprintf(stderr, "[three-band-gpu] failed initializing renderer or offscreen targets\n");
        return false;
    }

    const SpaceSkyLayout skyLayout =
        makeDirectionalSunSkyLayout(glm::normalize(explorer.up * 0.58 + explorer.east * 0.54 - explorer.south * 0.61));
    PlanetSurfaceDrawOptions options{};
    options.allowProgressiveChunkStreaming = false;
    options.exposureAdaptationDeltaSeconds = 0.0f;
    options.depthTargetWidthPixels = widthPixels;
    options.depthTargetHeightPixels = heightPixels;

    const auto drawAndSubmitFrame = [&](double& gpuMillisecondsOut, bool downloadFrame) -> bool {
        auto* commands = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
        if (commands == nullptr) {
            return false;
        }
        const float aspectRatio = static_cast<float>(widthPixels) / static_cast<float>(heightPixels);
        const bool drawn = surfaceRenderer.draw(commands, readbackTarget.colorTexture(), readbackTarget.depthTexture(),
                                                skyTextures, explorer, stream, threeBandTestPlanetRadiusMeters,
                                                aspectRatio, skyLayout, &relief, options);
        if (!drawn || (downloadFrame && !readbackTarget.recordDownload(commands))) {
            SDL_CancelGPUCommandBuffer(commands);
            surfaceRenderer.finishSubmission(false);
            return false;
        }
        bool submitted = false;
        const bool completed = readbackTarget.submitAndWait(commands, &gpuMillisecondsOut, &submitted);
        surfaceRenderer.finishSubmission(submitted);
        return completed;
    };

    double coldGpuMilliseconds = 0.0;
    double steadyGpuMilliseconds = 0.0;
    if (!drawAndSubmitFrame(coldGpuMilliseconds, false) || !drawAndSubmitFrame(steadyGpuMilliseconds, true)) {
        std::fprintf(stderr, "[three-band-gpu] failed submitting cold or steady frame\n");
        return false;
    }

    const std::size_t bandABricks = surfaceRenderer.volumetricVisibleBrickCount();
    const std::size_t bandATriangles = surfaceRenderer.volumetricUploadedTriangleCount();
    const std::size_t bandBMeshlets = surfaceRenderer.breaklineMeshletRenderer().visibleMeshletCount();
    const std::size_t bandBTriangles = surfaceRenderer.breaklineMeshletRenderer().uploadedTriangleCount();
    const std::size_t bandBShellBlocks = surfaceRenderer.breaklineMeshletRenderer().activeShellBlockCount();
    const std::size_t bandCTriangles = surfaceRenderer.horizonEnvelopeRenderer().triangleCount();
    const double bandCMaximumElevation = surfaceRenderer.horizonEnvelopeRenderer().maximumRingElevationMeters();
    const std::size_t steadyUploadedBytes = surfaceRenderer.lastUploadedGeometryBytes();
    const std::size_t totalGpuBytes = surfaceRenderer.volumetricTerrainRenderer().allocatedGpuBytes() +
                                      surfaceRenderer.breaklineMeshletRenderer().allocatedGpuBytes() +
                                      surfaceRenderer.horizonEnvelopeRenderer().allocatedGpuBytes();

    const bool bandsDisjoint = setsAreDisjoint(surfaceRenderer.volumetricTerrainRenderer().coveredStaticChunkKeys(),
                                               surfaceRenderer.breaklineMeshletRenderer().coveredStaticChunkKeys()) &&
                               setsAreDisjoint(surfaceRenderer.volumetricTerrainRenderer().coveredStaticChunkKeys(),
                                               surfaceRenderer.horizonEnvelopeRenderer().coveredStaticChunkKeys()) &&
                               setsAreDisjoint(surfaceRenderer.breaklineMeshletRenderer().coveredStaticChunkKeys(),
                                               surfaceRenderer.horizonEnvelopeRenderer().coveredStaticChunkKeys());

    const std::uint8_t* pixels = readbackTarget.mapPixels();
    if (pixels == nullptr) {
        return false;
    }
    const auto measureBandMeanLuminance = [&](std::uint32_t startRow, std::uint32_t endRow) noexcept {
        double sum = 0.0;
        std::size_t count = 0U;
        for (std::uint32_t row = startRow; row < endRow; ++row) {
            for (std::uint32_t column = 64U; column < widthPixels - 64U; ++column) {
                const auto rgb = readbackTarget.readRgb(pixels, column, row);
                sum += 0.2126 * static_cast<double>(rgb[0]) + 0.7152 * static_cast<double>(rgb[1]) +
                       0.0722 * static_cast<double>(rgb[2]);
                ++count;
            }
        }
        return count > 0U ? (sum / static_cast<double>(count)) : 0.0;
    };
    const double skyLuminance = measureBandMeanLuminance(8U, 48U);
    const double horizonBandLuminance = measureBandMeanLuminance(130U, 195U);
    const double midBandLuminance = measureBandMeanLuminance(205U, 270U);
    const double nearBandLuminance = measureBandMeanLuminance(280U, 345U);
    readbackTarget.unmapPixels();

    const bool pass3StratigraphyOk =
        verifyAuthoritativeBandBStratigraphyAndSkirts(explorer, relief, threeBandTestPlanetRadiusMeters);
    const bool pass3LiveAndSolarOk =
        verifyLiveOverlaysAndDynamicBandCRefresh(graphicsDevice, explorer, relief, threeBandTestPlanetRadiusMeters);
    const bool auditRegressionsOk =
        verifyThreeBandAuditRegressions(graphicsDevice, explorer, relief, threeBandTestPlanetRadiusMeters);
    const bool passed = bandABricks > 0U && bandATriangles > 0U && bandBMeshlets > 0U && bandBTriangles > 0U &&
                        bandBShellBlocks > 0U && bandCTriangles > 0U && bandCMaximumElevation > 2'500.0 &&
                        bandsDisjoint && steadyUploadedBytes == 0U && nearBandLuminance > 8.0 &&
                        midBandLuminance > 8.0 && horizonBandLuminance > 8.0 &&
                        std::abs(nearBandLuminance - skyLuminance) > 2.0 && pass3StratigraphyOk &&
                        pass3LiveAndSolarOk && auditRegressionsOk;

    std::printf("[three-band-gpu] bandA=(bricks=%zu,tris=%zu) bandB=(meshlets=%zu,tris=%zu,shells=%zu) "
                "bandC=(tris=%zu,maxElev=%.0fm) disjoint=%d steadyUpload=%zuB gpuVram=%.2fMB "
                "cold=%.2fms steady=%.2fms lum=(sky=%.1f,far=%.1f,mid=%.1f,near=%.1f) pass=%d\n",
                bandABricks, bandATriangles, bandBMeshlets, bandBTriangles, bandBShellBlocks, bandCTriangles,
                bandCMaximumElevation, bandsDisjoint ? 1 : 0, steadyUploadedBytes,
                static_cast<double>(totalGpuBytes) / (1024.0 * 1024.0), coldGpuMilliseconds, steadyGpuMilliseconds,
                skyLuminance, horizonBandLuminance, midBandLuminance, nearBandLuminance, passed ? 1 : 0);
    return passed;
}

} // namespace derivean::application::test
