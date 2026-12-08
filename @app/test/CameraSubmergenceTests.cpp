#include "gpu/type/GpuSurfaceCellState.hpp"
#include "CameraSubmergenceTests.hpp"

#include "device/service/GraphicsDevice.hpp"
#include "gpu/constant/GpuSurfaceDomainConstants.hpp"
#include "gpu/fn/BuildGpuMaterialTable.hpp"
#include "material/type/MaterialIdentifier.hpp"
#include "planet/type/PlanetConfiguration.hpp"
#include "gpu/fn/TransferGpuBuffer.hpp"
#include "surface/visibility/fn/RecordSurfaceQuadDrawFinalization.hpp"
#include "surface/color/type/CameraSubmergenceState.hpp"
#include "surface/visibility/type/SurfaceCullUniforms.hpp"
#include "surface/visibility/type/SurfaceQuadDrawCommand.hpp"

#include <SDL3/SDL_gpu.h>
#include <array>
#include <glm/geometric.hpp>
#include <glm/vec2.hpp>
#include <glm/vec3.hpp>
#include <cmath>
#include <cstdio>
#include <memory>
#include <vector>

namespace derivean::application::test {
namespace {

struct CameraSubmergenceCase {
    const char* description;
    glm::vec3 cameraPositionMeters;
    float expectedSubmergenceMeters;
    bool cullOwningColumn = false;
    glm::vec2 expectedSurfaceSlope{0.0f};
};

} // namespace

bool verifyCameraSubmergenceOnRenderedTerrain(const render::device::GraphicsDevice& graphicsDevice) {
    using engine::gpu::GpuSurfaceCellState;
    using render::simulation::downloadBufferBlocking;
    using render::simulation::uploadBufferBlocking;
    using render::world::CameraSubmergenceState;
    using render::world::SurfaceCullUniforms;
    using render::world::SurfaceQuadDrawCommand;
    using simulation::material::MaterialIdentifier;
    using simulation::material::computeGpuMaterialTableIndex;
    constexpr auto dimension = engine::gpu::gpuSurfaceDomainDimension;
    constexpr auto cellsPerDomain = dimension * dimension;
    constexpr auto domainCount = engine::gpu::gpuSurfaceDomainCount;
    constexpr std::uint32_t surfaceBytes = domainCount * cellsPerDomain * sizeof(GpuSurfaceCellState);
    const simulation::planet::PlanetConfiguration planetConfiguration{};
    const auto materials = engine::gpu::buildGpuMaterialParametersTable(planetConfiguration);
    auto* device = graphicsDevice.deviceHandle();
    auto* pipeline = graphicsDevice.acquireCachedComputePipeline(render::world::surfaceQuadEmissionPipelineSpecification);
    const auto releaseBuffer = [device](SDL_GPUBuffer* buffer) { SDL_ReleaseGPUBuffer(device, buffer); };
    const auto createBuffer = [&](SDL_GPUBufferUsageFlags usage, std::uint32_t byteCount) {
        const SDL_GPUBufferCreateInfo info{usage, byteCount, 0U};
        return std::unique_ptr<SDL_GPUBuffer, decltype(releaseBuffer)>{SDL_CreateGPUBuffer(device, &info), releaseBuffer};
    };
    const auto releaseTransfer = [device](SDL_GPUTransferBuffer* transfer) { SDL_ReleaseGPUTransferBuffer(device, transfer); };
    const auto createTransfer = [&](SDL_GPUTransferBufferUsage usage, std::uint32_t byteCount) {
        const SDL_GPUTransferBufferCreateInfo info{usage, byteCount, 0U};
        return std::unique_ptr<SDL_GPUTransferBuffer, decltype(releaseTransfer)>{
            SDL_CreateGPUTransferBuffer(device, &info), releaseTransfer
        };
    };
    auto surface = createBuffer(SDL_GPU_BUFFERUSAGE_COMPUTE_STORAGE_READ, surfaceBytes);
    auto unused = createBuffer(SDL_GPU_BUFFERUSAGE_COMPUTE_STORAGE_READ, 128U);
    auto quads = createBuffer(SDL_GPU_BUFFERUSAGE_COMPUTE_STORAGE_WRITE, 128U * 64U);
    auto indirect = createBuffer(SDL_GPU_BUFFERUSAGE_COMPUTE_STORAGE_WRITE, sizeof(SurfaceQuadDrawCommand));
    auto submergence = createBuffer(SDL_GPU_BUFFERUSAGE_COMPUTE_STORAGE_WRITE, sizeof(CameraSubmergenceState));
    const std::unique_ptr<SDL_GPUBuffer, decltype(releaseBuffer)> materialTable{
        graphicsDevice.createInitializedStorageBuffer(
            SDL_GPU_BUFFERUSAGE_COMPUTE_STORAGE_READ, materials.data(),
            static_cast<std::uint32_t>(materials.size() * sizeof(materials.front()))
        ), releaseBuffer
    };
    auto upload = createTransfer(SDL_GPU_TRANSFERBUFFERUSAGE_UPLOAD, surfaceBytes);
    auto download = createTransfer(SDL_GPU_TRANSFERBUFFERUSAGE_DOWNLOAD, sizeof(CameraSubmergenceState));
    if (pipeline == nullptr || !surface || !unused || !quads || !indirect || !submergence || !materialTable ||
        !upload || !download) {
        return false;
    }

    std::vector<GpuSurfaceCellState> states(domainCount * cellsPerDomain);
    const auto writeColumn = [&](std::uint32_t domain, int east, int north, MaterialIdentifier material, float elevation,
                                 bool hasFluidDepth = true) {
        auto& cell = states[domain * cellsPerDomain + north * dimension + east];
        const float localReference = engine::gpu::gpuSurfaceDomainReferenceDepthMeters[domain];
        cell.fluidDepthMeters = hasFluidDepth ? localReference : 0.0f;
        cell.bedrockElevationMeters = elevation + (hasFluidDepth ? 0.0f : localReference);
        cell.thermalColumnDepthMeters = static_cast<float>(planetConfiguration.referenceFluidDepthMeters);
        cell.temperatureKelvin = 293.15f;
        cell.solidFraction = material == MaterialIdentifier::Granite ? 1.0f : 0.0f;
        cell.gpuMaterialIndex = static_cast<float>(computeGpuMaterialTableIndex(material));
    };

    for (std::uint32_t domain = 0U; domain < domainCount; ++domain) {
        for (int north = 0; north < static_cast<int>(dimension); ++north) {
            for (int east = 0; east < static_cast<int>(dimension); ++east) {
                writeColumn(domain, east, north, MaterialIdentifier::Granite, 0.0f);
            }
        }
    }
    writeColumn(0U, 256, 256, MaterialIdentifier::Granite, 0.006f);
    writeColumn(1U, 356, 256, MaterialIdentifier::Granite, 1.8f);
    writeColumn(1U, 352, 256, MaterialIdentifier::Sand, 1.8f);
    writeColumn(1U, 364, 256, MaterialIdentifier::Air, 1.8f);
    for (int north = 255; north <= 257; ++north) {
        for (int east = 221; east <= 223; ++east) {
            writeColumn(0U, east, north, MaterialIdentifier::Water, 0.5f);
        }
        // The rock bank and water are separated by a discontinuous edge.
        writeColumn(0U, 224, north, MaterialIdentifier::Granite, 3.0f);
        for (int east = 190; east <= 192; ++east) {
            writeColumn(0U, east, north, MaterialIdentifier::Water, 0.5f, false);
        }
        for (int east = 375; east <= 377; ++east) {
            writeColumn(1U, east, north, MaterialIdentifier::Water, 0.0f);
        }
        for (int east = 286; east <= 288; ++east) {
            writeColumn(1U, east, north, MaterialIdentifier::Water, 1.0f);
        }
    }
    writeColumn(1U, 376, 256, MaterialIdentifier::Water, 1.8f);
    // This corner raises only the northeast height of the D1 top. Clipping to the shifted D0 rim
    // moves the top's diagonal, so a saddle sample distinguishes the emitted piece from its parent.
    writeColumn(1U, 288, 257, MaterialIdentifier::Water, 2.0f);
    if (!uploadBufferBlocking(device, surface.get(), upload.get(), states.data(), surfaceBytes)) {
        return false;
    }

    const auto sample = [&](const CameraSubmergenceCase& fixture, CameraSubmergenceState& result) {
        const SurfaceQuadDrawCommand resetCommand{};
        const CameraSubmergenceState dry{};
        if (!uploadBufferBlocking(device, indirect.get(), upload.get(), &resetCommand, sizeof(resetCommand)) ||
            !uploadBufferBlocking(device, submergence.get(), upload.get(), &dry, sizeof(dry))) {
            return false;
        }
        auto* commands = SDL_AcquireGPUCommandBuffer(device);
        if (commands == nullptr) {
            return false;
        }
        const SDL_GPUStorageBufferReadWriteBinding outputs[] = {
            {quads.get(), false}, {indirect.get(), false}, {submergence.get(), false},
        };
        auto* pass = SDL_BeginGPUComputePass(commands, nullptr, 0U, outputs, 3U);
        if (pass == nullptr) {
            SDL_CancelGPUCommandBuffer(commands);
            return false;
        }
        SDL_BindGPUComputePipeline(pass, pipeline);
        SDL_GPUBuffer* inputs[] = {surface.get(), unused.get(), unused.get(), materialTable.get()};
        SDL_BindGPUComputeStorageBuffers(pass, 0U, inputs,
            render::world::surfaceQuadEmissionPipelineSpecification.readOnlyStorageBufferCount);

        SurfaceCullUniforms uniforms{};
        uniforms.domainRemainderEastMeters.x = 0.0625f;
        uniforms.maximumQuadCapacity = 128U;
        uniforms.cameraPositionAndPlanetRadius = glm::vec4{
            fixture.cameraPositionMeters, static_cast<float>(planetConfiguration.planetRadiusMeters),
        };
        const auto graniteSlot = computeGpuMaterialTableIndex(MaterialIdentifier::Granite);
        uniforms.rigidSurfaceMaterialSlots[graniteSlot / 32U] = 1U << (graniteSlot % 32U);
        const float east = fixture.cameraPositionMeters.x;
        const float south = fixture.cameraPositionMeters.z;
        const float westCull = fixture.cullOwningColumn ? east + 1.1f : east - 0.02f;
        // The optional vertical plane excludes even the camera column from Stage 1 geometry culling.
        uniforms.frustumPlanes = {{
            {1.0f, 0.0f, 0.0f, -westCull}, {-1.0f, 0.0f, 0.0f, east + 2.0f},
            {0.0f, 0.0f, 1.0f, 0.02f - south}, {0.0f, 0.0f, -1.0f, 0.02f + south}, {}, {},
        }};
        SDL_PushGPUComputeUniformData(commands, 0U, &uniforms, sizeof(uniforms));
        SDL_DispatchGPUCompute(pass, dimension / 8U, dimension / 8U, domainCount);
        SDL_EndGPUComputePass(pass);
        return SDL_SubmitGPUCommandBuffer(commands) &&
            downloadBufferBlocking(device, submergence.get(), download.get(), &result, sizeof(result));
    };

    const std::array fixtures{
        CameraSubmergenceCase{"D0 dry block above rendered step", {0.0f, 0.004f, -0.0625f}, 0.0f},
        CameraSubmergenceCase{"D1 dry granite above rendered quad", {100.5f, 0.8f, -0.5f}, 0.0f},
        CameraSubmergenceCase{"granular material cannot immerse", {96.5f, 0.2f, -0.5f}, 0.0f},
        CameraSubmergenceCase{"gas cannot immerse even with positive depth", {108.5f, 0.2f, -0.5f}, 0.0f},
        CameraSubmergenceCase{"dry water slot and D0 depth floor", {-8.0625f, 0.5005f, -0.0625f}, 0.0f},
        CameraSubmergenceCase{"D0 shore above water", {-4.125f, 0.51f, -0.0625f}, 0.0f},
        CameraSubmergenceCase{"D0 shore below water", {-4.125f, 0.49f, -0.0625f}, 0.01f},
        CameraSubmergenceCase{"D0 solid bank below its top", {-4.0f, 0.49f, -0.0625f}, 0.0f},
        CameraSubmergenceCase{"D1 water above reconstructed quad", {120.5f, 0.8f, -0.5f}, 0.0f},
        CameraSubmergenceCase{"D1 water below reconstructed quad", {120.5f, 0.2f, -0.5f}, 0.249f},
        CameraSubmergenceCase{"D1 water below quad outside frustum", {120.5f, 0.2f, -0.5f}, 0.249f, true},
        CameraSubmergenceCase{"fine side of shifted collar", {31.90625f, 1.08f, -0.75f}, 0.0f},
        CameraSubmergenceCase{"clipped collar above water", {31.96875f, 1.185f, -0.75f}, 0.0f},
        CameraSubmergenceCase{"clipped collar below water", {31.96875f, 1.08f, -0.75f}, 0.1035f, false, {0.25f, 0.234375f}},
        CameraSubmergenceCase{"coarse side at exact clipped collar", {31.9375f, 1.08f, -0.75f}, 0.0957f, false, {0.25f, 0.234375f}},
    };
    bool passed = true;
    for (const auto& fixture : fixtures) {
        CameraSubmergenceState result{};
        if (!sample(fixture, result)) {
            return false;
        }
        const bool submerged = fixture.expectedSubmergenceMeters > 0.0f;
        const auto waterSlot = static_cast<float>(computeGpuMaterialTableIndex(MaterialIdentifier::Water));
        const glm::vec3 expectedNormal = glm::normalize(glm::vec3{
            -fixture.expectedSurfaceSlope.x, 1.0f, fixture.expectedSurfaceSlope.y
        });
        const float normalError = glm::length(glm::vec3{result.outwardSurfaceNormal} - expectedNormal);
        const bool valid = submerged
            ? std::abs(result.depthMaterialAndTemperature.x - fixture.expectedSubmergenceMeters) <= 0.001f &&
                result.depthMaterialAndTemperature.y == waterSlot && std::abs(result.depthMaterialAndTemperature.z - 293.15f) < 0.01f && normalError < 0.001f
            : result.depthMaterialAndTemperature.x == 0.0f;
        std::printf("[test-gpu] #290 %s: %.6f m expected %.6f m, normal error %.6f (%s)\n",
            fixture.description, result.depthMaterialAndTemperature.x, fixture.expectedSubmergenceMeters, normalError, valid ? "PASS" : "FAIL");
        passed &= valid;
    }
    return passed;
}

} // namespace derivean::application::test
