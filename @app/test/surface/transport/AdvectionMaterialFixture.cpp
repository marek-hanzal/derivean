#include "surface/transport/AdvectionMaterialFixture.hpp"

#include "device/service/GraphicsDevice.hpp"
#include "gpu/fn/BuildGpuInitialBuffers.hpp"
#include "material/fn/PhaseEquilibrium.hpp"
#include "planet/type/PlanetConfiguration.hpp"
#include "simulation/fn/GpuTransferOperations.hpp"
#include "simulation/service/GpuSimulationEngine.hpp"

#include <SDL3/SDL_gpu.h>

namespace derivean::application::test::surface::transport {

bool uploadAdvectionTestMaterialTable(
    const render::device::GraphicsDevice& graphicsDevice,
    const simulation::planet::PlanetConfiguration& configuration,
    const render::simulation::GpuSimulationEngine& simulationEngine,
    std::initializer_list<simulation::material::MaterialIdentifier> inviscidMaterials
) {
    auto materialTable = engine::gpu::buildGpuMaterialParametersTable(configuration);
    for (const auto identifier : inviscidMaterials) {
        const auto thermodynamicMaterial = simulation::material::resolveThermodynamicMaterialIdentifier(identifier);
        auto& material = materialTable[simulation::material::computeGpuMaterialTableIndex(thermodynamicMaterial)];
        // The inverse density here scales dynamic viscosity in the local resistance update.
        // Keep the density, heat capacity, and phase map of the advected column.
        material.inverseReferenceDensity = 0.0f;
        material.basalDragCoefficient = 0.0f;
    }
    const auto byteCount = static_cast<std::uint32_t>(materialTable.size() * sizeof(materialTable.front()));
    const SDL_GPUTransferBufferCreateInfo uploadDescription{SDL_GPU_TRANSFERBUFFERUSAGE_UPLOAD, byteCount, 0U};
    SDL_GPUDevice* gpuDevice = graphicsDevice.deviceHandle();
    SDL_GPUTransferBuffer* uploadBuffer = SDL_CreateGPUTransferBuffer(gpuDevice, &uploadDescription);
    if (uploadBuffer == nullptr) {
        return false;
    }
    const bool uploaded = render::simulation::uploadBufferBlocking(
        gpuDevice, simulationEngine.materialTableBuffer(), uploadBuffer, materialTable.data(), byteCount
    );
    SDL_ReleaseGPUTransferBuffer(gpuDevice, uploadBuffer);
    return uploaded;
}

} // namespace derivean::application::test::surface::transport
