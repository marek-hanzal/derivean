#include "GpuContractTests.hpp"

#include "device/service/GraphicsDevice.hpp"
#include "gpu/constant/GpuSurfaceDomainConstants.hpp"
#include "gpu/fn/GpuResourceFactory.hpp"
#include "gpu/fn/ReleaseGpuSimulationResources.hpp"
#include "gpu/type/GpuSurfaceCellState.hpp"
#include "material/fn/MaterialCatalog.hpp"
#include "surface/fixture/SurfaceCellIndex.hpp"
#include "surface/fn/TransferSurfaceBuffers.hpp"
#include "surface/ledger/fn/ReadSurfaceDomainLedger.hpp"
#include "surface/modification/fn/SurfaceModificationDispatch.hpp"
#include "world/lifecycle/fn/SimulationWorldLifecycle.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <limits>
#include <vector>

namespace derivean::application::test {
namespace {

namespace renderer = render::simulation;

struct ScopedSimulationResources {
    renderer::GpuSimulationResources state{};
    ~ScopedSimulationResources() {
        renderer::releaseGpuSimulationResources(state);
    }
};

bool submitLedgerPass(SDL_GPUDevice* device, const auto& recordPass) {
    auto* commandBuffer = SDL_AcquireGPUCommandBuffer(device);
    if (commandBuffer == nullptr) {
        return false;
    }
    if (!recordPass(commandBuffer)) {
        SDL_CancelGPUCommandBuffer(commandBuffer);
        return false;
    }
    auto* fence = SDL_SubmitGPUCommandBufferAndAcquireFence(commandBuffer);
    if (fence == nullptr) {
        return false;
    }
    const bool completed = SDL_WaitForGPUFences(device, true, &fence, 1U);
    SDL_ReleaseGPUFence(device, fence);
    return completed;
}

} // namespace

bool verifySurfaceEditAndCompositeLedgerPrecision(const render::device::GraphicsDevice& graphicsDevice) {
    using namespace engine;
    namespace material = simulation::material;
    const auto worldState = world::createInitialSimulationWorld(42ULL);
    ScopedSimulationResources resources;
    auto& gpuState = resources.state;
    if (!renderer::initializeGpuSimulationResources(graphicsDevice, worldState, gpuState)) {
        return false;
    }

    constexpr float waterDepthMeters = 4.0f;
    constexpr float waterTemperatureKelvin = 290.0f;
    auto waterConfiguration = worldState.planetConfiguration;
    waterConfiguration.primaryFluidMaterial = material::MaterialIdentifier::Water;
    const float waterMaterialIndex = static_cast<float>(
        material::computeGpuMaterialTableIndex(material::MaterialIdentifier::Water)
    );
    gpu::GpuSurfaceCellState waterColumn{};
    waterColumn.fluidDepthMeters = waterDepthMeters;
    waterColumn.temperatureKelvin = waterTemperatureKelvin;
    waterColumn.gpuMaterialIndex = waterMaterialIndex;
    waterColumn.thermodynamicMaterialIndex = waterMaterialIndex;
    waterColumn.thermalColumnDepthMeters = waterDepthMeters;

    // At the anchor this radius covers the four central D0 columns.
    constexpr double editRadiusMeters = 0.095;
    constexpr auto centerIndex = gpu::gpuSurfaceDomainHalfDimension;
    const std::array witnessIndices{
        flatSurfaceIndex(0U, centerIndex - 1U, centerIndex - 1U),
        flatSurfaceIndex(0U, centerIndex, centerIndex - 1U),
        flatSurfaceIndex(0U, centerIndex - 1U, centerIndex),
        flatSurfaceIndex(0U, centerIndex, centerIndex),
    };
    voxel::SurfaceLocalModification edit{};
    edit.centerUnitDirection = worldState.surfaceAnchor.anchorDirection;
    edit.radiusMeters = editRadiusMeters;
    edit.overrideTemperatureKelvin = waterTemperatureKelvin;
    const auto recordEdit = [&](SDL_GPUCommandBuffer* commandBuffer) {
        return renderer::dispatchApplySurfaceLocalModification(
            commandBuffer, gpuState, waterConfiguration, waterConfiguration.primaryFluidMaterial, worldState.surfaceAnchor, edit
        );
    };

    std::vector<gpu::GpuSurfaceCellState> before(gpu::gpuSurfaceTotalCellCount, waterColumn);
    std::vector<gpu::GpuSurfaceCellState> after;
    // Obtain the canonical wet column from the production edit on each backend.
    if (!renderer::uploadActiveSurfaceStatesBlocking(gpuState, before) ||
        !renderer::uploadSurfaceBoundaryLedgerBlocking(gpuState, {}) ||
        !submitLedgerPass(gpuState.gpuDevice, recordEdit) ||
        !renderer::downloadActiveSurfaceStates(gpuState, after)) {
        return false;
    }
    const auto canonicalColumn = after[witnessIndices.front()];
    const float leadingEnthalpy = canonicalColumn.depthTemperatureProduct;
    const float leadingSpacing = std::nextafter(leadingEnthalpy, std::numeric_limits<float>::infinity()) - leadingEnthalpy;
    if (!(leadingEnthalpy > 0.0f) || canonicalColumn.depthTemperatureProductLow != 0.0f ||
        canonicalColumn.fluidDepthMeters != waterDepthMeters) {
        std::fprintf(stderr, "[test-gpu] #354 could not seed a normalized wet column with zero residual\n");
        return false;
    }

    renderer::PersistentModifiedSurfaceSite site{};
    site.canonicalAnchor = worldState.surfaceAnchor;
    site.hasEvolvedSnapshot = true;
    site.evolvedSurfaceCellStates.assign(gpu::gpuSurfaceTotalCellCount, canonicalColumn);
    const auto recordComposite = [&](SDL_GPUCommandBuffer* commandBuffer) {
        constexpr std::uint32_t finestDomainMask = 1U;
        return renderer::dispatchCompositeSinglePersistentSite(
            commandBuffer, gpuState, site, worldState.surfaceAnchor, editRadiusMeters, finestDomainMask
        );
    };

    const auto verifyTransfer = [&](const char* description, const auto& recordPass, float initialResidual) {
        std::fill(before.begin(), before.end(), canonicalColumn);
        for (const auto cellIndex : witnessIndices) {
            before[cellIndex].depthTemperatureProductLow = initialResidual;
        }
        std::array<renderer::SurfaceDomainLedgerEntry, gpu::gpuSurfaceDomainCount> ledger{};
        if (!renderer::uploadActiveSurfaceStatesBlocking(gpuState, before) ||
            !renderer::uploadSurfaceBoundaryLedgerBlocking(gpuState, {}) ||
            !submitLedgerPass(gpuState.gpuDevice, recordPass) ||
            !renderer::downloadActiveSurfaceStates(gpuState, after) ||
            !renderer::downloadSurfaceBoundaryLedger(gpuState, ledger)) {
            return false;
        }

        constexpr double cellSpacingMeters = gpu::gpuSurfaceDomainSpacingMeters.front();
        constexpr double cellAreaSquareMeters = cellSpacingMeters * cellSpacingMeters;
        const auto finestEnd = after.begin() + gpu::gpuSurfaceCellsPerDomain;
        const bool restoredColumns = std::all_of(after.begin(), finestEnd, [&](const auto& column) {
            return column.fluidDepthMeters == canonicalColumn.fluidDepthMeters &&
                column.depthTemperatureProduct == canonicalColumn.depthTemperatureProduct &&
                column.depthTemperatureProductLow == canonicalColumn.depthTemperatureProductLow;
        });
        // The four equal residuals and D0 cell area are binary fractions, so their sum is exact.
        const double expectedEnthalpy = -static_cast<double>(initialResidual) * witnessIndices.size() * cellAreaSquareMeters;
        const double ledgerEnthalpy = renderer::readSurfaceBoundaryEnthalpyKelvinCubicMeters(ledger.front());
        const bool passed = restoredColumns && ledgerEnthalpy == expectedEnthalpy &&
            renderer::readSurfaceBoundaryVolumeCubicMeters(ledger.front()) == 0.0 &&
            ledger.front().accountingEventCount == 1.0f;
        std::printf(
            "[test-gpu] #354 %s: residual=%+.9e, leading spacing=%.9e, expected=%+.9e, ledger=%+.9e K m³, columns=%d (%s)\n",
            description, initialResidual, leadingSpacing, expectedEnthalpy, ledgerEnthalpy, restoredColumns,
            passed ? "PASS" : "FAIL"
        );
        return passed;
    };

    bool passed = true;
    for (const float sign : {-1.0f, 1.0f}) {
        const float initialResidual = sign * 0.25f * leadingSpacing;
        passed = verifyTransfer("local edit", recordEdit, initialResidual) && passed;
        passed = verifyTransfer("persistent-site composite", recordComposite, initialResidual) && passed;
    }
    return passed;
}

} // namespace derivean::application::test
