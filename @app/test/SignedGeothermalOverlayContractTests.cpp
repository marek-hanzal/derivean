#include "SignedGeothermalOverlayContractTests.hpp"

#include "device/service/GraphicsDevice.hpp"
#include "gpu/type/GpuPlanetCellState.hpp"
#include "gpu/type/GpuPlanetMantleLayerState.hpp"
#include "simulation/service/GpuSimulationEngine.hpp"
#include "ui/service/DiagnosticHud.hpp"
#include "world/type/SimulationWorldState.hpp"

#include <RmlUi/Core/Context.h>
#include <RmlUi/Core/Core.h>
#include <RmlUi/Core/ElementDocument.h>
#include <array>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <memory>

namespace derivean::application::test {

bool verifySignedGeothermalOverlay(
    const render::device::GraphicsDevice& graphicsDevice,
    const render::simulation::GpuSimulationEngine& simulationEngine,
    engine::world::SimulationWorldState& worldState,
    std::uint32_t imageWidth,
    std::uint32_t imageHeight,
    const std::function<bool(std::vector<std::uint8_t>&)>& capture
) {
    std::vector<engine::gpu::GpuPlanetCellState> planetCells;
    std::vector<engine::gpu::GpuPlanetMantleLayerState> mantleCells;
    if (!simulationEngine.downloadActivePlanetAndMantleStates(planetCells, mantleCells) || planetCells.empty()) {
        return false;
    }

    const auto device = graphicsDevice.deviceHandle();
    const auto byteCount = static_cast<std::uint32_t>(planetCells.size() * sizeof(planetCells.front()));
    const SDL_GPUTransferBufferCreateInfo uploadInformation{SDL_GPU_TRANSFERBUFFERUSAGE_UPLOAD, byteCount, 0U};
    const auto releaseTransferBuffer = [device](SDL_GPUTransferBuffer* buffer) { SDL_ReleaseGPUTransferBuffer(device, buffer); };
    const std::unique_ptr<SDL_GPUTransferBuffer, decltype(releaseTransferBuffer)> uploadBuffer(
        SDL_CreateGPUTransferBuffer(device, &uploadInformation), releaseTransferBuffer
    );
    if (!uploadBuffer || simulationEngine.activePlanetCellStateBuffer() == nullptr) {
        return false;
    }

    const auto uploadUniformFlux = [&](float basalHeatFluxWattsPerSquareMeter) {
        // Inject a controlled field into the production buffer without advancing the simulation.
        for (auto& cell : planetCells) {
            cell.basalGeothermalFluxWattsPerSquareMeter = basalHeatFluxWattsPerSquareMeter;
        }
        auto* mapped = SDL_MapGPUTransferBuffer(device, uploadBuffer.get(), true);
        if (mapped == nullptr) {
            return false;
        }
        std::memcpy(mapped, planetCells.data(), byteCount);
        SDL_UnmapGPUTransferBuffer(device, uploadBuffer.get());

        auto* commandBuffer = SDL_AcquireGPUCommandBuffer(device);
        if (commandBuffer == nullptr) {
            return false;
        }
        auto* copyPass = SDL_BeginGPUCopyPass(commandBuffer);
        if (copyPass == nullptr) {
            SDL_CancelGPUCommandBuffer(commandBuffer);
            return false;
        }
        const SDL_GPUTransferBufferLocation source{uploadBuffer.get(), 0U};
        const SDL_GPUBufferRegion destination{simulationEngine.activePlanetCellStateBuffer(), 0U, byteCount};
        SDL_UploadToGPUBuffer(copyPass, &source, &destination, false);
        SDL_EndGPUCopyPass(copyPass);
        // Capture runs on the same device queue after the upload, then waits for its own fence.
        return SDL_SubmitGPUCommandBuffer(commandBuffer);
    };

    const bool usesBlueGreenRedAlpha = graphicsDevice.swapchainFormat() == SDL_GPU_TEXTUREFORMAT_B8G8R8A8_UNORM ||
        graphicsDevice.swapchainFormat() == SDL_GPU_TEXTUREFORMAT_B8G8R8A8_UNORM_SRGB;
    worldState.cameraState = {};
    constexpr std::array fluxesWattsPerSquareMeter{-12.0f, 0.0f, 0.005f, 100.0f};
    std::vector<std::uint8_t> image(static_cast<std::size_t>(imageWidth) * imageHeight * 4U);
    bool passed = true;
    for (bool flatMap : {false, true}) {
        worldState.cameraState.orbitalFlatMapEnabled = flatMap;
        std::array<double, fluxesWattsPerSquareMeter.size()> warmChroma{};
        for (std::size_t field = 0; field < fluxesWattsPerSquareMeter.size(); ++field) {
            if (!uploadUniformFlux(fluxesWattsPerSquareMeter[field]) || !capture(image)) {
                return false;
            }
            // Interior sample clear of the globe limb and the center of the player glyph.
            const std::uint32_t firstColumn = imageWidth * 11U / 20U;
            const std::uint32_t firstRow = imageHeight * 11U / 20U;
            constexpr std::uint32_t edgeLength = 12U;
            for (std::uint32_t row = firstRow; row < firstRow + edgeLength; ++row) {
                for (std::uint32_t column = firstColumn; column < firstColumn + edgeLength; ++column) {
                    const std::size_t pixel = (static_cast<std::size_t>(row) * imageWidth + column) * 4U;
                    warmChroma[field] += static_cast<double>(image[pixel + (usesBlueGreenRedAlpha ? 2U : 0U)]) -
                        static_cast<double>(image[pixel + (usesBlueGreenRedAlpha ? 0U : 2U)]);
                }
            }
            warmChroma[field] /= edgeLength * edgeLength;
        }
        // Changes greater than two display codes distinguish each field above pixel quantization.
        const bool projectionPassed = warmChroma[0] < -20.0 && std::abs(warmChroma[1]) < 20.0 &&
            warmChroma[0] + 2.0 < warmChroma[1] &&
            warmChroma[1] + 2.0 < warmChroma[2] && warmChroma[2] + 2.0 < warmChroma[3];
        std::printf(
            "[test-gpu] #277 %s signed geothermal R-B: -12=%.2f 0=%.2f +0.005=%.2f +100=%.2f (%s)\n",
            flatMap ? "flat map" : "globe", warmChroma[0], warmChroma[1], warmChroma[2], warmChroma[3],
            projectionPassed ? "PASS" : "FAIL"
        );
        passed &= projectionPassed;
    }
    ui::DiagnosticHud diagnosticHud;
    if (!diagnosticHud.initialize(graphicsDevice, imageWidth, imageHeight, 1.0f)) {
        return false;
    }
    engine::world::FrameDiagnosticReport report{};
    report.activeViewMode = engine::camera::ViewMode::OrbitalGlobe;
    report.activeOrbitalDiagnosticOverlayMode = engine::camera::OrbitalDiagnosticOverlayMode::GeothermalFlux;
    report.planetDiagnostics.meanBasalGeothermalFluxWattsPerSquareMeter = -1.36;
    report.planetDiagnostics.maximumBasalGeothermalFluxWattsPerSquareMeter = 100.0;
    diagnosticHud.updateTelemetry(report);
    auto* context = Rml::GetContext("derivean-diagnostics-overlay");
    auto* document = context != nullptr && context->GetNumDocuments() > 0 ? context->GetDocument(0) : nullptr;
    const auto* legend = document == nullptr ? nullptr : document->GetElementById("overlay-legend-range");
    const auto legendText = legend == nullptr ? Rml::String{} : legend->GetInnerRML();
    const auto* summary = document == nullptr ? nullptr : document->GetElementById("overlay-legend-label");
    const auto summaryText = summary == nullptr ? Rml::String{} : summary->GetInnerRML();
    const bool legendPassed = legendText.find("Blue down") != Rml::String::npos &&
        legendText.find("Light 0") != Rml::String::npos && legendText.find("Rust up") != Rml::String::npos &&
        legendText.find("±1e5 W/m²") != Rml::String::npos &&
        summaryText == "Avg -1.4e+00 max +1.0e+02";
    std::printf("[test-gpu] #277 geothermal legend '%s' (%s)\n", legendText.c_str(), legendPassed ? "PASS" : "FAIL");
    return passed && legendPassed;
}

} // namespace derivean::application::test
