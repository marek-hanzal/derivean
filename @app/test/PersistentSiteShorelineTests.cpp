#include "GpuContractTests.hpp"
#include "device/service/GraphicsDevice.hpp"
#include "gpu/constant/GpuSurfaceDomainConstants.hpp"
#include "gpu/type/GpuSurfaceCellState.hpp"
#include "surface/ledger/fn/ReadSurfaceDomainLedger.hpp"
#include "surface/fixture/SurfaceCellIndex.hpp"
#include "surface/transport/SurfaceBudgetMeasurements.hpp"
#include "world/lifecycle/fn/SimulationWorldLifecycle.hpp"
#include "world/transition/fn/RequestSurfaceTransition.hpp"

#include "material/fn/PhaseEquilibrium.hpp"
#include "gpu/fn/GpuResourceFactory.hpp"
#include "gpu/fn/ReleaseGpuSimulationResources.hpp"
#include "surface/fn/TransferSurfaceBuffers.hpp"
#include "surface/modification/fn/SurfaceLocalModificationPersistence.hpp"

#include <SDL3/SDL_gpu.h>
#include <array>
#include <cmath>
#include <cstdio>
#include <vector>

namespace derivean::application::test {

bool verifyPersistentSiteShoreline(const render::device::GraphicsDevice& graphicsDevice) {
    using namespace engine;
    namespace material = derivean::simulation::material;
    namespace renderer = derivean::render::simulation;
    auto worldState = world::createInitialSimulationWorld(42ULL);
    world::switchActiveViewMode(worldState, camera::ViewMode::SurfaceVoxels);
    struct ScopedSimulationResources {
        renderer::GpuSimulationResources state{};
        ~ScopedSimulationResources() {
            renderer::releaseGpuSimulationResources(state);
        }
    } resources;
    if (!renderer::initializeGpuSimulationResources(graphicsDevice, worldState, resources.state)) {
        return false;
    }

    constexpr float dryTemperatureKelvin = 320.0f;
    constexpr float waterTemperatureKelvin = 290.0f;
    constexpr float thinFilmDepthMeters = 1.0f / 2048.0f;
    constexpr float wetDepthMeters = 0.01f;
    constexpr auto shoreColumn = gpu::gpuSurfaceDomainHalfDimension;
    constexpr auto domainDimension = gpu::gpuSurfaceDomainDimension;
    constexpr float cellSpacingMeters = gpu::gpuSurfaceDomainSpacingMeters[0];
    const double waterSpecificEnthalpy = material::computeSpecificEnthalpyEquivalentKelvin(
        waterTemperatureKelvin, material::MaterialIdentifier::Water
    );
    const float basaltSlot = static_cast<float>(material::computeGpuMaterialTableIndex(material::MaterialIdentifier::Basalt));
    const float waterSlot = static_cast<float>(material::computeGpuMaterialTableIndex(material::MaterialIdentifier::Water));
    gpu::GpuSurfaceCellState dryCell{};
    dryCell.fluidDepthMeters = 0.0f;
    dryCell.depthTemperatureProduct = 0.0f;
    dryCell.temperatureKelvin = dryTemperatureKelvin;
    dryCell.solidFraction = 1.0f;
    dryCell.gpuMaterialIndex = basaltSlot;
    dryCell.thermalColumnDepthMeters = 8.0f;
    const std::vector<gpu::GpuSurfaceCellState> initialStates(gpu::gpuSurfaceTotalCellCount, dryCell);
    renderer::SurfaceRegionPersistenceState persistence{};
    auto& site = persistence.persistentModifiedSites.emplace_back();
    site.canonicalAnchor = worldState.surfaceAnchor;
    site.influenceRadiusMeters = 1.0;
    auto& edit = site.modifications.emplace_back();
    edit.centerUnitDirection = worldState.surfaceAnchor.anchorDirection;
    edit.radiusMeters = 1.0;
    edit.bedrockElevationDeltaMeters = 2.0f;
    site.hasEvolvedSnapshot = true;
    site.evolvedModificationCount = 1U;
    site.evolvedSurfaceCellStates = initialStates;
    for (std::uint32_t north = 0; north < domainDimension; ++north) {
        for (std::uint32_t east = 0; east < domainDimension; ++east) {
            auto& cell = site.evolvedSurfaceCellStates[flatSurfaceIndex(0, east, north)];
            cell.bedrockElevationMeters = edit.bedrockElevationDeltaMeters;
            if (east >= shoreColumn) {
                cell.fluidDepthMeters = east == shoreColumn ? thinFilmDepthMeters : wetDepthMeters;
                const double enthalpy = cell.fluidDepthMeters * waterSpecificEnthalpy;
                cell.depthTemperatureProduct = static_cast<float>(enthalpy);
                cell.depthTemperatureProductLow = static_cast<float>(enthalpy - cell.depthTemperatureProduct);
                cell.temperatureKelvin = waterTemperatureKelvin;
                cell.solidFraction = 0.0f;
                cell.gpuMaterialIndex = waterSlot;
                cell.thermodynamicMaterialIndex = waterSlot;
            }
        }
    }

    std::vector<gpu::GpuSurfaceCellState> restoredStates;
    std::array<renderer::SurfaceDomainLedgerEntry, gpu::gpuSurfaceDomainCount> ledger{};
    const auto initialBudgets = integrateSurfaceBudgets(initialStates);
    bool passed = true;
    for (const float fractionalEastShift : {0.0f, 0.25f}) {
        resources.state.domainShiftRemainderEastMeters[0] = -fractionalEastShift * cellSpacingMeters;
        if (!renderer::uploadActiveSurfaceStatesBlocking(resources.state, initialStates) ||
            !renderer::uploadSurfaceBoundaryLedgerBlocking(resources.state, {})) {
            return false;
        }

        for (unsigned visit = 0; visit < 2; ++visit) {
            // Force the production compositor on both visits at the same epoch.
            SDL_GPUCommandBuffer* commandBuffer = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
            if (commandBuffer == nullptr) {
                return false;
            }
            if (!renderer::compositePersistentModifiedSitesOnCommandBuffer(
                    commandBuffer, resources.state, persistence, worldState, worldState.surfaceAnchor, true
                )) {
                SDL_CancelGPUCommandBuffer(commandBuffer);
                return false;
            }
            if (!SDL_SubmitGPUCommandBuffer(commandBuffer) ||
                !renderer::downloadActiveSurfaceStates(resources.state, restoredStates) ||
                !renderer::downloadSurfaceBoundaryLedger(resources.state, ledger)) {
                return false;
            }

            std::size_t incorrectColumns = 0;
            std::size_t dryColumns = 0;
            std::size_t filmColumns = 0;
            double expectedVolume = 0.0;
            double waterCreatedOnDryGround = 0.0;
            constexpr double cellArea = cellSpacingMeters * cellSpacingMeters;
            for (std::uint32_t north = 0; north < domainDimension; ++north) {
                for (std::uint32_t east = 0; east < domainDimension; ++east) {
                    const auto& cell = restoredStates[flatSurfaceIndex(0, east, north)];
                    float expectedDepth = 0.0f;
                    if (cell.bedrockElevationMeters > 1.0f) {
                        if (east > shoreColumn) {
                            expectedDepth = wetDepthMeters;
                        } else if (east == shoreColumn) {
                            expectedDepth = thinFilmDepthMeters + fractionalEastShift * (wetDepthMeters - thinFilmDepthMeters);
                        } else if (east + 1U == shoreColumn) {
                            expectedDepth = fractionalEastShift * thinFilmDepthMeters;
                        }
                        dryColumns += expectedDepth == 0.0f;
                        filmColumns += expectedDepth > 0.0f && expectedDepth < 0.001f;
                    }
                    expectedVolume += expectedDepth * cellArea;
                    if (expectedDepth == 0.0f) {
                        waterCreatedOnDryGround += cell.fluidDepthMeters * cellArea;
                        incorrectColumns += cell.fluidDepthMeters != 0.0f ||
                            cell.depthTemperatureProduct != 0.0f || cell.depthTemperatureProductLow != 0.0f ||
                            cell.momentumEastMetersSquaredPerSecond != 0.0f || cell.momentumNorthMetersSquaredPerSecond != 0.0f ||
                            cell.gpuMaterialIndex != basaltSlot || cell.thermodynamicMaterialIndex != -1.0f ||
                            cell.temperatureKelvin != dryTemperatureKelvin || cell.solidFraction != 1.0f;
                    } else {
                        const double enthalpy = static_cast<double>(cell.depthTemperatureProduct) + cell.depthTemperatureProductLow;
                        incorrectColumns += !(std::abs(cell.fluidDepthMeters - expectedDepth) < 1.0e-7f) ||
                            !(std::abs(enthalpy - expectedDepth * waterSpecificEnthalpy) < 5.0e-5) ||
                            cell.gpuMaterialIndex != waterSlot ||
                            !(std::abs(cell.temperatureKelvin - waterTemperatureKelvin) < 0.002f);
                    }
                }
            }
            const auto restoredBudgets = integrateSurfaceBudgets(restoredStates);
            const auto& volume = restoredBudgets.volumeCubicMeters[0];
            const auto& enthalpy = restoredBudgets.enthalpyKelvinCubicMeters[0];
            const bool budgetsMatch = std::abs(volume - expectedVolume) < 1.0e-7 &&
                std::abs(enthalpy - expectedVolume * waterSpecificEnthalpy) < 5.0e-5 &&
                verifyLedgerMatchesIntegratedChange("site shoreline", initialBudgets, restoredBudgets, ledger);
            const bool visitPassed = incorrectColumns == 0 && dryColumns > 0 && filmColumns > 0 && budgetsMatch;
            std::printf(
                "[test-gpu] #212 shift %.2f cells, visit %u: mismatches=%zu, dry=%zu, thin=%zu, created water=%.9f m³ %s\n",
                fractionalEastShift, visit + 1U, incorrectColumns, dryColumns, filmColumns, waterCreatedOnDryGround,
                visitPassed ? "PASS" : "FAIL"
            );
            passed = passed && visitPassed;
        }
    }
    return passed;
}

} // namespace derivean::application::test
