// The GPU edit fixture checks the same material authority through bedrock, depth and explicit phase edits (273 lines).
#include "SurfaceBedrockEditTests.hpp"
#include "device/service/GraphicsDevice.hpp"
#include "gpu/constant/GpuSurfaceDomainConstants.hpp"
#include "gpu/type/GpuSurfaceCellState.hpp"
#include "surface/ledger/fn/ReadSurfaceDomainLedger.hpp"
#include "simulation/service/GpuSimulationEngine.hpp"
#include "surface/fixture/SurfaceCellIndex.hpp"
#include "surface/transport/SurfaceBudgetMeasurements.hpp"
#include "world/lifecycle/fn/SimulationWorldLifecycle.hpp"
#include "world/transition/fn/RequestSurfaceTransition.hpp"
#include "world/time/fn/WorldSimulationClock.hpp"

#include "material/fn/PhaseEquilibrium.hpp"
#include "voxel/type/SurfaceLocalModification.hpp"

namespace derivean::application::test {
namespace {

bool verifyBedrockAndDepthEdits(const render::device::GraphicsDevice& graphicsDevice) {
    using namespace engine;
    namespace material = derivean::simulation::material;
    auto worldState = world::createInitialSimulationWorld(42ULL);
    world::switchActiveViewMode(worldState, camera::ViewMode::SurfaceVoxels);
    render::simulation::GpuSimulationEngine simulationEngine;
    if (!simulationEngine.initialize(graphicsDevice, worldState)) {
        return false;
    }

    constexpr float initialTemperatureKelvin = 300.0f;
    const double waterEnthalpy = material::computeSpecificEnthalpyEquivalentKelvin(
        initialTemperatureKelvin, material::MaterialIdentifier::Water
    );
    const float waterSlot = static_cast<float>(material::computeGpuMaterialTableIndex(material::MaterialIdentifier::Water));
    constexpr auto centerIndex = gpu::gpuSurfaceDomainHalfDimension;
    constexpr auto dimension = gpu::gpuSurfaceDomainDimension;
    std::vector<gpu::GpuSurfaceCellState> initialStates(gpu::gpuSurfaceTotalCellCount);
    for (std::uint32_t domain = 0; domain < gpu::gpuSurfaceDomainCount; ++domain) {
        for (std::uint32_t north = 0; north < dimension; ++north) {
            for (std::uint32_t east = 0; east < dimension; ++east) {
                auto& cell = initialStates[flatSurfaceIndex(domain, east, north)];
                // One submillimeter column separates the dry and wet sides.
                cell.fluidDepthMeters = east < centerIndex ? 0.0f : (east == centerIndex ? 1.0f / 2048.0f : 0.25f);
                cell.momentumEastMetersSquaredPerSecond = cell.fluidDepthMeters * 0.125f;
                cell.temperatureKelvin = initialTemperatureKelvin;
                cell.depthTemperatureProduct = static_cast<float>(cell.fluidDepthMeters * waterEnthalpy);
                cell.gpuMaterialIndex = waterSlot;
                cell.thermodynamicMaterialIndex = waterSlot;
            }
        }
    }
    if (!simulationEngine.uploadSurfaceStatesBlocking(initialStates) ||
        !simulationEngine.uploadSurfaceBoundaryLedgerBlocking({})) {
        return false;
    }
    const auto initialBudgets = integrateSurfaceBudgets(initialStates);

    voxel::SurfaceLocalModification edit{};
    edit.centerUnitDirection = worldState.surfaceAnchor.anchorDirection;
    edit.radiusMeters = 3.0;
    std::vector<gpu::GpuSurfaceCellState> editedStates;
    std::array<render::simulation::SurfaceDomainLedgerEntry, gpu::gpuSurfaceDomainCount> ledger{};
    const auto verifyEdit = [&](const char* stage, float bedrockDelta, float depthDelta) {
        edit.bedrockElevationDeltaMeters = bedrockDelta;
        edit.fluidDepthDeltaMeters = depthDelta;
        if (!simulationEngine.applyLocalSurfaceModification(worldState, edit) ||
            !simulationEngine.downloadActiveSurfaceStates(editedStates) ||
            !simulationEngine.downloadSurfaceBoundaryLedger(ledger)) {
            std::fprintf(stderr, "[test-gpu] FAILED (#192 %s): edit or readback failed\n", stage);
            return false;
        }
        std::size_t mismatchedCells = 0;
        for (std::uint32_t domain = 0; domain < gpu::gpuSurfaceDomainCount; ++domain) {
            const double spacing = gpu::gpuSurfaceDomainSpacingMeters[domain];
            for (std::uint32_t north = 0; north < dimension; ++north) {
                for (std::uint32_t east = 0; east < dimension; ++east) {
                    const double eastMeters = (static_cast<double>(east) - centerIndex + 0.5) * spacing;
                    const double northMeters = (static_cast<double>(north) - centerIndex + 0.5) * spacing;
                    const bool inside = eastMeters * eastMeters + northMeters * northMeters <= 9.0;
                    const auto index = flatSurfaceIndex(domain, east, north);
                    const auto& original = initialStates[index];
                    const auto& updated = editedStates[index];
                    const float expectedBedrock = inside ? 2.0f : original.bedrockElevationMeters;
                    float expectedDepth = original.fluidDepthMeters;
                    float expectedMomentum = original.momentumEastMetersSquaredPerSecond;
                    if (inside && depthDelta != 0.0f) {
                        expectedDepth = std::max(depthDelta, 0.0f);
                        expectedMomentum = 0.0f;
                    }
                    const double updatedEnthalpy = static_cast<double>(updated.depthTemperatureProduct) +
                        updated.depthTemperatureProductLow;
                    if (updated.bedrockElevationMeters != expectedBedrock ||
                        updated.fluidDepthMeters != expectedDepth ||
                        updated.momentumEastMetersSquaredPerSecond != expectedMomentum ||
                        updated.gpuMaterialIndex != waterSlot ||
                        !(std::abs(updated.temperatureKelvin - initialTemperatureKelvin) < 0.001f) ||
                        !(std::abs(updatedEnthalpy - expectedDepth * waterEnthalpy) < 0.0001)) {
                        ++mismatchedCells;
                    }
                }
            }
        }
        const auto editedBudgets = integrateSurfaceBudgets(editedStates);
        const bool ledgerMatches = verifyLedgerMatchesIntegratedChange(
            stage, initialBudgets, editedBudgets, ledger
        );
        std::printf(
            "[test-gpu] #192 %s: mismatched cells=%zu, D0 volume change=%+.6f m³ (ledger=%+.6f)\n",
            stage, mismatchedCells,
            editedBudgets.volumeCubicMeters[0] - initialBudgets.volumeCubicMeters[0],
            readSurfaceBoundaryVolumeCubicMeters(ledger[0])
        );
        return mismatchedCells == 0 && ledgerMatches;
    };

    return verifyEdit("raise bedrock", 2.0f, 0.0f) &&
        verifyEdit("drain water", 0.0f, -1.0f) &&
        verifyEdit("rewet dry cells", 0.0f, 0.125f);
}

bool verifyMaterialOverridePhases(const render::device::GraphicsDevice& graphicsDevice) {
    using namespace engine;
    namespace material = derivean::simulation::material;
    using material::MaterialIdentifier;
    constexpr float editedDepthMeters = 0.5f;
    constexpr float frozenWaterTemperatureKelvin = 250.0f;
    constexpr float rockTemperatureKelvin = 300.0f;
    constexpr auto centerIndex = gpu::gpuSurfaceDomainHalfDimension;
    const auto centerCellIndex = flatSurfaceIndex(0U, centerIndex, centerIndex);
    const auto materialSlot = [](MaterialIdentifier identifier) {
        return static_cast<float>(material::computeGpuMaterialTableIndex(identifier));
    };

    auto worldState = world::createInitialSimulationWorld(42ULL);
    auto& configuration = worldState.planetConfiguration;
    configuration.surfaceGravityMetersPerSecondSquared = 0.0;
    configuration.enableRadiativeCoolingToSpace = false;
    configuration.astronomyConfiguration.enableSolarInsolation = false;
    configuration.interiorConfiguration.enableInteriorGeothermalHeat = false;
    world::switchActiveViewMode(worldState, camera::ViewMode::SurfaceVoxels);
    render::simulation::GpuSimulationEngine simulationEngine;
    if (!simulationEngine.initialize(graphicsDevice, worldState)) {
        return false;
    }

    gpu::GpuSurfaceCellState dryCell{};
    dryCell.fluidDepthMeters = 0.0f;
    dryCell.depthTemperatureProduct = 0.0f;
    dryCell.temperatureKelvin = rockTemperatureKelvin;
    dryCell.gpuMaterialIndex = materialSlot(MaterialIdentifier::Water);
    dryCell.thermodynamicMaterialIndex = dryCell.gpuMaterialIndex;
    std::vector<gpu::GpuSurfaceCellState> dryStates(gpu::gpuSurfaceTotalCellCount, dryCell);
    std::vector<gpu::GpuSurfaceCellState> surfaceStates;
    const auto verifyColumn = [&](const char* stage, float temperatureKelvin,
                                  MaterialIdentifier visibleMaterial, MaterialIdentifier parentMaterial) {
        if (!simulationEngine.downloadActiveSurfaceStates(surfaceStates)) {
            std::fprintf(stderr, "[test-gpu] FAILED (#339 %s): surface readback failed\n", stage);
            return false;
        }
        const auto& column = surfaceStates[centerCellIndex];
        const double expectedEnthalpy = editedDepthMeters *
            material::computeSpecificEnthalpyEquivalentKelvin(temperatureKelvin, parentMaterial);
        const double enthalpy = static_cast<double>(column.depthTemperatureProduct) + column.depthTemperatureProductLow;
        const float visibleSlot = materialSlot(visibleMaterial);
        const float parentSlot = materialSlot(parentMaterial);
        const bool passed = column.gpuMaterialIndex == visibleSlot && column.thermodynamicMaterialIndex == parentSlot &&
            column.solidFraction == 1.0f && column.fluidDepthMeters == editedDepthMeters &&
            std::abs(column.temperatureKelvin - temperatureKelvin) < 0.001f &&
            std::abs(enthalpy - expectedEnthalpy) < 0.001;
        std::printf(
            "[test-gpu] #339 %s: %s, slot %.0f/%.0f, parent %.0f/%.0f, solid %.3f, "
            "depth %.3f m, temperature %.3f K, enthalpy error %+.6f K m\n",
            stage, passed ? "PASS" : "FAIL", column.gpuMaterialIndex, visibleSlot, column.thermodynamicMaterialIndex,
            parentSlot, column.solidFraction, column.fluidDepthMeters, column.temperatureKelvin,
            enthalpy - expectedEnthalpy
        );
        return passed;
    };

    const auto advanceFiveLiveSteps = [&]() {
        for (int stepIndex = 0; stepIndex < 5; ++stepIndex) {
            auto* commandBuffer = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
            if (commandBuffer == nullptr) {
                return false;
            }
            simulationEngine.beginFrameSubmission(commandBuffer, worldState);
            const double stepSeconds = world::consumeFrameSimulationDeltaSeconds(
                worldState, world::kCanonicalMicroStepSeconds
            );
            const bool recordedStep = simulationEngine.dispatchFrameSimulation(
                commandBuffer, worldState, stepSeconds, {0.0f, 20.0f, 0.0f}, {0.0f, -1.0f, 0.0f}, false
            );
            auto* fence = SDL_SubmitGPUCommandBufferAndAcquireFence(commandBuffer);
            simulationEngine.trackSubmittedFence(fence, false, &worldState);
            if (fence == nullptr || !recordedStep || stepSeconds <= 0.0) {
                return false;
            }
        }
        return true;
    };

    constexpr auto moltenBasalt = material::makeMoltenMaterial(MaterialIdentifier::Basalt);
    constexpr auto moltenGranite = material::makeMoltenMaterial(MaterialIdentifier::Granite);
    struct MaterialOverrideCase {
        const char* name;
        MaterialIdentifier overrideMaterial;
        float temperatureKelvin;
        MaterialIdentifier visibleMaterial;
        MaterialIdentifier parentMaterial;
    };
    constexpr MaterialOverrideCase materialOverrides[]{
        {"generic silicate magma override", MaterialIdentifier::SilicateMagma, rockTemperatureKelvin,
            MaterialIdentifier::Basalt, MaterialIdentifier::SilicateMagma},
        {"molten basalt override", moltenBasalt, rockTemperatureKelvin, MaterialIdentifier::Basalt, moltenBasalt},
        {"solid granite override", MaterialIdentifier::Granite, rockTemperatureKelvin, MaterialIdentifier::Granite, moltenGranite},
        {"cold water override", MaterialIdentifier::Water, frozenWaterTemperatureKelvin,
            MaterialIdentifier::Ice, MaterialIdentifier::Water},
    };
    voxel::SurfaceLocalModification edit{};
    edit.centerUnitDirection = worldState.surfaceAnchor.anchorDirection;
    edit.radiusMeters = 3.0;
    edit.fluidDepthDeltaMeters = editedDepthMeters;
    bool passed = true;
    for (const auto& fixture : materialOverrides) {
        edit.overrideGpuMaterialIndex = materialSlot(fixture.overrideMaterial);
        edit.overrideTemperatureKelvin = fixture.temperatureKelvin;
        if (!simulationEngine.uploadSurfaceStatesBlocking(dryStates) ||
            !simulationEngine.applyLocalSurfaceModification(worldState, edit)) {
            return false;
        }
        passed = verifyColumn(fixture.name, fixture.temperatureKelvin, fixture.visibleMaterial, fixture.parentMaterial) &&
            passed;
    }
    passed = advanceFiveLiveSteps() && verifyColumn(
        "edited water after five live steps", frozenWaterTemperatureKelvin, MaterialIdentifier::Ice, MaterialIdentifier::Water
    ) && passed;

    auto dryWaterSubstrate = dryCell;
    dryWaterSubstrate.gpuMaterialIndex = materialSlot(MaterialIdentifier::Bedrock);
    dryWaterSubstrate.temperatureKelvin = frozenWaterTemperatureKelvin;
    dryWaterSubstrate.solidFraction = 1.0f;
    std::fill(dryStates.begin(), dryStates.end(), dryWaterSubstrate);
    auto rewetEdit = edit;
    rewetEdit.overrideGpuMaterialIndex = voxel::SurfaceLocalModification{}.overrideGpuMaterialIndex;
    rewetEdit.overrideTemperatureKelvin = frozenWaterTemperatureKelvin;
    if (!simulationEngine.uploadSurfaceStatesBlocking(dryStates) ||
        !simulationEngine.applyLocalSurfaceModification(worldState, rewetEdit)) {
        return false;
    }
    passed = verifyColumn("#358 rewetted bedrock", frozenWaterTemperatureKelvin,
                          MaterialIdentifier::Ice, MaterialIdentifier::Water) && passed;

    // Seed cold, fully solid water with the stale pre-fix visible slot to exercise live retention independently.
    auto legacyCell = dryCell;
    legacyCell.fluidDepthMeters = editedDepthMeters;
    legacyCell.temperatureKelvin = frozenWaterTemperatureKelvin;
    legacyCell.solidFraction = 1.0f;
    legacyCell.depthTemperatureProduct = static_cast<float>(editedDepthMeters *
        material::computeSpecificEnthalpyEquivalentKelvin(frozenWaterTemperatureKelvin, MaterialIdentifier::Water));
    std::fill(dryStates.begin(), dryStates.end(), legacyCell);
    return simulationEngine.uploadSurfaceStatesBlocking(dryStates) && advanceFiveLiveSteps() &&
        verifyColumn("stale water slot after five live steps", frozenWaterTemperatureKelvin,
                     MaterialIdentifier::Ice, MaterialIdentifier::Water) && passed;
}

} // namespace

bool verifySurfaceBedrockEditPreservesWater(const render::device::GraphicsDevice& graphicsDevice) {
    const bool bedrockAndDepthEditsPassed = verifyBedrockAndDepthEdits(graphicsDevice);
    return verifyMaterialOverridePhases(graphicsDevice) && bedrockAndDepthEditsPassed;
}

} // namespace derivean::application::test
