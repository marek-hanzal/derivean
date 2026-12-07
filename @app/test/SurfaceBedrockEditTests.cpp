#include "SurfaceBedrockEditTests.hpp"
#include "GpuContractTestHelpers.hpp"

#include "material/fn/PhaseEquilibrium.hpp"
#include "voxel/type/SurfaceLocalModification.hpp"

namespace derivean::application::test {

bool verifySurfaceBedrockEditPreservesWater(const render::device::GraphicsDevice& graphicsDevice) {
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

} // namespace derivean::application::test
