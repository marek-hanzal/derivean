#include "PlanetDepthDiagnosticTests.hpp"

#include "device/service/GraphicsDevice.hpp"
#include "material/fn/MaterialCatalog.hpp"
#include "material/fn/PhaseEquilibrium.hpp"
#include "planet/fn/InitializePlanetState.hpp"
#include "planet/fn/ComputeGpuPlanetDiagnostics.hpp"
#include "simulation/service/GpuSimulationEngine.hpp"
#include "world/lifecycle/fn/SimulationWorldLifecycle.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <vector>

namespace derivean::application::test {

bool verifyPlanetDepthDiagnostics(const render::device::GraphicsDevice& graphicsDevice) {
    using namespace simulation;
    using material::MaterialIdentifier;
    auto world = engine::world::createInitialSimulationWorld(42ULL);
    auto& configuration = world.planetConfiguration;
    configuration.primaryFluidMaterial = MaterialIdentifier::Water;
    const auto waterProperties = material::getMaterialProperties(MaterialIdentifier::Water);
    constexpr std::array temperaturesKelvin{265.0, 290.0};
    const std::array enthalpies = {
        material::computeSpecificEnthalpyEquivalentKelvin(temperaturesKelvin[0], MaterialIdentifier::Water),
        material::computeSpecificEnthalpyEquivalentKelvin(temperaturesKelvin[1], MaterialIdentifier::Water),
    };
    constexpr std::array depthCases{
        std::array{0.0f, 0.25f},
        std::array{0.00025f, 0.00075f},
        std::array{0.0f, 0.0f},
    };
    const auto& grid = world.planetGrid;
    bool passed = true;
    for (const auto& depthsMeters : depthCases) {
        world.initialPlanetState = planet::initializePlanetState(grid, configuration);
        auto& initialState = world.initialPlanetState;
        initialState.initialTotalFluidMassKilograms = 0.0;
        for (std::size_t cellIndex = 0; cellIndex < grid.totalCellCount; ++cellIndex) {
            const std::size_t sampleIndex = cellIndex % depthsMeters.size();
            const double depthMeters = depthsMeters[sampleIndex];
            initialState.fluidDepthMeters[cellIndex] = depthMeters;
            initialState.bedrockElevationMeters[cellIndex] = configuration.referenceFluidDepthMeters;
            initialState.depthTemperatureProduct[cellIndex] = depthMeters * enthalpies[sampleIndex];
            initialState.temperatureKelvin[cellIndex] = temperaturesKelvin[sampleIndex];
            initialState.solidFraction[cellIndex] = sampleIndex == 0 ? 1.0 : 0.0;
            initialState.cellMaterialIdentifiers[cellIndex] = depthMeters == 0.0 ? MaterialIdentifier::Bedrock :
                (sampleIndex == 0 ? MaterialIdentifier::Ice : MaterialIdentifier::Water);
            initialState.initialTotalFluidMassKilograms +=
                waterProperties.referenceDensityKilogramsPerCubicMeter * depthMeters * grid.cellAreasSquareMeters[cellIndex];
        }
        world.currentPlanetState = initialState;
        render::simulation::GpuSimulationEngine engine;
        std::vector<engine::gpu::GpuPlanetCellState> planetCells;
        std::vector<engine::gpu::GpuPlanetMantleLayerState> mantleCells;
        if (!engine.initialize(graphicsDevice, world) ||
            !engine.downloadActivePlanetAndMantleStates(planetCells, mantleCells) ||
            !engine.syncCurrentPlanetStateBlocking(world) ||
            planetCells.size() != grid.totalCellCount) {
            std::fprintf(stderr, "[test-gpu] #222 planet snapshot fixture failed\n");
            return false;
        }

        // Independently integrate physical depth measured in the zero-step GPU buffer.
        double totalVolumeCubicMeters = 0.0;
        double temperatureVolumeKelvinCubicMeters = 0.0;
        double solidVolumeCubicMeters = 0.0;
        std::size_t dryCellCount = 0;
        bool seededDepthsMatch = true;
        for (std::size_t cellIndex = 0; cellIndex < planetCells.size(); ++cellIndex) {
            const auto& cell = planetCells[cellIndex];
            seededDepthsMatch &= cell.fluidDepthMeters == depthsMeters[cellIndex % depthsMeters.size()];
            dryCellCount += cell.fluidDepthMeters == 0.0f;
            const double volumeCubicMeters = static_cast<double>(cell.fluidDepthMeters) * grid.cellAreasSquareMeters[cellIndex];
            totalVolumeCubicMeters += volumeCubicMeters;
            temperatureVolumeKelvinCubicMeters += volumeCubicMeters * cell.temperatureKelvin;
            solidVolumeCubicMeters += volumeCubicMeters * cell.solidFraction;
        }
        const double expectedMass = totalVolumeCubicMeters * waterProperties.referenceDensityKilogramsPerCubicMeter;
        const double meanDepth = totalVolumeCubicMeters / grid.totalSurfaceAreaSquareMeters;
        const double meanTemperature = totalVolumeCubicMeters > 0.0
            ? temperatureVolumeKelvinCubicMeters / totalVolumeCubicMeters : configuration.initialMeanTemperatureKelvin;
        const double meanSolid = totalVolumeCubicMeters > 0.0 ? solidVolumeCubicMeters / totalVolumeCubicMeters : 0.0;
        const auto& diagnostics = world.latestPlanetDiagnostics;
        // Evaluate the Courant estimate for one live interval on the same stationary GPU snapshot.
        constexpr double liveStepSeconds = 1.0 / 60.0;
        const auto continuumDiagnostics = render::simulation::computeGpuPlanetDiagnostics(
            grid, configuration, planetCells, mantleCells, expectedMass, 0.0, 0.0, liveStepSeconds, 1ULL, liveStepSeconds, nullptr
        );
        const double expectedCourant = liveStepSeconds / grid.minimumCellWidthMeters *
            std::sqrt(configuration.surfaceGravityMetersPerSecondSquared * std::max(depthsMeters[0], depthsMeters[1]));
        // Allow binary64 accumulation order differences in the independent and parallel sums.
        constexpr double relativeTolerance = 2.0e-12;
        constexpr double depthToleranceMeters = 5.0e-12;
        const bool casePassed = seededDepthsMatch && diagnostics.completedStepCount == 0 &&
            diagnostics.courantFriedrichsLewyNumber == 0.0 &&
            std::abs(continuumDiagnostics.courantFriedrichsLewyNumber - expectedCourant) <= expectedCourant * relativeTolerance &&
            std::abs(diagnostics.totalFluidMassKilograms - expectedMass) <= expectedMass * relativeTolerance &&
            std::abs(diagnostics.relativeMassDrift) < relativeTolerance &&
            diagnostics.minimumDepthMeters == std::min(depthsMeters[0], depthsMeters[1]) &&
            diagnostics.maximumDepthMeters == std::max(depthsMeters[0], depthsMeters[1]) &&
            std::abs(diagnostics.meanDepthMeters - meanDepth) < depthToleranceMeters &&
            std::abs(diagnostics.elevationHistogram.meanElevationMeters - meanDepth) < depthToleranceMeters &&
            std::abs(diagnostics.elevationHistogram.minimumElevationMeters - std::min(depthsMeters[0], depthsMeters[1]))
                < depthToleranceMeters &&
            std::abs(diagnostics.meanTemperatureKelvin - meanTemperature) < meanTemperature * relativeTolerance &&
            std::abs(diagnostics.meanSolidFraction - meanSolid) < relativeTolerance;
        std::printf(
            "[test-gpu] #222 depths=(%.6g,%.6g) m dry=%zu/%zu mass=%.10g expected=%.10g kg "
            "min=%.6g max=%.6g m mean=%g/%g m temperature=%g/%g K solid=%g/%g Courant=%.8g/%.8g (%s)\n",
            depthsMeters[0], depthsMeters[1], dryCellCount, planetCells.size(),
            diagnostics.totalFluidMassKilograms, expectedMass, diagnostics.minimumDepthMeters, diagnostics.maximumDepthMeters,
            diagnostics.meanDepthMeters, meanDepth, diagnostics.meanTemperatureKelvin, meanTemperature,
            diagnostics.meanSolidFraction, meanSolid, continuumDiagnostics.courantFriedrichsLewyNumber, expectedCourant, casePassed ? "PASS" : "FAIL"
        );
        passed &= casePassed;
    }
    return passed;
}

} // namespace derivean::application::test
