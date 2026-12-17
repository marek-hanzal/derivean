#include "SimulationTestSupport.hpp"
#include "matter/fn/ColumnGeometry.hpp"
#include "planet-initialization/fn/InitializePlanet.hpp"
#include "thermodynamics/fn/RecoverMaterialStates.hpp"

#include <chrono>
#include <cmath>
#include <cstdio>
#include <span>

namespace derivean::simulation::test {

int runPlanetInitializationTests() {
    using namespace planetInitialization;
    int failures = 0;

    // Test coarse (642 cols) and standard (2,562 cols) planets and record timing.
    PlanetInitializationConfiguration configuration{};
    configuration.seed = 42U;
    configuration.subdivisionLevel = 3U; // 642 columns for fast core unit test
    configuration.radialLayerCount = 8U;
    configuration.massKilograms = 5.97217e24;
    configuration.ironMassFraction = 0.30;
    configuration.silicateMassFraction = 0.699;
    configuration.sulfurMassFraction = 0.001;
    configuration.potentialTemperatureKelvin = 2400.0;
    configuration.mixingAmplitude = 0.05;

    const auto startedAt = std::chrono::steady_clock::now();
    const auto planet = initializePlanet(configuration);
    const auto elapsedMilliseconds =
        std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - startedAt).count();
    std::printf("  [init 642 cols x 8 layers] %.2f ms\n", elapsedMilliseconds);

    requireSimulationCondition(failures, planet.has_value(), "1D hydrostatic Voronoi planet initializes cleanly");
    if (!planet) {
        return failures;
    }
    std::printf("  [init stats] R=%.3f Mm, P_core=%.1f GPa, T_core=%.0f K\n", planet->surfaceRadiusMeters * 1.0e-6,
                planet->centralPressurePascals * 1.0e-9, planet->centralTemperatureKelvin);

    requireSimulationNear(failures, "total planetary mass conservation", planet->totalMassKilograms,
                          configuration.massKilograms, 1.0e-12 * configuration.massKilograms, "kg");
    requireSimulationNear(failures, "iron mass conservation", planet->totalIronMassKilograms,
                          configuration.massKilograms * configuration.ironMassFraction,
                          1.0e-12 * configuration.massKilograms, "kg");
    requireSimulationNear(failures, "silicate mass conservation", planet->totalSilicateMassKilograms,
                          configuration.massKilograms * configuration.silicateMassFraction,
                          1.0e-12 * configuration.massKilograms, "kg");
    requireSimulationNear(failures, "sulfur mass conservation", planet->totalSulfurMassKilograms,
                          configuration.massKilograms * configuration.sulfurMassFraction,
                          1.0e-12 * configuration.massKilograms, "kg");

    // Earth-mass compressed forsterite+iron planet at 2400 K emerges at ~6.94 Mm from Universal EOS self-compression.
    requireSimulationCondition(failures, planet->surfaceRadiusMeters > 5.8e6 && planet->surfaceRadiusMeters < 7.2e6,
                               "hydrostatic Earth-mass planet radius emerges from EOS self-compression");
    requireSimulationCondition(failures,
                               planet->centralPressurePascals > 2.0e11 && planet->centralPressurePascals < 5.0e11,
                               "central hydrostatic pressure is in 200-500 GPa terrestrial core range");

    // Verify thermodynamic state recovery round-trips cleanly across every single cell!
    const auto recovered = thermodynamics::recoverMaterialStates(*planet->matter->fields);
    requireSimulationCondition(failures, recovered.has_value() && recovered->size() == planet->material.size(),
                               "Universal EOS recovers every Voronoi column cell cleanly");
    const auto measureSurfaceTemperatureSpan = [](std::span<const thermodynamics::ThermodynamicState> states,
                                                  std::uint32_t columns, std::uint32_t radialLayerCount) -> double {
        double minimumSurfaceTemperature = 1.0e9;
        double maximumSurfaceTemperature = 0.0;
        for (std::uint32_t column = 0U; column < columns; ++column) {
            const std::uint32_t topCell = world::surfaceCellIndex(column, radialLayerCount);
            const double temperature = states[topCell].temperatureKelvin;
            minimumSurfaceTemperature = std::min(minimumSurfaceTemperature, temperature);
            maximumSurfaceTemperature = std::max(maximumSurfaceTemperature, temperature);
        }
        return maximumSurfaceTemperature - minimumSurfaceTemperature;
    };
    if (recovered) {
        const std::uint32_t columns = planet->matter->grid->totalCellCount;
        const double recoveredSpan = measureSurfaceTemperatureSpan(*recovered, columns, configuration.radialLayerCount);
        requireSimulationCondition(failures, recoveredSpan > 200.0,
                                   "seeded mixing produces genuine hot-vs-cooler surface thermal contrast");

        double solidAngleSum = 0.0;
        double weightedSurfaceTemperature = 0.0;
        double surfaceLiquidMass = 0.0;
        double surfaceTotalMass = 0.0;
        for (std::uint32_t column = 0U; column < columns; ++column) {
            const double solidAngle = planet->matter->grid->cellSolidAnglesSteradians[column];
            const std::uint32_t topCell = world::surfaceCellIndex(column, configuration.radialLayerCount);
            solidAngleSum += solidAngle;
            weightedSurfaceTemperature += solidAngle * (*recovered)[topCell].temperatureKelvin;
            for (const auto& phase : (*recovered)[topCell].components) {
                surfaceLiquidMass += phase.liquidMassKilograms;
                surfaceTotalMass += phase.solidMassKilograms + phase.liquidMassKilograms;
            }
        }
        const double meanSurfaceTemperature = solidAngleSum > 0.0 ? (weightedSurfaceTemperature / solidAngleSum) : 0.0;
        const double surfaceMeltFraction = surfaceTotalMass > 0.0 ? (surfaceLiquidMass / surfaceTotalMass) : 0.0;
        requireSimulationCondition(failures, meanSurfaceTemperature > 1850.0 && meanSurfaceTemperature < 2250.0,
                                   "Year-0 Hadean planet starts at globally molten magma-ocean temperature (> 1850 K)");
        requireSimulationCondition(failures, surfaceMeltFraction > 0.75,
                                   "Year-0 Hadean surface starts globally molten (> 75% melt fraction)");
    }

    // Verify strictly linear mixingAmplitude scaling (zero nonlinear ridge or sqrt thermal boost).
    configuration.subdivisionLevel = 2U;
    configuration.mixingAmplitude = 0.025;
    const auto halfMixing = initializePlanet(configuration);
    configuration.mixingAmplitude = 0.05;
    const auto nominalMixing = initializePlanet(configuration);
    configuration.mixingAmplitude = 0.10;
    const auto doubleMixing = initializePlanet(configuration);
    requireSimulationCondition(failures,
                               halfMixing.has_value() && nominalMixing.has_value() && doubleMixing.has_value(),
                               "linear mixingAmplitude scaling planets initialize cleanly");
    if (halfMixing && nominalMixing && doubleMixing) {
        const double halfSpan = measureSurfaceTemperatureSpan(
            halfMixing->material, halfMixing->matter->grid->totalCellCount, configuration.radialLayerCount);
        const double nominalSpan = measureSurfaceTemperatureSpan(
            nominalMixing->material, nominalMixing->matter->grid->totalCellCount, configuration.radialLayerCount);
        const double doubleSpan = measureSurfaceTemperatureSpan(
            doubleMixing->material, doubleMixing->matter->grid->totalCellCount, configuration.radialLayerCount);
        requireSimulationNear(failures, "nominal-to-half mixing temperature span ratio", nominalSpan / halfSpan, 2.0,
                              1.0e-3, "ratio");
        requireSimulationNear(failures, "double-to-nominal mixing temperature span ratio", doubleSpan / nominalSpan,
                              2.0, 1.0e-3, "ratio");
    }

    // Verify mixingAmplitude == 0 produces exact spherical symmetry across all surface columns.
    configuration.subdivisionLevel = 1U;
    configuration.mixingAmplitude = 0.0;
    const auto symmetric = initializePlanet(configuration);
    requireSimulationCondition(failures, symmetric.has_value(), "zero-mixing symmetric control succeeds");
    if (symmetric) {
        const auto& reference = symmetric->matter->reference;
        requireSimulationNear(failures, "zero-mixing surface radius uniformity", reference.maximumSurfaceRadiusMeters,
                              reference.minimumSurfaceRadiusMeters, 1.0e-6, "m");
        requireSimulationNear(failures, "zero-mixing surface temperature uniformity",
                              measureSurfaceTemperatureSpan(symmetric->material,
                                                            symmetric->matter->grid->totalCellCount,
                                                            configuration.radialLayerCount),
                              0.0, 1.0e-9, "K");
    }
    return failures;
}

} // namespace derivean::simulation::test
