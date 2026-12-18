// Cohesive 1D radial hydrostatic EOS fixed-point solver and conservative 3D Voronoi column initializer (607 lines).
#include "planet-initialization/fn/InitializePlanet.hpp"

#include "gravity/constant/NewtonianGravitationalConstant.hpp"
#include "gravity/fn/Gravity.hpp"
#include "matter/fn/ColumnGeometry.hpp"
#include "matter/fn/MaterialFields.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "planet-initialization/fn/SeededSphericalField.hpp"
#include "thermodynamics/constant/ComponentKeys.hpp"
#include "thermodynamics/constant/MaterialEquationsOfState.hpp"
#include "thermodynamics/fn/ComponentLaws.hpp"
#include "thermodynamics/fn/MaterialEvaluation.hpp"
#include "thermodynamics/fn/Mixture.hpp"
#include "thermodynamics/fn/MixtureComposition.hpp"
#include "thermodynamics/fn/RecoverMaterialStates.hpp"
#include "voronoi-sphere/fn/BuildVoronoiSphereGrid.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <numbers>
#include <utility>
#include <vector>

namespace derivean::simulation::planetInitialization {
namespace {

struct RadialZoneProfile {
    double innerRadiusMeters = 0.0;
    double outerRadiusMeters = 0.0;
    double ironMassKilograms = 0.0;
    double silicateMassKilograms = 0.0;
    double sulfurMassKilograms = 0.0;
    double pressurePascals = 0.0;
    double temperatureKelvin = 0.0;
    double densityKilogramsPerCubicMeter = 0.0;
    double internalEnergyJoules = 0.0;
};

[[nodiscard]] std::size_t fillCellMixture(std::array<world::ComponentMass, 3>& mixtureOut, double ironKilograms,
                                          double silicateKilograms, double sulfurKilograms) noexcept {
    std::size_t count = 0U;
    if (ironKilograms > 0.0) {
        mixtureOut[count++] = {thermodynamics::ironComponent, ironKilograms};
    }
    if (silicateKilograms > 0.0) {
        mixtureOut[count++] = {thermodynamics::forsteriteComponent, silicateKilograms};
    }
    if (sulfurKilograms > 0.0) {
        mixtureOut[count++] = {thermodynamics::sulfurComponent, sulfurKilograms};
    }
    return count;
}

[[nodiscard]] std::vector<double> buildNormalizedRadialBoundaries(std::uint32_t radialLayerCount) {
    // Inner core occupies [0, 0.16 R], outer core [0.16, 0.565 R] (volume fraction 0.565^3 = 18.04% matching
    // compressed metallic Fe core volume ~17.9% at 32.5 wt% Fe so differentiated core fits cleanly below CMB without
    // stranding iron in lower mantle L2), mantle and thin surface lid [0.565, 1.0 R].
    std::vector<double> boundaries(static_cast<std::size_t>(radialLayerCount) + 2U, 0.0);
    boundaries[0] = 0.0;
    boundaries[1] = 0.16;
    if (radialLayerCount == 8U) {
        constexpr std::array<double, 8> standardShellOuterFractions{0.36, 0.565, 0.69, 0.80, 0.89, 0.95, 0.985, 1.0};
        for (std::size_t index = 0U; index < 8U; ++index) {
            boundaries[index + 2U] = standardShellOuterFractions[index];
        }
        return boundaries;
    }
    const double coreFraction = boundaries[1];
    for (std::uint32_t layer = 0U; layer < radialLayerCount; ++layer) {
        const double fraction = static_cast<double>(layer + 1U) / static_cast<double>(radialLayerCount);
        // Gentle surface concentration so the outermost shell always forms a thin crustal/magma lid.
        const double curved = 1.0 - std::pow(1.0 - fraction, 1.35);
        boundaries[layer + 2U] = coreFraction + (1.0 - coreFraction) * curved;
    }
    boundaries.back() = 1.0;
    return boundaries;
}

[[nodiscard]] std::expected<std::vector<RadialZoneProfile>, std::string> solveOneDimensionalHydrostaticProfile(
    const PlanetInitializationConfiguration& configuration, std::span<const thermodynamics::ComponentLaw> laws) {
    const std::size_t zoneCount = static_cast<std::size_t>(configuration.radialLayerCount) + 1U;
    const auto normalizedBoundaries = buildNormalizedRadialBoundaries(configuration.radialLayerCount);

    std::vector<double> ironWeights(zoneCount, 0.0);
    std::vector<double> silicateWeights(zoneCount, 0.0);
    double ironWeightSum = 0.0;
    double silicateWeightSum = 0.0;
    for (std::size_t zone = 0U; zone < zoneCount; ++zone) {
        const double innerFraction = normalizedBoundaries[zone];
        const double outerFraction = normalizedBoundaries[zone + 1U];
        const double volumeShare =
            outerFraction * outerFraction * outerFraction - innerFraction * innerFraction * innerFraction;
        const double midpoint = 0.5 * (innerFraction + outerFraction);
        // Smooth radial differentiation: iron preferentially concentrates inside r < 0.54 R while
        // every zone retains positive iron and silicate mass for thermodynamic continuity.
        const double coreAffinity = 1.0 / (1.0 + std::exp((midpoint - 0.52) / 0.07));
        const double ironDensityFactor = 0.08 + 0.92 * coreAffinity;
        const double silicateDensityFactor = 0.14 + 0.86 * (1.0 - coreAffinity);
        ironWeights[zone] = volumeShare * ironDensityFactor;
        silicateWeights[zone] = volumeShare * silicateDensityFactor;
        ironWeightSum += ironWeights[zone];
        silicateWeightSum += silicateWeights[zone];
    }

    const double totalIronKilograms = configuration.massKilograms * configuration.ironMassFraction;
    const double totalSilicateKilograms = configuration.massKilograms * configuration.silicateMassFraction;
    const double totalSulfurKilograms = configuration.massKilograms * configuration.sulfurMassFraction;

    std::vector<RadialZoneProfile> zones(zoneCount);
    double runningRadiusCubed = 0.0;
    for (std::size_t zone = 0U; zone < zoneCount; ++zone) {
        zones[zone].ironMassKilograms = totalIronKilograms * (ironWeights[zone] / ironWeightSum);
        zones[zone].silicateMassKilograms = totalSilicateKilograms * (silicateWeights[zone] / silicateWeightSum);
        zones[zone].sulfurMassKilograms = totalSulfurKilograms * (silicateWeights[zone] / silicateWeightSum);
        const double approximateVolume =
            zones[zone].ironMassKilograms / thermodynamics::ironEquationOfState.referenceDensityKilogramsPerCubicMeter +
            zones[zone].silicateMassKilograms /
                thermodynamics::forsteriteEquationOfState.referenceDensityKilogramsPerCubicMeter +
            zones[zone].sulfurMassKilograms /
                thermodynamics::sulfurEquationOfState.referenceDensityKilogramsPerCubicMeter;
        zones[zone].innerRadiusMeters = std::cbrt(runningRadiusCubed);
        runningRadiusCubed += (3.0 * approximateVolume) / (4.0 * std::numbers::pi);
        zones[zone].outerRadiusMeters = std::cbrt(runningRadiusCubed);
        zones[zone].densityKilogramsPerCubicMeter =
            (zones[zone].ironMassKilograms + zones[zone].silicateMassKilograms + zones[zone].sulfurMassKilograms) /
            approximateVolume;
    }

    // Post-giant-impact adiabatic magma ocean with a shallow outer-shell radiative boundary drop
    // (Elkins-Tanton 2008; Zahnle et al. 2007; Tonks & Melosh 1993): at default potentialTemperatureKelvin = 2400 K,
    // Year-0 surface mean temperature is 2,040 K (~85-92% molten), while interior zones follow the exact Maxwell EOS
    // isentrope starting from each zone's zero-pressure potential temperature reference entropy.
    constexpr double surfaceAdiabaticBoundaryFactor = 0.85;
    const double clampedPotentialTemperatureKelvin =
        std::clamp(configuration.potentialTemperatureKelvin, 300.0, 15000.0);
    const double surfaceMeanTemperatureKelvin =
        std::clamp(configuration.potentialTemperatureKelvin * surfaceAdiabaticBoundaryFactor, 300.0, 15000.0);
    constexpr int maximumHydrostaticIterations = 18;

    std::vector<double> zoneReferenceEntropies(zoneCount, 0.0);
    for (std::size_t zone = 0U; zone + 1U < zoneCount; ++zone) {
        std::array<world::ComponentMass, 3> mixtureBuffer{};
        const std::size_t mixtureCount =
            fillCellMixture(mixtureBuffer, zones[zone].ironMassKilograms, zones[zone].silicateMassKilograms,
                            zones[zone].sulfurMassKilograms);
        const auto referenceState = thermodynamics::evaluateAtPressureAndTemperature(
            std::span{mixtureBuffer.data(), mixtureCount}, laws, 0.0, clampedPotentialTemperatureKelvin);
        if (!referenceState) {
            return std::unexpected("1D hydrostatic zero-pressure reference entropy failed in zone " +
                                   std::to_string(zone) + ": " + referenceState.error().reason);
        }
        zoneReferenceEntropies[zone] = referenceState->specificEntropyJoulesPerKilogramKelvin;
    }

    for (int iteration = 0; iteration < maximumHydrostaticIterations; ++iteration) {
        std::vector<double> enclosedMass(zoneCount + 1U, 0.0);
        for (std::size_t zone = 0U; zone < zoneCount; ++zone) {
            enclosedMass[zone + 1U] = enclosedMass[zone] + zones[zone].ironMassKilograms +
                                      zones[zone].silicateMassKilograms + zones[zone].sulfurMassKilograms;
        }

        double topPressurePascals = 0.0;
        for (std::size_t reverseIndex = zoneCount; reverseIndex-- > 0U;) {
            auto& zone = zones[reverseIndex];
            const double zoneMass = zone.ironMassKilograms + zone.silicateMassKilograms + zone.sulfurMassKilograms;
            double deltaPressurePascals = 0.0;
            if (reverseIndex == 0U) {
                const double rOuter = zone.outerRadiusMeters;
                const double coreSelfPressure =
                    (3.0 * gravity::newtonianGravitationalConstantCubicMetersPerKilogramSecondSquared * zoneMass *
                     zoneMass) /
                    (8.0 * std::numbers::pi * rOuter * rOuter * rOuter * rOuter);
                // Exact spherical volume-averaged self-pressure <P - P(R_c)>_V = (2/5) * P_c = 0.4 * P_c.
                zone.pressurePascals = topPressurePascals + 0.4 * coreSelfPressure;
                deltaPressurePascals = coreSelfPressure;
            } else {
                const double midpointRadius = 0.5 * (zone.innerRadiusMeters + zone.outerRadiusMeters);
                const double midpointMass = enclosedMass[reverseIndex] + 0.5 * zoneMass;
                const double gravityMetersPerSecondSquared =
                    gravity::newtonianGravitationalConstantCubicMetersPerKilogramSecondSquared * midpointMass /
                    (midpointRadius * midpointRadius);
                deltaPressurePascals = zone.densityKilogramsPerCubicMeter * gravityMetersPerSecondSquared *
                                       (zone.outerRadiusMeters - zone.innerRadiusMeters);
                zone.pressurePascals = topPressurePascals + 0.5 * deltaPressurePascals;
            }
            topPressurePascals += deltaPressurePascals;
        }

        double nextRadiusCubed = 0.0;
        double maximumRelativeRadiusChange = 0.0;
        for (std::size_t zone = 0U; zone < zoneCount; ++zone) {
            auto& current = zones[zone];
            std::array<world::ComponentMass, 3> mixtureBuffer{};
            const std::size_t mixtureCount = fillCellMixture(
                mixtureBuffer, current.ironMassKilograms, current.silicateMassKilograms, current.sulfurMassKilograms);
            const std::span<const world::ComponentMass> mixtureSpan{mixtureBuffer.data(), mixtureCount};

            std::expected<thermodynamics::ThermodynamicState, thermodynamics::ThermodynamicError> state =
                std::unexpected(thermodynamics::ThermodynamicError{thermodynamics::ThermodynamicFailure::invalidInput,
                                                                   "Uninitialized state"});
            if (zone == zoneCount - 1U) {
                current.temperatureKelvin = surfaceMeanTemperatureKelvin;
                state = thermodynamics::evaluateAtPressureAndTemperature(mixtureSpan, laws, current.pressurePascals,
                                                                         surfaceMeanTemperatureKelvin);
            } else {
                const auto isentropicState = thermodynamics::evaluateAtPressureAndEntropy(
                    mixtureSpan, laws, current.pressurePascals, zoneReferenceEntropies[zone]);
                if (isentropicState && isentropicState->temperatureKelvin >= 300.0 &&
                    isentropicState->temperatureKelvin <= 15000.0) {
                    current.temperatureKelvin = isentropicState->temperatureKelvin;
                    state = isentropicState;
                } else {
                    const double clampedTemperature =
                        isentropicState ? std::clamp(isentropicState->temperatureKelvin, 300.0, 15000.0) : 15000.0;
                    current.temperatureKelvin = clampedTemperature;
                    state = thermodynamics::evaluateAtPressureAndTemperature(mixtureSpan, laws, current.pressurePascals,
                                                                             clampedTemperature);
                }
            }
            if (!state) {
                return std::unexpected("1D hydrostatic EOS evaluation failed in zone " + std::to_string(zone) + ": " +
                                       state.error().reason);
            }
            current.densityKilogramsPerCubicMeter = state->densityKilogramsPerCubicMeter;
            current.internalEnergyJoules = state->internalEnergyJoules;

            const double previousOuter = current.outerRadiusMeters;
            current.innerRadiusMeters = std::cbrt(nextRadiusCubed);
            nextRadiusCubed += (3.0 * state->volumeCubicMeters) / (4.0 * std::numbers::pi);
            current.outerRadiusMeters = std::cbrt(nextRadiusCubed);
            if (previousOuter > 0.0) {
                maximumRelativeRadiusChange = std::max(
                    maximumRelativeRadiusChange, std::abs(current.outerRadiusMeters - previousOuter) / previousOuter);
            }
        }
        if (maximumRelativeRadiusChange < 1.0e-10) {
            break;
        }
    }

    return zones;
}

void normalizeZeroMeanAndUnitPeak(std::vector<double>& samples, std::span<const double> solidAngles) noexcept {
    double weightedSum = 0.0;
    double totalWeight = 0.0;
    for (std::size_t index = 0U; index < samples.size(); ++index) {
        weightedSum += samples[index] * solidAngles[index];
        totalWeight += solidAngles[index];
    }
    const double mean = totalWeight > 0.0 ? (weightedSum / totalWeight) : 0.0;
    double peak = 0.0;
    for (double& value : samples) {
        value -= mean;
        peak = std::max(peak, std::abs(value));
    }
    if (peak > 1.0e-12) {
        const double inversePeak = 1.0 / peak;
        for (double& value : samples) {
            value *= inversePeak;
        }
    }
}

} // namespace

std::expected<void, std::string> validateInitializationConfiguration(
    const PlanetInitializationConfiguration& configuration) {
    if (configuration.subdivisionLevel < world::voronoiSphere::minimumPlanetarySubdivisionLevel ||
        configuration.subdivisionLevel > world::voronoiSphere::maximumPlanetarySubdivisionLevel) {
        return std::unexpected("Voronoi subdivision level must be between 1 and 7");
    }
    if (configuration.radialLayerCount < 2U || configuration.radialLayerCount > 32U) {
        return std::unexpected("Radial layer count must be between 2 and 32");
    }
    if (!std::isfinite(configuration.massKilograms) || !(configuration.massKilograms >= 1.0e21) ||
        !(configuration.massKilograms <= 1.0e26)) {
        return std::unexpected("Planetary mass must be finite and within terrestrial bounds");
    }
    if (!std::isfinite(configuration.ironMassFraction) || !std::isfinite(configuration.silicateMassFraction) ||
        !std::isfinite(configuration.sulfurMassFraction) || !(configuration.ironMassFraction > 0.01) ||
        !(configuration.silicateMassFraction > 0.01) || configuration.sulfurMassFraction < 0.0 ||
        configuration.sulfurMassFraction > 0.05 ||
        std::abs(
            (configuration.ironMassFraction + configuration.silicateMassFraction + configuration.sulfurMassFraction) -
            1.0) > 1.0e-9) {
        return std::unexpected("Iron, silicate, and sulfur mass fractions must be valid and sum to 1");
    }
    if (!std::isfinite(configuration.potentialTemperatureKelvin) ||
        !(configuration.potentialTemperatureKelvin >= 400.0) || !(configuration.potentialTemperatureKelvin <= 6000.0)) {
        return std::unexpected("Potential temperature must lie between 400 K and 6000 K");
    }
    if (!std::isfinite(configuration.mixingAmplitude) || configuration.mixingAmplitude < 0.0 ||
        configuration.mixingAmplitude > 1.0) {
        return std::unexpected("Mixing amplitude must lie in [0, 1]");
    }
    return {};
}

std::expected<InitializedPlanet, std::string> initializePlanet(const PlanetInitializationConfiguration& configuration,
                                                               std::stop_token cancellation,
                                                               core::WorkQueue* workQueue) {
    if (auto valid = validateInitializationConfiguration(configuration); !valid) {
        return std::unexpected(std::move(valid.error()));
    }
    if (cancellation.stop_requested()) {
        return std::unexpected("Planet initialization cancelled");
    }

    const auto laws = thermodynamics::defaultComponentLaws();
    if (auto validCatalog = thermodynamics::validateClosedComponentLawCatalog(laws); !validCatalog) {
        return std::unexpected("Invalid material catalog: " + validCatalog.error().reason);
    }
    auto zonesResult = solveOneDimensionalHydrostaticProfile(configuration, laws);
    if (!zonesResult) {
        return std::unexpected(std::move(zonesResult.error()));
    }
    const auto& zones = *zonesResult;
    const double meanSurfaceRadiusMeters = zones.back().outerRadiusMeters;
    const double coreInnerRadiusMeters = zones[0].outerRadiusMeters;

    auto grid = world::voronoiSphere::acquireSharedVoronoiSphereGridForSubdivisionLevel(configuration.subdivisionLevel,
                                                                                        meanSurfaceRadiusMeters);
    if (!grid || grid->totalCellCount == 0U) {
        return std::unexpected("Failed to construct Voronoi sphere grid");
    }

    const std::uint32_t columnCount = grid->totalCellCount;
    const std::uint32_t radialLayerCount = configuration.radialLayerCount;
    const std::size_t totalCells = world::totalColumnCellCount(columnCount, radialLayerCount);
    const bool includeSulfur = configuration.sulfurMassFraction > 0.0;
    const std::size_t componentsPerCell = includeSulfur ? 3U : 2U;

    double totalSolidAngle = 0.0;
    for (double solidAngle : grid->cellSolidAnglesSteradians) {
        totalSolidAngle += solidAngle;
    }

    // Build radially-tilted zero-mean seeded 3D thermal and compositional heterogeneity across Voronoi columns
    // (2 coherent mantle depth anchors plus an independent shallow magma-ocean realization so deep mantle convection
    // stays vertically coherent while the Year-0 surface is not a vertical Xerox copy of deep downwellings; Deng et
    // al. 2019; Elkins-Tanton 2008).
    const std::size_t shellColumnCount = static_cast<std::size_t>(columnCount) * radialLayerCount;
    std::vector<double> shellThermalPattern(shellColumnCount, 0.0);
    std::vector<double> shellCompositionPattern(shellColumnCount, 0.0);
    if (configuration.mixingAmplitude > 0.0) {
        const auto upperMantleThermal = detail::SeededSphericalField::build(configuration.seed, 1U);
        const auto lowerMantleThermal = detail::SeededSphericalField::build(configuration.seed, 3U);
        const auto surfaceMagmaThermal = detail::SeededSphericalField::build(configuration.seed, 5U);
        const auto upperMantleComposition = detail::SeededSphericalField::build(configuration.seed, 2U);
        const auto lowerMantleComposition = detail::SeededSphericalField::build(configuration.seed, 4U);
        std::vector<double> lowerThermalSamples(columnCount, 0.0);
        std::vector<double> upperThermalSamples(columnCount, 0.0);
        std::vector<double> surfaceThermalSamples(columnCount, 0.0);
        std::vector<double> lowerCompositionSamples(columnCount, 0.0);
        std::vector<double> upperCompositionSamples(columnCount, 0.0);
        for (std::uint32_t column = 0U; column < columnCount; ++column) {
            const auto& direction = grid->cellDirections[column];
            lowerThermalSamples[column] = lowerMantleThermal.evaluate(direction);
            upperThermalSamples[column] = upperMantleThermal.evaluate(direction);
            surfaceThermalSamples[column] = surfaceMagmaThermal.evaluate(direction);
            lowerCompositionSamples[column] = lowerMantleComposition.evaluate(direction);
            upperCompositionSamples[column] = upperMantleComposition.evaluate(direction);
        }
        std::vector<double> layerThermal(columnCount, 0.0);
        std::vector<double> layerComposition(columnCount, 0.0);
        const std::uint32_t interiorLayerSpan = radialLayerCount > 2U ? (radialLayerCount - 2U) : 1U;
        for (std::uint32_t layer = 0U; layer < radialLayerCount; ++layer) {
            const bool isSurfaceLayer = (layer + 1U == radialLayerCount);
            const double mantleFraction =
                std::clamp(static_cast<double>(layer) / static_cast<double>(interiorLayerSpan), 0.0, 1.0);
            const double mantleWeight = mantleFraction * mantleFraction * (3.0 - 2.0 * mantleFraction);
            for (std::uint32_t column = 0U; column < columnCount; ++column) {
                const double interiorThermal =
                    (1.0 - mantleWeight) * lowerThermalSamples[column] + mantleWeight * upperThermalSamples[column];
                layerThermal[column] = isSurfaceLayer
                                           ? (0.75 * upperThermalSamples[column] + 0.25 * surfaceThermalSamples[column])
                                           : interiorThermal;
                layerComposition[column] = (1.0 - mantleWeight) * lowerCompositionSamples[column] +
                                           mantleWeight * upperCompositionSamples[column];
            }
            normalizeZeroMeanAndUnitPeak(layerThermal, grid->cellSolidAnglesSteradians);
            normalizeZeroMeanAndUnitPeak(layerComposition, grid->cellSolidAnglesSteradians);
            for (std::uint32_t column = 0U; column < columnCount; ++column) {
                const std::size_t flatIndex = static_cast<std::size_t>(column) * radialLayerCount + layer;
                shellThermalPattern[flatIndex] = layerThermal[column];
                shellCompositionPattern[flatIndex] = layerComposition[column];
            }
        }
    }

    world::MaterialFields fields{};
    fields.revision = 1U;
    fields.grid = grid;
    fields.radialLayerCount = radialLayerCount;
    fields.coreInnerRadiusMeters = coreInnerRadiusMeters;
    fields.surfaceRadiusMeters.resize(columnCount, meanSurfaceRadiusMeters);
    fields.columnIndexByCell.resize(totalCells, 0U);
    fields.layerIndexByCell.resize(totalCells, 0U);
    fields.innerRadiusMeters.resize(totalCells, 0.0);
    fields.outerRadiusMeters.resize(totalCells, 0.0);
    fields.volumeCubicMeters.resize(totalCells, 0.0);
    fields.centroidMeters.resize(totalCells, {});
    fields.internalEnergyJoules.resize(totalCells, 0.0);
    fields.momentumKilogramMetersPerSecond.resize(totalCells, {});
    fields.componentOffsets.resize(totalCells + 1U, 0U);
    fields.components.resize(totalCells * componentsPerCell);

    // Cell 0: central spherical inner core ball.
    fields.columnIndexByCell[0] = world::centralCoreColumnSentinel;
    fields.layerIndexByCell[0] = 0U;
    fields.innerRadiusMeters[0] = 0.0;
    fields.outerRadiusMeters[0] = coreInnerRadiusMeters;
    fields.volumeCubicMeters[0] = world::centralCoreVolumeCubicMeters(coreInnerRadiusMeters);
    fields.centroidMeters[0] = {0.0, 0.0, 0.0};
    fields.internalEnergyJoules[0] = zones[0].internalEnergyJoules;
    fields.componentOffsets[0] = 0U;
    fields.components[0] = {thermodynamics::ironComponent, zones[0].ironMassKilograms};
    fields.components[1] = {thermodynamics::forsteriteComponent, zones[0].silicateMassKilograms};
    if (includeSulfur) {
        fields.components[2] = {thermodynamics::sulfurComponent, zones[0].sulfurMassKilograms};
    }

    // Precompute exact per-shell iron, silicate, and sulfur distributions conserving total mass per species.
    std::vector<double> shellIronMass(static_cast<std::size_t>(columnCount) * radialLayerCount, 0.0);
    std::vector<double> shellSilicateMass(static_cast<std::size_t>(columnCount) * radialLayerCount, 0.0);
    std::vector<double> shellSulfurMass(static_cast<std::size_t>(columnCount) * radialLayerCount, 0.0);
    for (std::uint32_t layer = 0U; layer < radialLayerCount; ++layer) {
        const auto& zone = zones[layer + 1U];
        const double depthFactor = static_cast<double>(layer + 1U) / static_cast<double>(radialLayerCount);
        const double compositionSwing = std::clamp(configuration.mixingAmplitude * 0.75 * depthFactor, 0.0, 0.45);
        double ironSum = 0.0;
        double silicateSum = 0.0;
        double sulfurSum = 0.0;
        for (std::uint32_t column = 0U; column < columnCount; ++column) {
            const double share = grid->cellSolidAnglesSteradians[column] / totalSolidAngle;
            const std::size_t flatIndex = static_cast<std::size_t>(column) * radialLayerCount + layer;
            const double variation = compositionSwing * shellCompositionPattern[flatIndex];
            const double rawIron = zone.ironMassKilograms * share * (1.0 + variation);
            const double rawSilicate = zone.silicateMassKilograms * share * (1.0 - variation * 0.5);
            const double rawSulfur = zone.sulfurMassKilograms * share * (1.0 - variation * 0.5);
            shellIronMass[flatIndex] = rawIron;
            shellSilicateMass[flatIndex] = rawSilicate;
            shellSulfurMass[flatIndex] = rawSulfur;
            ironSum += rawIron;
            silicateSum += rawSilicate;
            sulfurSum += rawSulfur;
        }
        const double ironCorrection = zone.ironMassKilograms / ironSum;
        const double silicateCorrection = zone.silicateMassKilograms / silicateSum;
        const double sulfurCorrection =
            (includeSulfur && sulfurSum > 0.0) ? (zone.sulfurMassKilograms / sulfurSum) : 0.0;
        for (std::uint32_t column = 0U; column < columnCount; ++column) {
            const std::size_t flatIndex = static_cast<std::size_t>(column) * radialLayerCount + layer;
            shellIronMass[flatIndex] *= ironCorrection;
            shellSilicateMass[flatIndex] *= silicateCorrection;
            shellSulfurMass[flatIndex] *= sulfurCorrection;
        }
    }

    // Scale lateral thermal heterogeneity linearly with mixingAmplitude around the hydrostatic profile.
    // Turbulent low-viscosity liquid magma oceans (T_surface > solidus; Solomatov 2007; Elkins-Tanton 2008) homogenize
    // Year-0 surface thermal swings (~1.56x) so the magma ocean cools smoothly without freezing isolated giant islands
    // while preserving monotone dt-convergence across lockup, whereas solid-state Archean initializations
    // (T_surface < solidus) preserve full solid-state convective lateral contrast (~3.0x). Linear in mixingAmplitude.
    const double surfaceZoneTemperatureKelvin = zones.back().temperatureKelvin;
    const double surfaceZonePressurePascals = zones.back().pressurePascals;
    const auto* silicateEquation =
        thermodynamics::findMaterialEquationOfState(laws, thermodynamics::forsteriteComponent);
    const double surfaceZoneLiquidFraction =
        silicateEquation != nullptr
            ? thermodynamics::liquidMassFraction(
                  surfaceZoneTemperatureKelvin,
                  thermodynamics::solidusTemperatureKelvin(*silicateEquation, surfaceZonePressurePascals),
                  thermodynamics::liquidusTemperatureKelvin(*silicateEquation, surfaceZonePressurePascals))
            : 0.0;
    const double surfaceThermalGain = 3.0 - 1.50 * std::clamp(surfaceZoneLiquidFraction, 0.0, 1.0);
    const double surfaceThermalAmplitudeKelvin =
        std::min(configuration.mixingAmplitude * configuration.potentialTemperatureKelvin * surfaceThermalGain,
                 configuration.potentialTemperatureKelvin * 0.65);
    const double interiorThermalAmplitudeKelvin =
        std::min(configuration.mixingAmplitude * configuration.potentialTemperatureKelvin * 1.22,
                 configuration.potentialTemperatureKelvin * 0.36);

    std::vector<thermodynamics::ThermodynamicState> materialStates;
    materialStates.reserve(totalCells);
    {
        auto coreState =
            thermodynamics::recoverFromVolumeAndEnergy(std::span{fields.components.data(), componentsPerCell}, laws,
                                                       fields.volumeCubicMeters[0], fields.internalEnergyJoules[0]);
        if (!coreState) {
            return std::unexpected("Central core thermodynamic recovery failed: " + coreState.error().reason);
        }
        materialStates.push_back(std::move(*coreState));
    }

    for (std::uint32_t column = 0U; column < columnCount; ++column) {
        if (cancellation.stop_requested()) {
            return std::unexpected("Planet initialization cancelled");
        }
        const double solidAngle = grid->cellSolidAnglesSteradians[column];
        const auto& direction = grid->cellDirections[column];
        double runningRadius = coreInnerRadiusMeters;
        double runningRadiusCubed = coreInnerRadiusMeters * coreInnerRadiusMeters * coreInnerRadiusMeters;

        for (std::uint32_t layer = 0U; layer < radialLayerCount; ++layer) {
            const std::uint32_t cellIndex = world::columnCellIndex(column, layer, radialLayerCount);
            const std::size_t flatIndex = static_cast<std::size_t>(column) * radialLayerCount + layer;
            const auto& zone = zones[layer + 1U];

            const double ironMass = shellIronMass[flatIndex];
            const double silicateMass = shellSilicateMass[flatIndex];
            const double sulfurMass = shellSulfurMass[flatIndex];
            const double depthRatio = static_cast<double>(layer + 1U) / static_cast<double>(radialLayerCount);
            const double thermalDelta =
                (layer == radialLayerCount - 1U)
                    ? (surfaceThermalAmplitudeKelvin * shellThermalPattern[flatIndex])
                    : (interiorThermalAmplitudeKelvin * depthRatio * depthRatio * shellThermalPattern[flatIndex]);
            const double cellTemperature = std::clamp(zone.temperatureKelvin + thermalDelta, 350.0, 15000.0);

            std::array<world::ComponentMass, 3> mixtureBuffer{};
            const std::size_t mixtureCount = fillCellMixture(mixtureBuffer, ironMass, silicateMass, sulfurMass);
            auto state = thermodynamics::evaluateAtPressureAndTemperature(std::span{mixtureBuffer.data(), mixtureCount},
                                                                          laws, zone.pressurePascals, cellTemperature);
            if (!state) {
                return std::unexpected("Column EOS evaluation failed: " + state.error().reason);
            }

            const double innerRadius = runningRadius;
            runningRadiusCubed += (3.0 * state->volumeCubicMeters) / solidAngle;
            const double outerRadius = std::cbrt(runningRadiusCubed);
            const double exactVolume = world::columnCellVolumeCubicMeters(solidAngle, innerRadius, outerRadius);
            const double centroidRadius = world::columnCellCentroidRadiusMeters(innerRadius, outerRadius);

            fields.columnIndexByCell[cellIndex] = column;
            fields.layerIndexByCell[cellIndex] = layer;
            fields.innerRadiusMeters[cellIndex] = innerRadius;
            fields.outerRadiusMeters[cellIndex] = outerRadius;
            fields.volumeCubicMeters[cellIndex] = exactVolume;
            fields.centroidMeters[cellIndex] = core::scaleVector(direction, centroidRadius);
            fields.internalEnergyJoules[cellIndex] = state->internalEnergyJoules;
            const std::size_t componentBase = static_cast<std::size_t>(cellIndex) * componentsPerCell;
            fields.componentOffsets[cellIndex] = componentBase;
            for (std::size_t speciesIndex = 0U; speciesIndex < componentsPerCell; ++speciesIndex) {
                fields.components[componentBase + speciesIndex] = mixtureBuffer[speciesIndex];
            }

            state->volumeCubicMeters = exactVolume;
            state->densityKilogramsPerCubicMeter = (ironMass + silicateMass + sulfurMass) / exactVolume;
            materialStates.push_back(std::move(*state));
            runningRadius = outerRadius;
        }
        fields.surfaceRadiusMeters[column] = runningRadius;
    }
    fields.componentOffsets[totalCells] = totalCells * componentsPerCell;

    auto matter = world::makeMatterView(std::move(fields));
    if (!matter) {
        return std::unexpected("Failed to validate Voronoi planet matter: " + matter.error());
    }
    auto gravityField = gravity::assembleGravityField((*matter)->fields);
    if (!gravityField) {
        return std::unexpected("Failed to assemble planet gravity field: " + gravityField.error());
    }
    auto mechanics = gravity::gravityMechanicsWithDiagnostics(*gravityField, cancellation, workQueue);
    if (!mechanics) {
        return std::unexpected("Failed to integrate planet gravity: " + mechanics.error().reason);
    }

    world::CompensatedSum ironTotal{};
    world::CompensatedSum silicateTotal{};
    world::CompensatedSum sulfurTotal{};
    for (std::size_t cell = 0U; cell < totalCells; ++cell) {
        for (const auto& entry : world::componentsAt(*(*matter)->fields, cell)) {
            const auto* equation = thermodynamics::findMaterialEquationOfState(laws, entry.component);
            if (equation == nullptr) {
                continue;
            }
            if (equation->conservedChemicalFamily == thermodynamics::metallicChemicalFamily) {
                world::accumulate(ironTotal, entry.kilograms);
            } else if (equation->conservedChemicalFamily == thermodynamics::silicateChemicalFamily) {
                world::accumulate(silicateTotal, entry.kilograms);
            } else if (equation->conservedChemicalFamily == thermodynamics::volatileChemicalFamily) {
                world::accumulate(sulfurTotal, entry.kilograms);
            }
        }
    }

    const double totalIron = world::combined(ironTotal);
    const double totalSilicate = world::combined(silicateTotal);
    const double totalSulfur = world::combined(sulfurTotal);
    const double referenceRadius = (*matter)->reference.meanSurfaceRadiusMeters;
    return InitializedPlanet{
        .matter = std::move(*matter),
        .material = std::move(materialStates),
        .mechanics = std::move(*mechanics),
        .totalMassKilograms = totalIron + totalSilicate + totalSulfur,
        .totalIronMassKilograms = totalIron,
        .totalSilicateMassKilograms = totalSilicate,
        .totalSulfurMassKilograms = totalSulfur,
        .surfaceRadiusMeters = referenceRadius,
        .centralPressurePascals = zones[0].pressurePascals,
        .centralTemperatureKelvin = zones[0].temperatureKelvin,
    };
}

} // namespace derivean::simulation::planetInitialization
