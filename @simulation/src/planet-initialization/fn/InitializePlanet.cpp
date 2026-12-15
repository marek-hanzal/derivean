// Cohesive 1D radial hydrostatic EOS fixed-point solver and conservative 3D Voronoi column initializer (461 lines).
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
#include "thermodynamics/fn/Mixture.hpp"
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
    double pressurePascals = 0.0;
    double temperatureKelvin = 0.0;
    double densityKilogramsPerCubicMeter = 0.0;
    double internalEnergyJoules = 0.0;
};

[[nodiscard]] std::vector<double> buildNormalizedRadialBoundaries(std::uint32_t radialLayerCount) {
    // Inner core occupies [0, 0.16 R], outer core [0.16, 0.54 R], mantle and thin surface lid [0.54, 1.0 R].
    std::vector<double> boundaries(static_cast<std::size_t>(radialLayerCount) + 2U, 0.0);
    boundaries[0] = 0.0;
    boundaries[1] = 0.16;
    if (radialLayerCount == 8U) {
        constexpr std::array<double, 8> standardShellOuterFractions{0.35, 0.54, 0.68, 0.80, 0.89, 0.95, 0.985, 1.0};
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

    std::vector<RadialZoneProfile> zones(zoneCount);
    double runningRadiusCubed = 0.0;
    for (std::size_t zone = 0U; zone < zoneCount; ++zone) {
        zones[zone].ironMassKilograms = totalIronKilograms * (ironWeights[zone] / ironWeightSum);
        zones[zone].silicateMassKilograms = totalSilicateKilograms * (silicateWeights[zone] / silicateWeightSum);
        const double approximateVolume =
            zones[zone].ironMassKilograms / thermodynamics::ironEquationOfState.referenceDensityKilogramsPerCubicMeter +
            zones[zone].silicateMassKilograms /
                thermodynamics::forsteriteEquationOfState.referenceDensityKilogramsPerCubicMeter;
        zones[zone].innerRadiusMeters = std::cbrt(runningRadiusCubed);
        runningRadiusCubed += (3.0 * approximateVolume) / (4.0 * std::numbers::pi);
        zones[zone].outerRadiusMeters = std::cbrt(runningRadiusCubed);
        zones[zone].densityKilogramsPerCubicMeter =
            (zones[zone].ironMassKilograms + zones[zone].silicateMassKilograms) / approximateVolume;
    }

    // Post-giant-impact adiabatic magma ocean with a shallow outer-shell radiative boundary drop
    // (Elkins-Tanton 2008; Zahnle et al. 2007; Tonks & Melosh 1993): at default potentialTemperatureKelvin = 2400 K,
    // Year-0 surface mean temperature is 2,040 K (~85-92% molten) while scaling linearly with potentialTemperature.
    constexpr double surfaceAdiabaticBoundaryFactor = 0.85;
    const double surfaceMeanTemperatureKelvin =
        std::clamp(configuration.potentialTemperatureKelvin * surfaceAdiabaticBoundaryFactor, 300.0, 15000.0);
    constexpr double adiabaticPressureSlopePerPascal = 6.2e-12;
    constexpr int maximumHydrostaticIterations = 18;

    for (int iteration = 0; iteration < maximumHydrostaticIterations; ++iteration) {
        std::vector<double> enclosedMass(zoneCount + 1U, 0.0);
        for (std::size_t zone = 0U; zone < zoneCount; ++zone) {
            enclosedMass[zone + 1U] =
                enclosedMass[zone] + zones[zone].ironMassKilograms + zones[zone].silicateMassKilograms;
        }

        double topPressurePascals = 0.0;
        for (std::size_t reverseIndex = zoneCount; reverseIndex-- > 0U;) {
            auto& zone = zones[reverseIndex];
            const double zoneMass = zone.ironMassKilograms + zone.silicateMassKilograms;
            double deltaPressurePascals = 0.0;
            if (reverseIndex == 0U) {
                const double rOuter = zone.outerRadiusMeters;
                const double coreSelfPressure =
                    (3.0 * gravity::newtonianGravitationalConstantCubicMetersPerKilogramSecondSquared * zoneMass *
                     zoneMass) /
                    (8.0 * std::numbers::pi * rOuter * rOuter * rOuter * rOuter);
                zone.pressurePascals = topPressurePascals + 0.6 * coreSelfPressure;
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
            const double adiabaticTemperature = configuration.potentialTemperatureKelvin *
                                                (1.0 + adiabaticPressureSlopePerPascal * current.pressurePascals);
            const double zoneTemperature = (zone == zoneCount - 1U) ? surfaceMeanTemperatureKelvin
                                                                    : std::clamp(adiabaticTemperature, 300.0, 15000.0);
            current.temperatureKelvin = zoneTemperature;

            const std::array<world::ComponentMass, 2> mixture{
                world::ComponentMass{thermodynamics::ironComponent, current.ironMassKilograms},
                world::ComponentMass{thermodynamics::forsteriteComponent, current.silicateMassKilograms},
            };
            const auto state = thermodynamics::evaluateAtPressureAndTemperature(mixture, laws, current.pressurePascals,
                                                                                zoneTemperature);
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
        configuration.subdivisionLevel > world::voronoiSphere::highDetailPlanetarySubdivisionLevel) {
        return std::unexpected("Voronoi subdivision level must be between 1 and 5");
    }
    if (configuration.radialLayerCount < 2U || configuration.radialLayerCount > 32U) {
        return std::unexpected("Radial layer count must be between 2 and 32");
    }
    if (!std::isfinite(configuration.massKilograms) || !(configuration.massKilograms >= 1.0e21) ||
        !(configuration.massKilograms <= 1.0e26)) {
        return std::unexpected("Planetary mass must be finite and within terrestrial bounds");
    }
    if (!std::isfinite(configuration.ironMassFraction) || !std::isfinite(configuration.silicateMassFraction) ||
        !(configuration.ironMassFraction > 0.01) || !(configuration.silicateMassFraction > 0.01) ||
        std::abs((configuration.ironMassFraction + configuration.silicateMassFraction) - 1.0) > 1.0e-9) {
        return std::unexpected("Iron and silicate mass fractions must be positive and sum to 1");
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

    const std::array<thermodynamics::ComponentLaw, 2> laws{thermodynamics::ironLaw(), thermodynamics::forsteriteLaw()};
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

    double totalSolidAngle = 0.0;
    for (double solidAngle : grid->cellSolidAnglesSteradians) {
        totalSolidAngle += solidAngle;
    }

    // Build smooth zero-mean seeded thermal and compositional patterns across Voronoi columns.
    std::vector<double> thermalPattern(columnCount, 0.0);
    std::vector<double> compositionPattern(columnCount, 0.0);
    if (configuration.mixingAmplitude > 0.0) {
        const auto thermalField = detail::SeededSphericalField::build(configuration.seed, 1U);
        const auto compositionField = detail::SeededSphericalField::build(configuration.seed, 2U);
        for (std::uint32_t column = 0U; column < columnCount; ++column) {
            const auto& direction = grid->cellDirections[column];
            thermalPattern[column] = thermalField.evaluate(direction);
            compositionPattern[column] = compositionField.evaluate(direction);
        }
        normalizeZeroMeanAndUnitPeak(thermalPattern, grid->cellSolidAnglesSteradians);
        normalizeZeroMeanAndUnitPeak(compositionPattern, grid->cellSolidAnglesSteradians);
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
    fields.components.resize(totalCells * 2U);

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

    // Precompute exact per-shell iron & silicate distributions conserving total mass per species.
    std::vector<double> shellIronMass(static_cast<std::size_t>(columnCount) * radialLayerCount, 0.0);
    std::vector<double> shellSilicateMass(static_cast<std::size_t>(columnCount) * radialLayerCount, 0.0);
    for (std::uint32_t layer = 0U; layer < radialLayerCount; ++layer) {
        const auto& zone = zones[layer + 1U];
        const double depthFactor = static_cast<double>(layer + 1U) / static_cast<double>(radialLayerCount);
        const double compositionSwing = std::clamp(configuration.mixingAmplitude * 0.75 * depthFactor, 0.0, 0.45);
        double ironSum = 0.0;
        double silicateSum = 0.0;
        for (std::uint32_t column = 0U; column < columnCount; ++column) {
            const double share = grid->cellSolidAnglesSteradians[column] / totalSolidAngle;
            const double variation = compositionSwing * compositionPattern[column];
            const std::size_t flatIndex = static_cast<std::size_t>(column) * radialLayerCount + layer;
            const double rawIron = zone.ironMassKilograms * share * (1.0 + variation);
            const double rawSilicate = zone.silicateMassKilograms * share * (1.0 - variation * 0.5);
            shellIronMass[flatIndex] = rawIron;
            shellSilicateMass[flatIndex] = rawSilicate;
            ironSum += rawIron;
            silicateSum += rawSilicate;
        }
        const double ironCorrection = zone.ironMassKilograms / ironSum;
        const double silicateCorrection = zone.silicateMassKilograms / silicateSum;
        for (std::uint32_t column = 0U; column < columnCount; ++column) {
            const std::size_t flatIndex = static_cast<std::size_t>(column) * radialLayerCount + layer;
            shellIronMass[flatIndex] *= ironCorrection;
            shellSilicateMass[flatIndex] *= silicateCorrection;
        }
    }

    // Scale lateral thermal heterogeneity linearly with mixingAmplitude around the hydrostatic profile.
    const double surfaceThermalAmplitudeKelvin =
        std::min(configuration.mixingAmplitude * configuration.potentialTemperatureKelvin * 3.0,
                 configuration.potentialTemperatureKelvin * 0.65);

    std::vector<thermodynamics::ThermodynamicState> materialStates;
    materialStates.reserve(totalCells);
    {
        const std::array<world::ComponentMass, 2> coreMixture{fields.components[0], fields.components[1]};
        auto coreState = thermodynamics::recoverFromVolumeAndEnergy(coreMixture, laws, fields.volumeCubicMeters[0],
                                                                    fields.internalEnergyJoules[0]);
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
            const double depthRatio = static_cast<double>(layer + 1U) / static_cast<double>(radialLayerCount);
            const double thermalDelta =
                (layer == radialLayerCount - 1U)
                    ? (surfaceThermalAmplitudeKelvin * thermalPattern[column])
                    : (surfaceThermalAmplitudeKelvin * 0.35 * depthRatio * depthRatio * thermalPattern[column]);
            const double cellTemperature = std::clamp(zone.temperatureKelvin + thermalDelta, 350.0, 15000.0);

            const std::array<world::ComponentMass, 2> mixture{
                world::ComponentMass{thermodynamics::ironComponent, ironMass},
                world::ComponentMass{thermodynamics::forsteriteComponent, silicateMass},
            };
            auto state =
                thermodynamics::evaluateAtPressureAndTemperature(mixture, laws, zone.pressurePascals, cellTemperature);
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
            fields.componentOffsets[cellIndex] = static_cast<std::size_t>(cellIndex) * 2U;
            fields.components[static_cast<std::size_t>(cellIndex) * 2U] = mixture[0];
            fields.components[static_cast<std::size_t>(cellIndex) * 2U + 1U] = mixture[1];

            state->volumeCubicMeters = exactVolume;
            state->densityKilogramsPerCubicMeter = (ironMass + silicateMass) / exactVolume;
            materialStates.push_back(std::move(*state));
            runningRadius = outerRadius;
        }
        fields.surfaceRadiusMeters[column] = runningRadius;
    }
    fields.componentOffsets[totalCells] = totalCells * 2U;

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
    for (std::size_t cell = 0U; cell < totalCells; ++cell) {
        for (const auto& entry : world::componentsAt(*(*matter)->fields, cell)) {
            if (entry.component == thermodynamics::ironComponent) {
                world::accumulate(ironTotal, entry.kilograms);
            } else if (entry.component == thermodynamics::forsteriteComponent) {
                world::accumulate(silicateTotal, entry.kilograms);
            }
        }
    }

    const double totalIron = world::combined(ironTotal);
    const double totalSilicate = world::combined(silicateTotal);
    const double referenceRadius = (*matter)->reference.meanSurfaceRadiusMeters;
    return InitializedPlanet{
        .matter = std::move(*matter),
        .material = std::move(materialStates),
        .mechanics = std::move(*mechanics),
        .totalMassKilograms = totalIron + totalSilicate,
        .totalIronMassKilograms = totalIron,
        .totalSilicateMassKilograms = totalSilicate,
        .surfaceRadiusMeters = referenceRadius,
        .centralPressurePascals = zones[0].pressurePascals,
        .centralTemperatureKelvin = zones[0].temperatureKelvin,
    };
}

} // namespace derivean::simulation::planetInitialization
