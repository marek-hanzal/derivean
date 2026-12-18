// Cohesive Phase 4G-6k-b cratonic keel contract tests (~400 lines): verifies same-depth 100 km P-T keel survival
// (fixing the K-2 ~270 km depth mismatch), Astra Experiment #3 (identical 30 km crust with vs without conserved 60 km
// harzburgite keel: Jordan isopycnic elevation, strain resistance, zero spurious keel conjuring, Zalesak FCT volume
// conservation + 1T == 4T bitwise parity, extraction formation, and thermal erosion).
#pragma once

#include "SimulationTestSupport.hpp"
#include "crustal-surface/FluxCorrectedAdvectionContractTests.hpp"

#include "chronology/constant/JulianTime.hpp"
#include "crustal-surface/constant/CratonicKeelConstants.hpp"
#include "crustal-surface/fn/AdvectCrustalStratigraphy.hpp"
#include "crustal-surface/fn/AdvectStratigraphyFluxCorrected.hpp"
#include "crustal-surface/fn/ApplyStratigraphicPetrology.hpp"
#include "crustal-surface/fn/BuildAdvectionStencil.hpp"
#include "crustal-surface/fn/CrustalStratigraphyHelpers.hpp"
#include "crustal-surface/fn/InitializeCrustalSurface.hpp"
#include "crustal-surface/fn/PopulateThinShellInputs.hpp"
#include "crustal-surface/fn/SolveViscoPlasticPlateMotion.hpp"
#include "matter/fn/ColumnGeometry.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "planet-initialization/fn/InitializePlanet.hpp"
#include "spherical-multigrid/fn/AcquireSphericalGridHierarchy.hpp"
#include "thermodynamics/constant/ComponentKeys.hpp"
#include "thermodynamics/fn/ComponentLaws.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <vector>

namespace derivean::simulation::test {

inline void checkCratonicKeelPhysicsAndAstraExperimentThree(int& failures) {
    planetInitialization::PlanetInitializationConfiguration planetConfiguration{};
    planetConfiguration.seed = 42U;
    planetConfiguration.subdivisionLevel = 2U;
    planetConfiguration.radialLayerCount = 8U;
    planetConfiguration.potentialTemperatureKelvin = 1650.0;
    auto initialized = planetInitialization::initializePlanet(planetConfiguration);
    requireSimulationCondition(failures, initialized.has_value(), "Cratonic keel contract fixture initializes");
    if (!initialized) {
        return;
    }

    const auto& fields = *initialized->matter->fields;
    const auto laws = thermodynamics::defaultComponentLaws();
    const auto lookup = crustalSurface::buildSpeciesPropertyLookup(laws);
    const std::uint32_t mantleLevel = fields.grid->subdivisionLevel;
    const std::uint32_t surfaceLevel = crustalSurface::computeCrustalSurfaceSubdivisionLevel(mantleLevel);
    const auto surfaceHierarchy = sphericalMultigrid::acquireSphericalGridHierarchy(surfaceLevel);
    const auto mapping = sphericalMultigrid::acquireMantleToSurfaceGridMapping(mantleLevel, surfaceLevel);
    requireSimulationCondition(failures, surfaceHierarchy && mapping && !surfaceHierarchy->gridsByLevel.empty(),
                               "Cratonic keel contract fixture acquires L=2 -> L=4 mapping");
    if (!surfaceHierarchy || !mapping || surfaceHierarchy->gridsByLevel.empty()) {
        return;
    }
    const auto& surfaceGrid = *surfaceHierarchy->gridsByLevel.back();
    const std::uint32_t columnCount = fields.grid->totalCellCount;
    const std::uint32_t cellCount = surfaceGrid.totalCellCount;
    const auto felsicKey = static_cast<std::uint8_t>(thermodynamics::felsicComponent);
    const auto basaltKey = static_cast<std::uint8_t>(thermodynamics::basaltComponent);

    const std::vector<double> coolSkins(columnCount, 260.0);
    auto baseSurface = crustalSurface::initializeCrustalSurface(fields, initialized->material, laws, coolSkins);
    requireSimulationCondition(failures, baseSurface.has_value(), "Cratonic keel surface initializes");
    if (!baseSurface) {
        return;
    }
    const double planetRadiusMeters = baseSurface->planetRadiusMeters;
    const double radiusSquared = planetRadiusMeters * planetRadiusMeters;

    const crustalSurface::CrustalSurfaceConfiguration surfaceConfiguration{};
    const std::vector<core::Vector3Double> zeroVelocities(columnCount, core::Vector3Double{0.0, 0.0, 0.0});
    const std::vector<double> upperViscosity(columnCount, 1.0e19);
    const std::vector<double> shearThickness(columnCount, 1.0e5);
    const std::vector<double> conductiveThickness(columnCount, 90000.0);
    const std::vector<double> columnYield(columnCount, 1.0e8);
    const std::vector<double> columnCreep(columnCount, 1.0e21);
    const std::vector<double> zeroMobility(columnCount, 0.0);
    const std::vector<double> zeroDynamicPressure(columnCount, 0.0);
    const crustalSurface::MantleColumnCouplingInputs mantleInputs{
        .basalVelocitiesMetersPerSecond = zeroVelocities,
        .upperMantleViscositiesPascalSeconds = upperViscosity,
        .basalShearThicknessesMeters = shearThickness,
        .conductiveCrustThicknessesMeters = conductiveThickness,
        .intactYieldStressPascals = columnYield,
        .lithosphereCreepViscositiesPascalSeconds = columnCreep,
        .surfaceFluidMobilityFactors = zeroMobility,
        .columnRadiatingSurfaceTemperaturesKelvin = coolSkins,
        .upperMantleDynamicPressurePascals = zeroDynamicPressure,
    };

    const auto setUpperRadialTemperatures = [&](double surfaceShellKelvin, double mantleShellKelvin) {
        auto adjustedStates = initialized->material;
        const std::uint32_t surfaceLayer = fields.radialLayerCount - 1U;
        const std::uint32_t mantleLayer = fields.radialLayerCount - 2U;
        for (std::uint32_t column = 0U; column < columnCount; ++column) {
            adjustedStates[world::columnCellIndex(column, surfaceLayer, fields.radialLayerCount)].temperatureKelvin =
                surfaceShellKelvin;
            adjustedStates[world::columnCellIndex(column, mantleLayer, fields.radialLayerCount)].temperatureKelvin =
                mantleShellKelvin;
        }
        return adjustedStates;
    };

    // 1. Same-depth 100 km P-T keel survival test:
    //    (a) Molten 100 km -> survival == 0.0 and zero yield boost;
    //    (b) Cooled 100 km with K-2 (~270 km) still at 3,200 K -> survival > 0.8 and full keel rigidity boost.
    {
        auto moltenStates = setUpperRadialTemperatures(2250.0, 3200.0);
        auto moltenSurface = *baseSurface;
        moltenSurface.layerThicknessMeters[crustalSurface::upperCrustLayerIndex].assign(cellCount, 30000.0F);
        moltenSurface.layerPrimarySpeciesKeys[crustalSurface::upperCrustLayerIndex].assign(cellCount, felsicKey);
        moltenSurface.depletedMantleKeelThicknessMeters.assign(cellCount, 60000.0F);
        moltenSurface.thermalLithosphereThicknessMeters.assign(cellCount, 4000.0F);
        moltenSurface.surfaceSkinTemperatureKelvin.assign(cellCount, 1400.0F);

        crustalSurface::ThinShellCellInputs moltenThinShell{};
        std::vector<double> temperatures;
        std::vector<double> densities;
        std::vector<double> dynamicTopography;
        std::vector<double> thermalLithosphere;
        std::vector<double> moltenSurvival;
        crustalSurface::populateThinShellInputs(surfaceGrid, *mapping, fields, moltenStates, lookup, mantleInputs,
                                                moltenSurface, surfaceConfiguration, moltenThinShell, temperatures,
                                                densities, dynamicTopography, thermalLithosphere, nullptr, nullptr,
                                                nullptr, nullptr, nullptr, nullptr, &moltenSurvival);
        const double maximumMoltenSurvival = *std::ranges::max_element(moltenSurvival);
        const double maximumMoltenLithosphere = *std::ranges::max_element(moltenThinShell.lithosphereThicknessMeters);
        requireSimulationCondition(
            failures, maximumMoltenSurvival == 0.0 && maximumMoltenLithosphere < 40000.0,
            "Same-depth P-T keel survival vanishes (0.0) when 100 km depth is molten (zero keel added to H_lith)");

        auto cooledStates = setUpperRadialTemperatures(1250.0, 3200.0);
        auto cooledSurface = *baseSurface;
        cooledSurface.layerThicknessMeters[crustalSurface::upperCrustLayerIndex].assign(cellCount, 30000.0F);
        cooledSurface.layerPrimarySpeciesKeys[crustalSurface::upperCrustLayerIndex].assign(cellCount, felsicKey);
        cooledSurface.depletedMantleKeelThicknessMeters.assign(cellCount, 60000.0F);
        cooledSurface.thermalLithosphereThicknessMeters.assign(cellCount, 90000.0F);
        cooledSurface.surfaceSkinTemperatureKelvin.assign(cellCount, 260.0F);
        auto undepletedCooledSurface = cooledSurface;
        undepletedCooledSurface.depletedMantleKeelThicknessMeters.assign(cellCount, 0.0F);

        crustalSurface::ThinShellCellInputs cooledThinShell{};
        crustalSurface::ThinShellCellInputs undepletedCooledThinShell{};
        std::vector<double> cooledSurvival;
        crustalSurface::populateThinShellInputs(surfaceGrid, *mapping, fields, cooledStates, lookup, mantleInputs,
                                                cooledSurface, surfaceConfiguration, cooledThinShell, temperatures,
                                                densities, dynamicTopography, thermalLithosphere, nullptr, nullptr,
                                                nullptr, nullptr, nullptr, nullptr, &cooledSurvival);
        crustalSurface::populateThinShellInputs(surfaceGrid, *mapping, fields, cooledStates, lookup, mantleInputs,
                                                undepletedCooledSurface, surfaceConfiguration,
                                                undepletedCooledThinShell, temperatures, densities, dynamicTopography,
                                                thermalLithosphere);
        const double minimumCooledSurvival = *std::ranges::min_element(cooledSurvival);
        const double minimumCooledYield = *std::ranges::min_element(cooledThinShell.intactYieldStressPascals);
        const double undepletedMeanYield = undepletedCooledThinShell.intactYieldStressPascals[0];
        const double minimumCooledLithosphere = *std::ranges::min_element(cooledThinShell.lithosphereThicknessMeters);
        const double minimumCooledCreep = *std::ranges::min_element(cooledThinShell.intactCreepViscosityPascalSeconds);
        const double cooledYieldForce = minimumCooledLithosphere * minimumCooledYield;
        const double undepletedYieldForce =
            undepletedCooledThinShell.lithosphereThicknessMeters[0] * undepletedMeanYield;
        const auto directKeelYieldProfile = crustalSurface::evaluateMechanicalLithosphereYieldProfile(
            cooledThinShell.lithosphereThicknessMeters[0], cooledThinShell.crustalThicknessMeters[0],
            cooledThinShell.crustalDensityKilogramsPerCubicMeter[0],
            cooledThinShell.upperMantleDensityKilogramsPerCubicMeter[0],
            cooledThinShell.surfaceGravityMetersPerSecondSquared[0],
            static_cast<double>(cooledSurface.surfaceSkinTemperatureKelvin[0]),
            2.0 * cooledThinShell.midLithosphereTemperatureKelvin[0] -
                static_cast<double>(cooledSurface.surfaceSkinTemperatureKelvin[0]),
            surfaceConfiguration.lithosphericPorePressureRatio, lookup.equations[felsicKey],
            lookup.equations[lookup.defaultMantleSpeciesKey], 1.0 - cooledThinShell.fluidMobilityFactors[0],
            60000.0 * (1.0 - cooledThinShell.fluidMobilityFactors[0]) * cooledSurvival[0]);
        const double directYieldRelativeError = std::abs(cooledThinShell.intactYieldStressPascals[0] -
                                                         directKeelYieldProfile.depthAveragedYieldStressPascals) /
                                                std::max(directKeelYieldProfile.depthAveragedYieldStressPascals, 1.0);
        if (currentTest.verbose) {
            std::printf("[CratonicKeel cooled] surv=%.3f H_lith=%.1f km yield=%.2f MPa (undep=%.2f MPa, ratio=%.2fx, "
                        "directErr=%.2e) forceRatio=%.2fx creep=%.2e\n",
                        minimumCooledSurvival, minimumCooledLithosphere * 1.0e-3, minimumCooledYield * 1.0e-6,
                        undepletedMeanYield * 1.0e-6, minimumCooledYield / std::max(undepletedMeanYield, 1.0),
                        directYieldRelativeError, cooledYieldForce / std::max(undepletedYieldForce, 1.0),
                        minimumCooledCreep);
        }
        requireSimulationCondition(
            failures,
            minimumCooledSurvival > 0.80 && minimumCooledLithosphere > 135000.0 &&
                minimumCooledYield > undepletedMeanYield && minimumCooledYield < 2.6 * undepletedMeanYield &&
                directYieldRelativeError < 0.02 && cooledYieldForce > 1.8 * undepletedYieldForce &&
                minimumCooledCreep > 1.5e22,
            "Same-depth P-T keel survival exceeds 0.80 at cooled 100 km even with K-2 (270 km) at 3,200 K, raising "
            "integrated yield force purely via [0, H_lith + H_keel] depth integration without 2.5x yield double-boost");
    }

    // 2. Astra Experiment #3: Identical 30 km felsic crust with conserved 60 km depleted harzburgite keel vs
    //    undepleted 0 m mantle (Jordan isopycnic elevation, strain resistance, zero spurious keel creation, Zalesak FCT
    //    conservation + 1T == 4T parity, extraction formation, and thermal erosion).
    {
        auto cooledStates = setUpperRadialTemperatures(1250.0, 3200.0);
        auto splitHemisphereSurface = *baseSurface;
        splitHemisphereSurface.layerThicknessMeters[crustalSurface::lowerCrustLayerIndex].assign(cellCount, 0.0F);
        splitHemisphereSurface.layerThicknessMeters[crustalSurface::upperCrustLayerIndex].assign(cellCount, 30000.0F);
        splitHemisphereSurface.layerPrimarySpeciesKeys[crustalSurface::upperCrustLayerIndex].assign(cellCount,
                                                                                                    felsicKey);
        splitHemisphereSurface.thermalLithosphereThicknessMeters.assign(cellCount, 90000.0F);
        splitHemisphereSurface.surfaceSkinTemperatureKelvin.assign(cellCount, 260.0F);
        splitHemisphereSurface.depletedMantleKeelThicknessMeters.assign(cellCount, 0.0F);
        for (std::uint32_t cell = 0U; cell < cellCount; ++cell) {
            if (surfaceGrid.cellDirections[cell].coordinateZ > 0.0) {
                splitHemisphereSurface.depletedMantleKeelThicknessMeters[cell] = 60000.0F;
            }
        }

        crustalSurface::ThinShellCellInputs splitThinShell{};
        std::vector<double> temperatures;
        std::vector<double> densities;
        std::vector<double> dynamicTopography;
        std::vector<double> thermalLithosphere;
        std::vector<double> mantleDynamicMeters;
        std::vector<double> thermalSubsidencePerMeter;
        std::vector<double> keelUpliftPerMeter;
        crustalSurface::populateThinShellInputs(surfaceGrid, *mapping, fields, cooledStates, lookup, mantleInputs,
                                                splitHemisphereSurface, surfaceConfiguration, splitThinShell,
                                                temperatures, densities, dynamicTopography, thermalLithosphere, nullptr,
                                                nullptr, &mantleDynamicMeters, &thermalSubsidencePerMeter, nullptr,
                                                nullptr, nullptr, &keelUpliftPerMeter);
        crustalSurface::refreshCrustalAiryElevations(surfaceGrid, lookup, densities, dynamicTopography,
                                                     splitHemisphereSurface);

        std::vector<double> composedDynamicTopography;
        crustalSurface::composeZeroMeanDynamicTopographyMeters(
            surfaceGrid, mantleDynamicMeters, thermalSubsidencePerMeter,
            splitHemisphereSurface.thermalLithosphereThicknessMeters, 6U, composedDynamicTopography, nullptr,
            keelUpliftPerMeter, splitHemisphereSurface.depletedMantleKeelThicknessMeters);
        auto composedSurface = splitHemisphereSurface;
        crustalSurface::refreshCrustalAiryElevations(surfaceGrid, lookup, densities, composedDynamicTopography,
                                                     composedSurface);

        double northElevationSum = 0.0;
        double southElevationSum = 0.0;
        double composedNorthSum = 0.0;
        double composedSouthSum = 0.0;
        std::size_t northCount = 0U;
        std::size_t southCount = 0U;
        for (std::uint32_t cell = 0U; cell < cellCount; ++cell) {
            const double coordinateZ = surfaceGrid.cellDirections[cell].coordinateZ;
            if (coordinateZ > 0.35) {
                northElevationSum += static_cast<double>(splitHemisphereSurface.surfaceElevationMeters[cell]);
                composedNorthSum += static_cast<double>(composedSurface.surfaceElevationMeters[cell]);
                ++northCount;
            } else if (coordinateZ < -0.35) {
                southElevationSum += static_cast<double>(splitHemisphereSurface.surfaceElevationMeters[cell]);
                composedSouthSum += static_cast<double>(composedSurface.surfaceElevationMeters[cell]);
                ++southCount;
            }
        }
        const double jordanElevationDeltaMeters = (northElevationSum / static_cast<double>(northCount)) -
                                                  (southElevationSum / static_cast<double>(southCount));
        const double composedJordanDeltaMeters =
            (composedNorthSum / static_cast<double>(northCount)) - (composedSouthSum / static_cast<double>(southCount));
        requireSimulationCondition(
            failures, jordanElevationDeltaMeters > 500.0 && composedJordanDeltaMeters > 500.0,
            "Astra Experiment #3: conserved 60 km depleted keel adds > +500 m Jordan isopycnic elevation over "
            "identical undepleted 30 km crust");

        // Identical driving shear stress: depleted 60 km keel resists with strictly lower strain rate.
        std::vector<core::Vector3Double> shearedBasalVelocities(columnCount, core::Vector3Double{0.0, 0.0, 0.0});
        const double shearSpeedMetersPerSecond = 0.06 / chronology::secondsPerJulianYear;
        for (std::uint32_t column = 0U; column < columnCount; ++column) {
            const double coordinateZ = fields.grid->cellDirections[column].coordinateZ;
            const double zonalShear = shearSpeedMetersPerSecond * (2.0 * coordinateZ);
            shearedBasalVelocities[column] = core::scaleVector(fields.grid->cellEastTangents[column], zonalShear);
        }
        auto shearedMantleInputs = mantleInputs;
        shearedMantleInputs.basalVelocitiesMetersPerSecond = shearedBasalVelocities;
        const auto runPlateStrainForKeel = [&](float keelThicknessMeters) {
            auto plateState = *baseSurface;
            plateState.layerThicknessMeters[crustalSurface::upperCrustLayerIndex].assign(cellCount, 30000.0F);
            plateState.layerPrimarySpeciesKeys[crustalSurface::upperCrustLayerIndex].assign(cellCount, felsicKey);
            plateState.depletedMantleKeelThicknessMeters.assign(cellCount, keelThicknessMeters);
            plateState.thermalLithosphereThicknessMeters.assign(cellCount, 90000.0F);
            plateState.surfaceSkinTemperatureKelvin.assign(cellCount, 260.0F);
            crustalSurface::ThinShellCellInputs thinShell{};
            crustalSurface::populateThinShellInputs(surfaceGrid, *mapping, fields, cooledStates, lookup,
                                                    shearedMantleInputs, plateState, surfaceConfiguration, thinShell,
                                                    temperatures, densities, dynamicTopography, thermalLithosphere);
            const auto solved = crustalSurface::solveViscoPlasticPlateMotion(
                surfaceGrid, thinShell, 1.0e6 * chronology::secondsPerJulianYear, surfaceConfiguration, plateState);
            double meanStrain = 0.0;
            if (solved) {
                for (float strainRate : plateState.strainRateInvariantPerSecond) {
                    meanStrain += static_cast<double>(strainRate);
                }
                meanStrain /= static_cast<double>(cellCount);
            }
            return std::pair<bool, double>{solved.has_value(), meanStrain};
        };
        const auto [undepletedSolved, undepletedMeanStrain] = runPlateStrainForKeel(0.0F);
        const auto [depletedSolved, depletedMeanStrain] = runPlateStrainForKeel(60000.0F);
        requireSimulationCondition(
            failures,
            undepletedSolved && depletedSolved && undepletedMeanStrain > 0.0 &&
                depletedMeanStrain < 0.75 * undepletedMeanStrain,
            "Astra Experiment #3: conserved 60 km depleted keel resists identical shear stress with strictly lower "
            "strain rate than identical undepleted 30 km crust");

        // Advection checks: undepleted crust creates 0.0 m spurious keel; depleted keel conserves volume < 1e-13 with
        // 1T == 4T bitwise parity; extraction adds 3.5x keel for felsic (0.0 for basalt); thermal erosion follows tau.
        const double angularSpeedRadiansPerSecond = 0.05 / (planetRadiusMeters * chronology::secondsPerJulianYear);
        const core::Vector3Double rotationAxis{0.0, angularSpeedRadiansPerSecond, 0.0};
        const double advectionDurationSeconds = 2.0e6 * chronology::secondsPerJulianYear;
        const std::vector<double> gravity(cellCount, 9.81);
        const std::vector<double> lithosphere(cellCount, 90000.0);
        const std::vector<double> asthenosphereViscosity(cellCount, 1.0e19);
        const std::vector<double> mantleTemperature(cellCount, 1200.0);
        const std::vector<double> mantleDensity(cellCount, 3300.0);
        const std::vector<double> zeroDynamic(cellCount, 0.0);
        const std::vector<double> unitThermalSurvival(cellCount, 1.0);
        double maximumRelativeDivergence = 0.0;
        const std::vector<double> exactRigidRotationEdgeNormalSpeeds = detail::buildExactRigidRotationEdgeNormalSpeeds(
            surfaceGrid, planetRadiusMeters, rotationAxis, maximumRelativeDivergence);
        const crustalSurface::StratigraphyEvolutionInputs advectionInputs{
            .surfaceGravityMetersPerSecondSquared = gravity,
            .lithosphereThicknessMeters = lithosphere,
            .asthenosphereViscosityPascalSeconds = asthenosphereViscosity,
            .upperMantleTemperatureKelvin = mantleTemperature,
            .upperMantleDensityKilogramsPerCubicMeter = mantleDensity,
            .dynamicTopographyMeters = zeroDynamic,
            .localThermalKeelSurvivalFactors = unitThermalSurvival,
            .edgeNormalSpeedsMetersPerSecondOverride = exactRigidRotationEdgeNormalSpeeds,
        };

        auto undepletedAdvectState = *baseSurface;
        undepletedAdvectState.layerThicknessMeters[crustalSurface::lowerCrustLayerIndex].assign(cellCount, 0.0F);
        undepletedAdvectState.layerThicknessMeters[crustalSurface::upperCrustLayerIndex].assign(cellCount, 0.0F);
        undepletedAdvectState.layerPrimarySpeciesKeys[crustalSurface::upperCrustLayerIndex].assign(cellCount,
                                                                                                   felsicKey);
        undepletedAdvectState.depletedMantleKeelThicknessMeters.assign(cellCount, 0.0F);
        for (std::uint32_t cell = 0U; cell < cellCount; ++cell) {
            const core::Vector3Double velocity = core::computeCrossProduct(
                rotationAxis, core::scaleVector(surfaceGrid.cellDirections[cell], planetRadiusMeters));
            undepletedAdvectState.plateVelocityEastMetersPerSecond[cell] =
                static_cast<float>(core::computeDotProduct(velocity, surfaceGrid.cellEastTangents[cell]));
            undepletedAdvectState.plateVelocityNorthMetersPerSecond[cell] =
                static_cast<float>(core::computeDotProduct(velocity, surfaceGrid.cellNorthTangents[cell]));
            if (surfaceGrid.cellDirections[cell].coordinateZ > 0.5) {
                undepletedAdvectState.layerThicknessMeters[crustalSurface::upperCrustLayerIndex][cell] = 30000.0F;
            }
        }
        static_cast<void>(crustalSurface::evolveCrustalStratigraphy(surfaceGrid, *mapping, lookup, advectionInputs,
                                                                    advectionDurationSeconds, surfaceConfiguration,
                                                                    undepletedAdvectState));
        const float maximumSpuriousKeel =
            *std::ranges::max_element(undepletedAdvectState.depletedMantleKeelThicknessMeters);
        requireSimulationCondition(failures, maximumSpuriousKeel == 0.0F,
                                   "Advecting undepleted 30 km crust across cells creates exact 0.0 m spurious keel");

        auto keelAdvectSingle = undepletedAdvectState;
        for (std::uint32_t cell = 0U; cell < cellCount; ++cell) {
            keelAdvectSingle.depletedMantleKeelThicknessMeters[cell] =
                surfaceGrid.cellDirections[cell].coordinateZ > 0.5 ? 60000.0F : 0.0F;
        }
        auto keelAdvectFour = keelAdvectSingle;
        const auto computeKeelVolume = [&](const std::vector<float>& keelMeters) {
            world::CompensatedSum sum{};
            for (std::uint32_t cell = 0U; cell < cellCount; ++cell) {
                world::accumulate(sum, radiusSquared * surfaceGrid.cellSolidAnglesSteradians[cell] *
                                           static_cast<double>(keelMeters[cell]));
            }
            return world::combined(sum);
        };
        const double keelVolumeBefore = computeKeelVolume(keelAdvectSingle.depletedMantleKeelThicknessMeters);
        core::WorkQueue fourThreadQueue{4U};
        const auto singleAdvectSummary = crustalSurface::evolveCrustalStratigraphy(
            surfaceGrid, *mapping, lookup, advectionInputs, advectionDurationSeconds, surfaceConfiguration,
            keelAdvectSingle, nullptr);
        const auto fourAdvectSummary = crustalSurface::evolveCrustalStratigraphy(
            surfaceGrid, *mapping, lookup, advectionInputs, advectionDurationSeconds, surfaceConfiguration,
            keelAdvectFour, &fourThreadQueue);
        const double keelVolumeAfter = computeKeelVolume(keelAdvectSingle.depletedMantleKeelThicknessMeters);
        const double keelRelativeVolumeError =
            std::abs(keelVolumeAfter - keelVolumeBefore) / std::max(keelVolumeBefore, 1.0);
        const float minimumAdvectedKeel = *std::ranges::min_element(keelAdvectSingle.depletedMantleKeelThicknessMeters);
        const float maximumAdvectedKeel = *std::ranges::max_element(keelAdvectSingle.depletedMantleKeelThicknessMeters);
        requireSimulationCondition(
            failures,
            keelRelativeVolumeError < 1.0e-5 &&
                singleAdvectSummary.maximumAdvectionVolumeConservationRelativeError < 1.0e-13 &&
                fourAdvectSummary.maximumAdvectionVolumeConservationRelativeError < 1.0e-13 &&
                minimumAdvectedKeel >= 0.0F && maximumAdvectedKeel <= 60000.1F &&
                keelAdvectSingle.depletedMantleKeelThicknessMeters == keelAdvectFour.depletedMantleKeelThicknessMeters,
            "Zalesak FCT depleted keel advection preserves < 1e-13 pre-float and < 1e-5 post-float volume "
            "conservation, zero overshoot, and 1T == 4T bitwise parity");

        // F03: Depleted harzburgite mantle keel grows STRICTLY from mantle peridotite partial melting with exact
        // ((1 - F) / F) * (rho_prod / rho_res) thickness ratio and Schutt & Lesher (2006) 30 kg/m^3 density deficit.
        // Intracrustal basalt -> felsic anatexis (both via ApplyStratigraphicPetrology and non-peridotite increments)
        // produces exact 0.0 m new mantle keel!
        auto anatexisKeelState = *baseSurface;
        anatexisKeelState.layerThicknessMeters[crustalSurface::lowerCrustLayerIndex].assign(cellCount, 35000.0F);
        anatexisKeelState.layerPrimarySpeciesKeys[crustalSurface::lowerCrustLayerIndex].assign(cellCount, basaltKey);
        anatexisKeelState.layerThicknessMeters[crustalSurface::upperCrustLayerIndex].assign(cellCount, 0.0F);
        anatexisKeelState.depletedMantleKeelThicknessMeters.assign(cellCount, 0.0F);
        anatexisKeelState.surfaceSkinTemperatureKelvin.assign(cellCount, 300.0F);
        const std::vector<double> anatexisLithosphere(cellCount, 36000.0);
        const std::vector<double> anatexisHotMantle(cellCount, 1750.0);
        const crustalSurface::StratigraphyEvolutionInputs anatexisKeelInputs{
            .surfaceGravityMetersPerSecondSquared = gravity,
            .lithosphereThicknessMeters = anatexisLithosphere,
            .asthenosphereViscosityPascalSeconds = asthenosphereViscosity,
            .upperMantleTemperatureKelvin = anatexisHotMantle,
            .upperMantleDensityKilogramsPerCubicMeter = mantleDensity,
            .dynamicTopographyMeters = zeroDynamic,
        };
        (void)crustalSurface::applyStratigraphicMetamorphismAndAnatexis(
            surfaceGrid, lookup, anatexisKeelInputs, 1.0e6 * chronology::secondsPerJulianYear, anatexisKeelState);
        const float anatexisProducedFelsic =
            *std::ranges::max_element(anatexisKeelState.layerThicknessMeters[crustalSurface::upperCrustLayerIndex]);
        const float anatexisSpuriousKeel =
            *std::ranges::max_element(anatexisKeelState.depletedMantleKeelThicknessMeters);

        auto formationState = *baseSurface;
        formationState.depletedMantleKeelThicknessMeters.assign(cellCount, 0.0F);
        const double columnArea = radiusSquared * fields.grid->cellSolidAnglesSteradians[0];
        const double basaltDensity = crustalSurface::speciesReferenceDensity(lookup, basaltKey);
        const double felsicDensity = crustalSurface::speciesReferenceDensity(lookup, felsicKey);
        const std::vector<crustalSurface::ColumnCrustDifferentiationIncrement> extractionIncrements{
            // Intracrustal felsic remelting (fromMantlePeridotiteMelting == false) -> must form 0.0 m keel!
            crustalSurface::ColumnCrustDifferentiationIncrement{
                .mantleColumnIndex = 0U,
                .targetLayerIndex = crustalSurface::upperCrustLayerIndex,
                .productSpeciesKey = felsicKey,
                .productVolumeCubicMeters = 4000.0 * columnArea,
                .productReferenceDensityKilogramsPerCubicMeter = felsicDensity,
                .fromMantlePeridotiteMelting = false,
            },
            // Mantle peridotite partial melting (fromMantlePeridotiteMelting == true) -> exact (1-F)/F *
            // rho_prod/rho_res!
            crustalSurface::ColumnCrustDifferentiationIncrement{
                .mantleColumnIndex = 1U,
                .targetLayerIndex = crustalSurface::lowerCrustLayerIndex,
                .productSpeciesKey = basaltKey,
                .productVolumeCubicMeters = 4000.0 * columnArea,
                .productReferenceDensityKilogramsPerCubicMeter = basaltDensity,
                .fromMantlePeridotiteMelting = true,
            },
        };
        auto extractionInputs = advectionInputs;
        extractionInputs.columnDifferentiatedCrustIncrements = extractionIncrements;
        static_cast<void>(crustalSurface::depositNewlyDifferentiatedColumnCrust(surfaceGrid, *mapping, extractionInputs,
                                                                                formationState, nullptr, &lookup));
        const double formedKeelVolume = computeKeelVolume(formationState.depletedMantleKeelThicknessMeters);
        const double residueDensity = lookup.defaultMantleDensityKilogramsPerCubicMeter -
                                      crustalSurface::depletedHarzburgiteDensityDeficitKilogramsPerCubicMeter;
        const double expectedRatio = crustalSurface::computeDepletedKeelResidueThicknessRatio(
            basaltDensity, residueDensity, crustalSurface::depletedKeelReferenceMeltExtractionFraction);
        const double expectedFormedKeelVolume = expectedRatio * (4000.0 * columnArea);
        const double formationRelativeError =
            std::abs(formedKeelVolume - expectedFormedKeelVolume) / expectedFormedKeelVolume;

        auto erosionState = *baseSurface;
        erosionState.depletedMantleKeelThicknessMeters.assign(cellCount, 60000.0F);
        const std::vector<double> zeroThermalSurvival(cellCount, 0.0);
        auto erosionInputs = advectionInputs;
        erosionInputs.localThermalKeelSurvivalFactors = zeroThermalSurvival;
        erosionInputs.edgeNormalSpeedsMetersPerSecondOverride = {};
        static_cast<void>(crustalSurface::evolveCrustalStratigraphy(
            surfaceGrid, *mapping, lookup, erosionInputs, crustalSurface::depletedKeelThermalErosionTimescaleSeconds,
            surfaceConfiguration, erosionState));
        const double expectedErodedMeters = 60000.0 * std::exp(-1.0);
        const double observedErodedMeters = static_cast<double>(erosionState.depletedMantleKeelThicknessMeters[0]);
        requireSimulationCondition(
            failures,
            anatexisProducedFelsic > 100.0F && anatexisSpuriousKeel == 0.0F && formationRelativeError < 1.0e-5 &&
                std::abs(crustalSurface::depletedHarzburgiteDensityDeficitKilogramsPerCubicMeter - 30.0) < 1.0e-12 &&
                std::abs(observedErodedMeters - expectedErodedMeters) / expectedErodedMeters < 1.0e-3,
            "F03: intracrustal basalt->felsic anatexis produces 0.0 m mantle keel, mantle peridotite extraction forms "
            "exact ((1-F)/F)*(rho_prod/rho_res) keel with Schutt & Lesher 30 kg/m^3 density deficit, and thermal "
            "erosion follows 20 Myr timescale");
    }

    // 3. Astra M1 + M2: Exact material-interface quadrature continuity across +-1 cm shifts of both Moho (including
    //    0.999 * H_lith) and cratonic keel boundary across all 8 legacy mantle slice midpoints, plus exact separation
    //    of Andersonian Mohr-Coulomb brittle asymmetry from 1:1:1 isotropic ductile creep.
    {
        const auto* basaltEquation = lookup.equations[basaltKey];
        const auto* mantleEquation = lookup.equations[lookup.defaultMantleSpeciesKey];
        double maximumKeelStepJump = 0.0;
        const double referenceLithosphereMeters = 100'000.0;
        const double referenceCrustMeters = 24'000.0;
        const double mantleSectionMeters = referenceLithosphereMeters - referenceCrustMeters;
        for (int sliceIndex = 0; sliceIndex < 8; ++sliceIndex) {
            const double midpointFromBase = (static_cast<double>(sliceIndex) + 0.5) * (mantleSectionMeters / 8.0);
            const auto beforeProfile = crustalSurface::evaluateMechanicalLithosphereYieldProfile(
                referenceLithosphereMeters - 0.01, referenceCrustMeters, 2950.0, 3300.0, 9.81, 270.0, 1550.0, 0.85,
                basaltEquation, mantleEquation, 1.0, midpointFromBase - 0.01, 1.0e-15);
            const auto afterProfile = crustalSurface::evaluateMechanicalLithosphereYieldProfile(
                referenceLithosphereMeters + 0.01, referenceCrustMeters, 2950.0, 3300.0, 9.81, 270.0, 1550.0, 0.85,
                basaltEquation, mantleEquation, 1.0, midpointFromBase + 0.01, 1.0e-15);
            const double relativeJump =
                std::abs(afterProfile.depthAveragedYieldStressPascals - beforeProfile.depthAveragedYieldStressPascals) /
                std::max(beforeProfile.depthAveragedYieldStressPascals, 1.0);
            maximumKeelStepJump = std::max(maximumKeelStepJump, relativeJump);
        }
        const auto crustBelowNineNineNine = crustalSurface::evaluateMechanicalLithosphereYieldProfile(
            100'000.0, 99'850.0, 2950.0, 3300.0, 9.81, 270.0, 1550.0, 0.85, basaltEquation, mantleEquation, 1.0, 0.0,
            1.0e-15);
        const auto crustAboveNineNineNine = crustalSurface::evaluateMechanicalLithosphereYieldProfile(
            100'000.0, 99'950.0, 2950.0, 3300.0, 9.81, 270.0, 1550.0, 0.85, basaltEquation, mantleEquation, 1.0, 0.0,
            1.0e-15);
        const double mohoJumpNearBase = std::abs(crustAboveNineNineNine.depthAveragedYieldStressPascals -
                                                 crustBelowNineNineNine.depthAveragedYieldStressPascals) /
                                        std::max(crustBelowNineNineNine.depthAveragedYieldStressPascals, 1.0);

        // M2: Purely ductile hot column (1600 K, eps_ref = 1e-18) must be strictly 1:1:1 isotropic across thrust,
        // strike-slip, and normal faulting, while cold brittle column follows exact Anderson (1905) ratios.
        const auto hotDuctileProfile = crustalSurface::evaluateMechanicalLithosphereYieldProfile(
            100'000.0, 24'000.0, 2950.0, 3300.0, 9.81, 1600.0, 1600.0, 0.85, basaltEquation, mantleEquation, 1.0, 0.0,
            1.0e-18);
        const double ductileThrustVsNormalRelativeError =
            std::abs(hotDuctileProfile.thrustYieldStressPascals - hotDuctileProfile.normalYieldStressPascals) /
            std::max(hotDuctileProfile.strikeSlipYieldStressPascals, 1.0);

        const auto coldBrittleProfile = crustalSurface::evaluateMechanicalLithosphereYieldProfile(
            40'000.0, 40'000.0, 2950.0, 3300.0, 9.81, 270.0, 420.0, 0.85, basaltEquation, basaltEquation, 1.0, 0.0,
            1.0e-15);
        const double expectedNormalToThrust =
            crustalSurface::computeAndersonNormalToThrustYieldRatio(coldBrittleProfile.surfaceFrictionCoefficient);
        const double expectedStrikeSlipToThrust =
            crustalSurface::computeAndersonStrikeSlipToThrustYieldRatio(coldBrittleProfile.surfaceFrictionCoefficient);
        const double observedNormalToThrust =
            coldBrittleProfile.normalYieldStressPascals / coldBrittleProfile.thrustYieldStressPascals;
        const double observedStrikeSlipToThrust =
            coldBrittleProfile.strikeSlipYieldStressPascals / coldBrittleProfile.thrustYieldStressPascals;

        requireSimulationCondition(
            failures,
            maximumKeelStepJump < 1.0e-4 && mohoJumpNearBase < 5.0e-3 && ductileThrustVsNormalRelativeError < 1.0e-12 &&
                std::abs(observedNormalToThrust - expectedNormalToThrust) < 1.0e-12 &&
                std::abs(observedStrikeSlipToThrust - expectedStrikeSlipToThrust) < 1.0e-12,
            "Astra M1 + M2: Material-partitioned yield quadrature is C^1 smooth (< 0.01% across +-1 cm keel shifts "
            "and zero 0.999*H jump), purely ductile columns are strictly 1:1:1 isotropic, and cold brittle columns "
            "satisfy exact Anderson (1905) Mohr-Coulomb ratios");
    }
}

} // namespace derivean::simulation::test
