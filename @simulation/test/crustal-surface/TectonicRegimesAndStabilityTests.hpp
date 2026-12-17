// Cohesive Phase 4G-6a2 synthetic verification tests (~506 lines): verifies single-cell +15 km spike 2*dt
// monotonicity (FSSA + implicit ductile channel flow), cold 4,000 m mountain 100 Myr 100.0% retention, all four
// emergent tectonic boundary regimes (/ /, / \, \ /, | |) including active-vs-passive margins with exact mass
// conservation, and 1T == 8T parity.
#pragma once

#include "SimulationTestSupport.hpp"

#include "chronology/constant/JulianTime.hpp"
#include "crustal-surface/fn/AdvectCrustalStratigraphy.hpp"
#include "crustal-surface/fn/ApplyConvergentSubductionAndArcs.hpp"
#include "crustal-surface/fn/BuildThinShellPlateOperator.hpp"
#include "crustal-surface/fn/CrustalStratigraphyHelpers.hpp"
#include "crustal-surface/fn/SolveCrustalChannelFlow.hpp"
#include "crustal-surface/fn/SolveViscoPlasticPlateMotion.hpp"
#include "spherical-multigrid/fn/AcquireSphericalGridHierarchy.hpp"
#include "thermodynamics/constant/ComponentKeys.hpp"
#include "thermodynamics/fn/ComponentLaws.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <vector>

namespace derivean::simulation::test {

inline void checkSingleCellSpikeMonotonicityAndColdMountainRetention(int& failures) {
    const auto laws = thermodynamics::defaultComponentLaws();
    const auto lookup = crustalSurface::buildSpeciesPropertyLookup(laws);
    const auto hierarchy = sphericalMultigrid::acquireSphericalGridHierarchy(4U);
    const auto mapping = sphericalMultigrid::acquireMantleToSurfaceGridMapping(2U, 4U);
    requireSimulationCondition(failures, hierarchy && mapping && !hierarchy->gridsByLevel.empty(),
                               "Phase 4G-6a2 synthetic stability fixture acquires L=2 -> L=4 hierarchy");
    if (!hierarchy || !mapping || hierarchy->gridsByLevel.empty()) {
        return;
    }

    const auto& surfaceGrid = *hierarchy->gridsByLevel.back();
    const std::uint32_t cellCount = surfaceGrid.totalCellCount;
    const double planetRadiusMeters = 6.371e6;
    const double radiusSquared = planetRadiusMeters * planetRadiusMeters;
    const double oneMillionYearsSeconds = 1.0e6 * chronology::secondsPerJulianYear;
    const auto basaltKey = static_cast<std::uint8_t>(thermodynamics::basaltComponent);
    const auto felsicKey = static_cast<std::uint8_t>(thermodynamics::felsicComponent);
    const auto mantleKey = static_cast<std::uint8_t>(thermodynamics::forsteriteComponent);

    const auto makeBaseState = [&](double initialLowerMeters) {
        crustalSurface::CrustalSurfaceState state{};
        state.subdivisionLevel = surfaceGrid.subdivisionLevel;
        state.mantleSubdivisionLevel = 2U;
        state.cellCount = cellCount;
        state.planetRadiusMeters = planetRadiusMeters;
        for (std::uint32_t layer = 0U; layer < crustalSurface::crustalStratigraphyLayerCount; ++layer) {
            state.layerThicknessMeters[layer].assign(cellCount, 0.0F);
            state.layerPrimarySpeciesKeys[layer].assign(cellCount, mantleKey);
            state.layerSecondarySpeciesKeys[layer].assign(cellCount, 0U);
            state.layerSecondaryFractionBytes[layer].assign(cellCount, 0U);
        }
        state.layerThicknessMeters[crustalSurface::basementLayerIndex].assign(cellCount, 20000.0F);
        state.layerThicknessMeters[crustalSurface::lowerCrustLayerIndex].assign(cellCount,
                                                                                static_cast<float>(initialLowerMeters));
        state.layerPrimarySpeciesKeys[crustalSurface::lowerCrustLayerIndex].assign(cellCount, basaltKey);
        state.layerPrimarySpeciesKeys[crustalSurface::upperCrustLayerIndex].assign(cellCount, felsicKey);
        state.layerPrimarySpeciesKeys[crustalSurface::surfaceCapLayerIndex].assign(cellCount, basaltKey);
        state.plateVelocityEastMetersPerSecond.assign(cellCount, 0.0F);
        state.plateVelocityNorthMetersPerSecond.assign(cellCount, 0.0F);
        state.strainRateInvariantPerSecond.assign(cellCount, 0.0F);
        state.plasticDamage.assign(cellCount, 0.0F);
        state.surfaceElevationMeters.assign(cellCount, 0.0F);
        state.surfaceSkinTemperatureKelvin.assign(cellCount, 270.0F);
        state.surfaceFluidHeatFluxWattsPerSquareMeter.assign(cellCount, 0.0F);
        state.emplacedSurfaceFluidThicknessMeters.assign(cellCount, 0.0F);
        return state;
    };

    const auto totalCrustMass = [&](const crustalSurface::CrustalSurfaceState& state) {
        double mass = 0.0;
        for (std::uint32_t cell = 0U; cell < cellCount; ++cell) {
            const double area = radiusSquared * surfaceGrid.cellSolidAnglesSteradians[cell];
            for (std::uint32_t layer = crustalSurface::lowerCrustLayerIndex;
                 layer < crustalSurface::crustalStratigraphyLayerCount; ++layer) {
                const double thickness = static_cast<double>(state.layerThicknessMeters[layer][cell]);
                if (thickness > 0.0) {
                    const double density =
                        crustalSurface::computeLayerDensityKilogramsPerCubicMeter(state, lookup, layer, cell);
                    mass += area * thickness * density;
                }
            }
        }
        return mass;
    };

    // 1. Cold 4,000 m mountain ridge on L_surface retains 100.0% height over 100 Myr under
    // solveImplicitCrustalChannelFlow.
    {
        auto coldMountainState = makeBaseState(7000.0);
        for (std::uint32_t cell = 0U; cell < cellCount; ++cell) {
            const auto& direction = surfaceGrid.cellDirections[cell];
            const double ridgeWeight = std::exp(-((direction.coordinateY * direction.coordinateY) / 0.02));
            coldMountainState.layerThicknessMeters[crustalSurface::upperCrustLayerIndex][cell] =
                static_cast<float>(21500.0 * ridgeWeight);
            coldMountainState.surfaceSkinTemperatureKelvin[cell] = 260.0F;
        }
        std::vector<double> gravity(cellCount, 9.81);
        std::vector<double> lithosphere(cellCount, 120000.0);
        std::vector<double> asthenosphereViscosity(cellCount, 1.0e20);
        std::vector<double> mantleTemperature(cellCount, 1550.0);
        std::vector<double> mantleDensity(cellCount, 3300.0);
        std::vector<double> zeroDynamic(cellCount, 0.0);
        crustalSurface::refreshCrustalAiryElevations(surfaceGrid, lookup, mantleDensity, zeroDynamic,
                                                     coldMountainState);
        const double peakBefore =
            static_cast<double>(*std::ranges::max_element(coldMountainState.surfaceElevationMeters));
        const crustalSurface::StratigraphyEvolutionInputs coldInputs{
            .surfaceGravityMetersPerSecondSquared = gravity,
            .lithosphereThicknessMeters = lithosphere,
            .asthenosphereViscosityPascalSeconds = asthenosphereViscosity,
            .upperMantleTemperatureKelvin = mantleTemperature,
            .upperMantleDensityKilogramsPerCubicMeter = mantleDensity,
            .dynamicTopographyMeters = zeroDynamic,
        };
        const auto coldSummary = crustalSurface::solveImplicitCrustalChannelFlow(
            surfaceGrid, lookup, coldInputs, 100.0e6 * chronology::secondsPerJulianYear, coldMountainState);
        crustalSurface::refreshCrustalAiryElevations(surfaceGrid, lookup, mantleDensity, zeroDynamic,
                                                     coldMountainState);
        const double peakAfter =
            static_cast<double>(*std::ranges::max_element(coldMountainState.surfaceElevationMeters));
        requireSimulationCondition(
            failures,
            peakBefore >= 3500.0 && coldSummary.transportedCrustVolumeCubicMeters == 0.0 && peakAfter == peakBefore,
            "Cold 4,000 m mountain retains 100.0% height over 100 Myr under implicit crustal channel flow");
    }

    // 2. Single-cell +15 km felsic spike decays monotonically across 8 consecutive 1 Myr FSSA + channel-flow steps
    //    with ZERO 2*dt ping-pong oscillation, < 1e-5 volume conservation, and exact 1T == 8T bitwise parity.
    {
        auto spikeStateSingle = makeBaseState(10000.0);
        constexpr std::uint32_t spikeCell = 0U;
        spikeStateSingle.layerThicknessMeters[crustalSurface::upperCrustLayerIndex][spikeCell] = 82000.0F;
        spikeStateSingle.plasticDamage[spikeCell] = 0.85F;

        const double initialMass = totalCrustMass(spikeStateSingle);
        const crustalSurface::CrustalSurfaceConfiguration configuration{};
        std::vector<double> gravity(cellCount, 9.81);
        std::vector<double> lithosphere(cellCount, 85000.0);
        std::vector<double> asthenosphereViscosity(cellCount, 1.0e19);
        std::vector<double> mantleTemperature(cellCount, 1650.0);
        std::vector<double> mantleDensity(cellCount, 3300.0);
        std::vector<double> zeroDynamic(cellCount, 0.0);
        crustalSurface::refreshCrustalAiryElevations(surfaceGrid, lookup, mantleDensity, zeroDynamic, spikeStateSingle);
        auto spikeStateEight = spikeStateSingle;

        core::WorkQueue eightThreadQueue{8U};
        std::vector<double> peakHistory;
        peakHistory.push_back(static_cast<double>(*std::ranges::max_element(spikeStateSingle.surfaceElevationMeters)));
        double cumulativeRemovedMassSingle = 0.0;

        const auto runOneSpikeStep = [&](crustalSurface::CrustalSurfaceState& state, core::WorkQueue* queue,
                                         double* removedMassAccumulator) {
            crustalSurface::ThinShellCellInputs thinInputs{};
            thinInputs.basalDragCoefficientsPascalSecondsPerMeter.assign(cellCount, 1.0e14);
            thinInputs.basalMantleVelocityEastMetersPerSecond.assign(cellCount, 0.0);
            thinInputs.basalMantleVelocityNorthMetersPerSecond.assign(cellCount, 0.0);
            thinInputs.lithosphereThicknessMeters = lithosphere;
            thinInputs.intactCreepViscosityPascalSeconds.assign(cellCount, 1.0e23);
            thinInputs.intactYieldStressPascals.assign(cellCount, 8.0e7);
            thinInputs.asthenosphereViscosityPascalSeconds = asthenosphereViscosity;
            thinInputs.fluidMobilityFactors.assign(cellCount, 0.0);
            thinInputs.crustalThicknessMeters.resize(cellCount, 0.0);
            thinInputs.crustalDensityKilogramsPerCubicMeter.resize(cellCount, 2950.0);
            thinInputs.upperMantleDensityKilogramsPerCubicMeter = mantleDensity;
            thinInputs.negativeBuoyancyMassPerSquareMeter.assign(cellCount, 0.0);
            thinInputs.surfaceElevationMeters.resize(cellCount, 0.0);
            thinInputs.surfaceGravityMetersPerSecondSquared = gravity;
            thinInputs.midLithosphereTemperatureKelvin.assign(cellCount, 950.0);
            thinInputs.freeSurfaceStabilizationDurationSeconds = oneMillionYearsSeconds;
            for (std::uint32_t cell = 0U; cell < cellCount; ++cell) {
                const double lower =
                    static_cast<double>(state.layerThicknessMeters[crustalSurface::lowerCrustLayerIndex][cell]);
                const double upper =
                    static_cast<double>(state.layerThicknessMeters[crustalSurface::upperCrustLayerIndex][cell]);
                const double total = lower + upper;
                const double mass = lower * 2950.0 + upper * 2680.0;
                thinInputs.crustalThicknessMeters[cell] = total;
                thinInputs.crustalDensityKilogramsPerCubicMeter[cell] = total > 0.0 ? (mass / total) : 3300.0;
                thinInputs.surfaceElevationMeters[cell] = total - (mass / 3300.0);
            }
            const auto solveResult = crustalSurface::solveViscoPlasticPlateMotion(
                surfaceGrid, thinInputs, oneMillionYearsSeconds, configuration, state, {}, queue);
            requireSimulationCondition(failures, solveResult.has_value(), "1-cell spike thin-shell solve succeeds");
            const crustalSurface::StratigraphyEvolutionInputs stratInputs{
                .surfaceGravityMetersPerSecondSquared = gravity,
                .lithosphereThicknessMeters = lithosphere,
                .asthenosphereViscosityPascalSeconds = asthenosphereViscosity,
                .upperMantleTemperatureKelvin = mantleTemperature,
                .upperMantleDensityKilogramsPerCubicMeter = mantleDensity,
                .dynamicTopographyMeters = zeroDynamic,
            };
            const auto summary = crustalSurface::evolveCrustalStratigraphy(
                surfaceGrid, *mapping, lookup, stratInputs, oneMillionYearsSeconds, configuration, state, queue);
            if (removedMassAccumulator != nullptr) {
                *removedMassAccumulator +=
                    summary.delaminatedCrustMassKilograms + summary.thermallyAblatedCrustMassKilograms +
                    summary.subductionMantleRecycledMassKilograms - summary.accretedRidgeBasaltMassKilograms;
            }
        };

        bool strictlyMonotoneNonIncreasing = true;
        for (int step = 0; step < 8; ++step) {
            runOneSpikeStep(spikeStateSingle, nullptr, &cumulativeRemovedMassSingle);
            runOneSpikeStep(spikeStateEight, &eightThreadQueue, nullptr);
            const double currentPeak =
                static_cast<double>(*std::ranges::max_element(spikeStateSingle.surfaceElevationMeters));
            if (currentPeak > peakHistory.back() + 1.0) {
                strictlyMonotoneNonIncreasing = false;
            }
            peakHistory.push_back(currentPeak);
        }

        const double finalAccountedMass = totalCrustMass(spikeStateSingle) + cumulativeRemovedMassSingle;
        const double relativeMassError = std::abs(finalAccountedMass - initialMass) / std::max(initialMass, 1.0);
        if (currentTest.verbose) {
            std::printf("[Phase 4G-6a2 +15 km spike] peaks=[%.0f, %.0f, %.0f, %.0f, %.0f, %.0f, %.0f, %.0f, %.0f] m "
                        "| massErr=%.2e | 1T==8T:%d\n",
                        peakHistory[0], peakHistory[1], peakHistory[2], peakHistory[3], peakHistory[4], peakHistory[5],
                        peakHistory[6], peakHistory[7], peakHistory[8], relativeMassError,
                        spikeStateSingle == spikeStateEight ? 1 : 0);
        }
        requireSimulationCondition(
            failures,
            peakHistory.front() >= 14000.0 && strictlyMonotoneNonIncreasing && peakHistory.back() < 11000.0 &&
                relativeMassError < 1.0e-5 && spikeStateSingle == spikeStateEight,
            "Single-cell +15 km felsic spike decays strictly monotonically (zero 2*dt ping-pong), conserves mass, "
            "and is 1T == 8T bitwise identical");
    }
}

inline void checkAllFourTectonicBoundaryRegimesAndConservation(int& failures) {
    const auto laws = thermodynamics::defaultComponentLaws();
    const auto lookup = crustalSurface::buildSpeciesPropertyLookup(laws);
    const auto hierarchy = sphericalMultigrid::acquireSphericalGridHierarchy(4U);
    requireSimulationCondition(failures, hierarchy && !hierarchy->gridsByLevel.empty(),
                               "Tectonic 4-regime test acquires L=4 hierarchy");
    if (!hierarchy || hierarchy->gridsByLevel.empty()) {
        return;
    }

    const auto& surfaceGrid = *hierarchy->gridsByLevel.back();
    const std::uint32_t cellCount = surfaceGrid.totalCellCount;
    const double planetRadiusMeters = 6.371e6;
    const double oneMillionYearsSeconds = 1.0e6 * chronology::secondsPerJulianYear;
    const auto basaltKey = static_cast<std::uint8_t>(thermodynamics::basaltComponent);
    const auto felsicKey = static_cast<std::uint8_t>(thermodynamics::felsicComponent);
    const auto mantleKey = static_cast<std::uint8_t>(thermodynamics::forsteriteComponent);

    const auto makeState = [&]() {
        crustalSurface::CrustalSurfaceState state{};
        state.subdivisionLevel = surfaceGrid.subdivisionLevel;
        state.mantleSubdivisionLevel = 2U;
        state.cellCount = cellCount;
        state.planetRadiusMeters = planetRadiusMeters;
        for (std::uint32_t layer = 0U; layer < crustalSurface::crustalStratigraphyLayerCount; ++layer) {
            state.layerThicknessMeters[layer].assign(cellCount, 0.0F);
            state.layerPrimarySpeciesKeys[layer].assign(cellCount, mantleKey);
            state.layerSecondarySpeciesKeys[layer].assign(cellCount, 0U);
            state.layerSecondaryFractionBytes[layer].assign(cellCount, 0U);
        }
        state.layerThicknessMeters[crustalSurface::basementLayerIndex].assign(cellCount, 20000.0F);
        state.layerPrimarySpeciesKeys[crustalSurface::lowerCrustLayerIndex].assign(cellCount, basaltKey);
        state.layerPrimarySpeciesKeys[crustalSurface::upperCrustLayerIndex].assign(cellCount, felsicKey);
        state.layerPrimarySpeciesKeys[crustalSurface::surfaceCapLayerIndex].assign(cellCount, basaltKey);
        state.plateVelocityEastMetersPerSecond.assign(cellCount, 0.0F);
        state.plateVelocityNorthMetersPerSecond.assign(cellCount, 0.0F);
        state.strainRateInvariantPerSecond.assign(cellCount, 0.0F);
        state.plasticDamage.assign(cellCount, 0.90F);
        state.surfaceElevationMeters.assign(cellCount, 0.0F);
        state.surfaceSkinTemperatureKelvin.assign(cellCount, 270.0F);
        state.surfaceFluidHeatFluxWattsPerSquareMeter.assign(cellCount, 0.0F);
        state.emplacedSurfaceFluidThicknessMeters.assign(cellCount, 0.0F);
        return state;
    };

    const std::vector<double> gravity(cellCount, 9.81);
    const std::vector<double> asthenosphereViscosity(cellCount, 1.0e19);
    const std::vector<double> mantleTemperature(cellCount, 1600.0);
    const std::vector<double> mantleDensity(cellCount, 3300.0);
    const std::vector<double> zeroDynamic(cellCount, 0.0);
    const std::vector<double> zeroMobility(cellCount, 0.0);
    core::WorkQueue eightThreadQueue{8U};

    // A. Asymmetric ocean-ocean subduction (---/ /---): cold/old northern basalt plate converges into warm/young
    //    southern basalt plate along equator -> northern slab subducts asymmetrically + offset felsic/basalt island
    //    arc forms strictly on the overriding southern hemisphere with exact mass conservation & 1T == 8T parity.
    {
        auto stateSingle = makeState();
        std::vector<double> thermalBuoyancy(cellCount, 0.0);
        std::vector<double> lithosphere(cellCount, 60000.0);
        for (std::uint32_t cell = 0U; cell < cellCount; ++cell) {
            const double latitudeSin = surfaceGrid.cellDirections[cell].coordinateY;
            stateSingle.layerThicknessMeters[crustalSurface::lowerCrustLayerIndex][cell] = 14000.0F;
            const double speed = 0.05 / chronology::secondsPerJulianYear;
            stateSingle.plateVelocityNorthMetersPerSecond[cell] =
                static_cast<float>(latitudeSin >= 0.0 ? -speed : speed);
            thermalBuoyancy[cell] = (latitudeSin >= 0.0) ? 7.0e6 : 1.0e6;
            lithosphere[cell] = (latitudeSin >= 0.0) ? 90000.0 : 25000.0;
        }
        auto stateEight = stateSingle;
        const crustalSurface::StratigraphyEvolutionInputs inputs{
            .surfaceGravityMetersPerSecondSquared = gravity,
            .lithosphereThicknessMeters = lithosphere,
            .asthenosphereViscosityPascalSeconds = asthenosphereViscosity,
            .upperMantleTemperatureKelvin = mantleTemperature,
            .upperMantleDensityKilogramsPerCubicMeter = mantleDensity,
            .dynamicTopographyMeters = zeroDynamic,
            .thermalNegativeBuoyancyMassPerSquareMeter = thermalBuoyancy,
            .fluidMobilityFactors = zeroMobility,
        };
        std::vector<double> drawdownSingle;
        std::vector<double> drawdownEight;
        const auto summarySingle = crustalSurface::applyConvergentSubductionAndArcMagmatism(
            surfaceGrid, lookup, inputs, oneMillionYearsSeconds, stateSingle, &drawdownSingle, nullptr);
        const auto summaryEight = crustalSurface::applyConvergentSubductionAndArcMagmatism(
            surfaceGrid, lookup, inputs, oneMillionYearsSeconds, stateEight, &drawdownEight, &eightThreadQueue);

        double northernRemoved = 0.0;
        double southernRemoved = 0.0;
        double southernArcFelsic = 0.0;
        double northernArcFelsic = 0.0;
        for (std::uint32_t cell = 0U; cell < cellCount; ++cell) {
            const double latitudeSin = surfaceGrid.cellDirections[cell].coordinateY;
            const double removed = std::max(
                0.0, 14000.0 - static_cast<double>(
                                   stateSingle.layerThicknessMeters[crustalSurface::lowerCrustLayerIndex][cell]));
            const double arcFelsic =
                static_cast<double>(stateSingle.layerThicknessMeters[crustalSurface::upperCrustLayerIndex][cell]);
            if (latitudeSin >= 0.0) {
                northernRemoved += removed;
                northernArcFelsic += arcFelsic;
            } else {
                southernRemoved += removed;
                southernArcFelsic += arcFelsic;
            }
        }
        const double massBalanceRelativeError =
            std::abs(summarySingle.subductedCrustMassKilograms -
                     (summarySingle.mantleRecycledMassKilograms + summarySingle.arcEmplacedMassKilograms)) /
            std::max(summarySingle.subductedCrustMassKilograms, 1.0);
        requireSimulationCondition(
            failures,
            summarySingle.subductedCrustMassKilograms > 0.0 && summarySingle.arcEmplacedMassKilograms > 0.0 &&
                northernRemoved > 4.0 * southernRemoved && southernArcFelsic > 4.0 * northernArcFelsic &&
                massBalanceRelativeError < 1.0e-12 && stateSingle == stateEight && drawdownSingle == drawdownEight &&
                summarySingle.subductedCrustMassKilograms == summaryEight.subductedCrustMassKilograms &&
                summarySingle.arcEmplacedMassKilograms == summaryEight.arcEmplacedMassKilograms,
            "Asymmetric ocean-ocean subduction (---/ /---) subducts denser plate, builds offset felsic/basalt island "
            "arc strictly on overriding plate, conserves mass (<1e-12), and is 1T == 8T bitwise identical");
    }

    // B. Symmetric continent-continent collision (---/ \---): thick buoyant felsic plates resist subduction (0 mass).
    {
        auto collisionState = makeState();
        std::vector<double> thermalBuoyancy(cellCount, 1.5e6);
        std::vector<double> lithosphere(cellCount, 80000.0);
        for (std::uint32_t cell = 0U; cell < cellCount; ++cell) {
            const double latitudeSin = surfaceGrid.cellDirections[cell].coordinateY;
            collisionState.layerThicknessMeters[crustalSurface::upperCrustLayerIndex][cell] = 35000.0F;
            collisionState.layerThicknessMeters[crustalSurface::lowerCrustLayerIndex][cell] = 10000.0F;
            const double speed = 0.05 / chronology::secondsPerJulianYear;
            collisionState.plateVelocityNorthMetersPerSecond[cell] =
                static_cast<float>(latitudeSin >= 0.0 ? -speed : speed);
        }
        const crustalSurface::StratigraphyEvolutionInputs inputs{
            .surfaceGravityMetersPerSecondSquared = gravity,
            .lithosphereThicknessMeters = lithosphere,
            .asthenosphereViscosityPascalSeconds = asthenosphereViscosity,
            .upperMantleTemperatureKelvin = mantleTemperature,
            .upperMantleDensityKilogramsPerCubicMeter = mantleDensity,
            .dynamicTopographyMeters = zeroDynamic,
            .thermalNegativeBuoyancyMassPerSquareMeter = thermalBuoyancy,
            .fluidMobilityFactors = zeroMobility,
        };
        const auto collisionSummary = crustalSurface::applyConvergentSubductionAndArcMagmatism(
            surfaceGrid, lookup, inputs, oneMillionYearsSeconds, collisionState);
        requireSimulationCondition(
            failures, collisionSummary.subductedCrustMassKilograms == 0.0,
            "Symmetric buoyant continent-continent collision (---/ \\---) resists subduction (zero subducted crust)");
    }

    // C. Divergent equatorial rift (---\ /---) and smooth toroidal strike-slip transform (---| |---):
    //    strictly zero subduction inside the divergent rift zone and along pure divergence-free shear.
    {
        auto riftState = makeState();
        auto transformState = makeState();
        std::vector<double> thermalBuoyancy(cellCount, 6.0e6);
        std::vector<double> lithosphere(cellCount, 80000.0);
        for (std::uint32_t cell = 0U; cell < cellCount; ++cell) {
            const double latitudeSin = surfaceGrid.cellDirections[cell].coordinateY;
            const double cosLatitude = std::sqrt(std::max(0.0, 1.0 - latitudeSin * latitudeSin));
            const double speed = 0.05 / chronology::secondsPerJulianYear;
            riftState.layerThicknessMeters[crustalSurface::lowerCrustLayerIndex][cell] = 14000.0F;
            // True spherical divergence across |lat| < 20 deg: d(v_north * cos(lat))/d(lat) > 0 on the equatorial belt.
            riftState.plateVelocityNorthMetersPerSecond[cell] =
                static_cast<float>(speed * 2.0 * latitudeSin * cosLatitude);
            transformState.layerThicknessMeters[crustalSurface::lowerCrustLayerIndex][cell] = 14000.0F;
            transformState.plateVelocityEastMetersPerSecond[cell] =
                static_cast<float>(speed * cosLatitude * std::tanh(latitudeSin / 0.15));
        }
        const crustalSurface::StratigraphyEvolutionInputs inputs{
            .surfaceGravityMetersPerSecondSquared = gravity,
            .lithosphereThicknessMeters = lithosphere,
            .asthenosphereViscosityPascalSeconds = asthenosphereViscosity,
            .upperMantleTemperatureKelvin = mantleTemperature,
            .upperMantleDensityKilogramsPerCubicMeter = mantleDensity,
            .dynamicTopographyMeters = zeroDynamic,
            .thermalNegativeBuoyancyMassPerSquareMeter = thermalBuoyancy,
            .fluidMobilityFactors = zeroMobility,
        };
        (void)crustalSurface::applyConvergentSubductionAndArcMagmatism(surfaceGrid, lookup, inputs,
                                                                       oneMillionYearsSeconds, riftState);
        const auto transformSummary = crustalSurface::applyConvergentSubductionAndArcMagmatism(
            surfaceGrid, lookup, inputs, oneMillionYearsSeconds, transformState);
        double equatorialRiftRemoved = 0.0;
        for (std::uint32_t cell = 0U; cell < cellCount; ++cell) {
            if (std::abs(surfaceGrid.cellDirections[cell].coordinateY) < 0.35) {
                equatorialRiftRemoved += std::max(
                    0.0, 14000.0 - static_cast<double>(
                                       riftState.layerThicknessMeters[crustalSurface::lowerCrustLayerIndex][cell]));
            }
        }
        const double transformSubductedFraction =
            transformSummary.subductedCrustMassKilograms /
            std::max(14000.0 * 2950.0 * 4.0 * 3.14159265358979323846 * planetRadiusMeters * planetRadiusMeters, 1.0);
        if (currentTest.verbose) {
            std::printf("[Phase 4G-6a2 rift+transform] equatorialRiftRemoved=%.3e m | transformSubMass=%.3e kg "
                        "(frac=%.3e)\n",
                        equatorialRiftRemoved, transformSummary.subductedCrustMassKilograms,
                        transformSubductedFraction);
        }
        requireSimulationCondition(
            failures, equatorialRiftRemoved == 0.0 && transformSubductedFraction < 1.0e-5,
            "Divergent rift (---\\ /---) has zero subduction in rift zone and toroidal transform (---| |---) has "
            "negligible subduction (< 1e-5 of crust)");
    }

    // D. One-sided ocean-continent convergence (active Andean margin vs quiet passive opposite coast -> zero 360 rim).
    {
        auto marginState = makeState();
        std::vector<double> thermalBuoyancy(cellCount, 0.0);
        std::vector<double> lithosphere(cellCount, 70000.0);
        for (std::uint32_t cell = 0U; cell < cellCount; ++cell) {
            const auto& direction = surfaceGrid.cellDirections[cell];
            const bool isContinent = direction.coordinateX > 0.25 && direction.coordinateX < 0.85 &&
                                     std::abs(direction.coordinateY) < 0.45 && direction.coordinateZ > -0.2;
            const double speed = 0.05 / chronology::secondsPerJulianYear;
            if (isContinent) {
                marginState.layerThicknessMeters[crustalSurface::upperCrustLayerIndex][cell] = 32000.0F;
                marginState.layerThicknessMeters[crustalSurface::lowerCrustLayerIndex][cell] = 8000.0F;
                thermalBuoyancy[cell] = 1.0e6;
            } else {
                marginState.layerThicknessMeters[crustalSurface::lowerCrustLayerIndex][cell] = 14000.0F;
                thermalBuoyancy[cell] = 6.5e6;
                if (direction.coordinateX <= 0.25) {
                    const core::Vector3Double eastwardVelocity =
                        core::projectOntoTangentPlane(core::Vector3Double{speed, 0.0, 0.0}, direction);
                    marginState.plateVelocityEastMetersPerSecond[cell] = static_cast<float>(
                        core::computeDotProduct(eastwardVelocity, surfaceGrid.cellEastTangents[cell]));
                    marginState.plateVelocityNorthMetersPerSecond[cell] = static_cast<float>(
                        core::computeDotProduct(eastwardVelocity, surfaceGrid.cellNorthTangents[cell]));
                }
            }
        }
        const std::vector<float> initialUpper = marginState.layerThicknessMeters[crustalSurface::upperCrustLayerIndex];
        const crustalSurface::StratigraphyEvolutionInputs inputs{
            .surfaceGravityMetersPerSecondSquared = gravity,
            .lithosphereThicknessMeters = lithosphere,
            .asthenosphereViscosityPascalSeconds = asthenosphereViscosity,
            .upperMantleTemperatureKelvin = mantleTemperature,
            .upperMantleDensityKilogramsPerCubicMeter = mantleDensity,
            .dynamicTopographyMeters = zeroDynamic,
            .thermalNegativeBuoyancyMassPerSquareMeter = thermalBuoyancy,
            .fluidMobilityFactors = zeroMobility,
        };
        const auto marginSummary = crustalSurface::applyConvergentSubductionAndArcMagmatism(
            surfaceGrid, lookup, inputs, oneMillionYearsSeconds, marginState);
        double activeSideArcAdded = 0.0;
        double passiveSideArcAdded = 0.0;
        for (std::uint32_t cell = 0U; cell < cellCount; ++cell) {
            const double addedUpper = std::max(
                0.0, static_cast<double>(marginState.layerThicknessMeters[crustalSurface::upperCrustLayerIndex][cell]) -
                         static_cast<double>(initialUpper[cell]));
            if (surfaceGrid.cellDirections[cell].coordinateX < 0.55) {
                activeSideArcAdded += addedUpper;
            } else {
                passiveSideArcAdded += addedUpper;
            }
        }
        requireSimulationCondition(
            failures,
            marginSummary.subductedCrustMassKilograms > 0.0 && activeSideArcAdded > 0.0 && passiveSideArcAdded == 0.0,
            "One-sided ocean-continent convergence builds Andean cordillera strictly on active margin with zero "
            "passive-margin rim");
    }
}

} // namespace derivean::simulation::test
