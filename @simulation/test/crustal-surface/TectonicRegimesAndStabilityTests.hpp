// Cohesive Phase 4G-6a2/6h/6i synthetic verification tests (~860 lines): verifies single-cell +15 km spike 2*dt
// monotonicity (FSSA + implicit ductile channel flow), cold 4,000 m mountain 100 Myr 100.0% retention, extreme 225 km
// lower-crustal spike channel-flow stress convergence, all four emergent tectonic boundary regimes (/ /, / \, \ /, | |)
// including active-vs-passive margins with exact mass conservation, oceanic thermal-lid spinodal stability, and 1T ==
// 8T parity.
#pragma once

#include "SimulationTestSupport.hpp"

#include "chronology/constant/JulianTime.hpp"
#include "crustal-surface/fn/AdvectCrustalStratigraphy.hpp"
#include "crustal-surface/fn/ApplyConvergentSubductionAndArcs.hpp"
#include "crustal-surface/fn/BuildThinShellPlateOperator.hpp"
#include "crustal-surface/fn/CrustalStratigraphyHelpers.hpp"
#include "crustal-surface/fn/SolveCrustalChannelFlow.hpp"
#include "crustal-surface/fn/SolveViscoPlasticPlateMotion.hpp"
#include "crustal-surface/fn/StratigraphyMultiSpeciesInventory.hpp"
#include "matter/fn/MaterialTotals.hpp"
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
            peakBefore >= 3500.0 && !coldSummary.attemptedActiveStep &&
                coldSummary.transportedCrustVolumeCubicMeters == 0.0 && coldSummary.unconvergedSubstepCount == 0U &&
                peakAfter == peakBefore,
            "Cold 4,000 m mountain retains 100.0% height over 100 Myr under implicit crustal channel flow (inactive)");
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
            // Hydrated effective yield matching the former 0.15 * 8.0e7 Pa dry synthetic fixture input.
            thinInputs.intactYieldStressPascals.assign(cellCount, 1.2e7);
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

inline void checkOceanicThermalLidSpinodalStability(int& failures) {
    const auto laws = thermodynamics::defaultComponentLaws();
    const auto lookup = crustalSurface::buildSpeciesPropertyLookup(laws);
    const auto hierarchy = sphericalMultigrid::acquireSphericalGridHierarchy(4U);
    const auto mapping = sphericalMultigrid::acquireMantleToSurfaceGridMapping(2U, 4U);
    requireSimulationCondition(failures, hierarchy && mapping && !hierarchy->gridsByLevel.empty(),
                               "Spinodal stability contract acquires L=2 -> L=4 grid hierarchy");
    if (!hierarchy || !mapping || hierarchy->gridsByLevel.empty()) {
        return;
    }

    const auto& surfaceGrid = *hierarchy->gridsByLevel.back();
    const std::uint32_t cellCount = surfaceGrid.totalCellCount;
    constexpr double planetRadiusMeters = 6.371e6;
    const double oneMillionYearsSeconds = 1.0e6 * chronology::secondsPerJulianYear;
    const auto basaltKey = static_cast<std::uint8_t>(thermodynamics::basaltComponent);
    const auto mantleKey = static_cast<std::uint8_t>(thermodynamics::forsteriteComponent);
    const crustalSurface::CrustalSurfaceConfiguration configuration{};

    // 1. Linear spinodal stability: perturb H_th by -10 km (55 km -> 45 km) on an intact oceanic plate with 6 km
    //    basalt crust, realistic ~200 MPa intact Byerlee strength, and 1e18 Pa*s asthenosphere. Real Earth plate
    //    rigidity (1e5 ratio -> 1e23 Pa*s, 0.30 yield scale, lid-base decompression pressure) must heal/damp the
    //    perturbation rather than blowing open a 360-degree radial-outflow bubble.
    crustalSurface::CrustalSurfaceState plateState{};
    plateState.subdivisionLevel = surfaceGrid.subdivisionLevel;
    plateState.mantleSubdivisionLevel = 2U;
    plateState.cellCount = cellCount;
    plateState.planetRadiusMeters = planetRadiusMeters;
    for (std::uint32_t layer = 0U; layer < crustalSurface::crustalStratigraphyLayerCount; ++layer) {
        plateState.layerThicknessMeters[layer].assign(cellCount, 0.0F);
        plateState.layerPrimarySpeciesKeys[layer].assign(cellCount, mantleKey);
        plateState.layerSecondarySpeciesKeys[layer].assign(cellCount, 0U);
        plateState.layerSecondaryFractionBytes[layer].assign(cellCount, 0U);
    }
    plateState.layerThicknessMeters[crustalSurface::basementLayerIndex].assign(cellCount, 20000.0F);
    plateState.layerThicknessMeters[crustalSurface::lowerCrustLayerIndex].assign(cellCount, 6000.0F);
    plateState.layerPrimarySpeciesKeys[crustalSurface::lowerCrustLayerIndex].assign(cellCount, basaltKey);
    plateState.plateVelocityEastMetersPerSecond.assign(cellCount, 0.0F);
    plateState.plateVelocityNorthMetersPerSecond.assign(cellCount, 0.0F);
    plateState.strainRateInvariantPerSecond.assign(cellCount, 0.0F);
    plateState.plasticDamage.assign(cellCount, 0.0F);
    plateState.surfaceElevationMeters.assign(cellCount, 0.0F);
    plateState.surfaceSkinTemperatureKelvin.assign(cellCount, 260.0F);
    plateState.surfaceFluidHeatFluxWattsPerSquareMeter.assign(cellCount, 0.0F);
    plateState.emplacedSurfaceFluidThicknessMeters.assign(cellCount, 0.0F);
    plateState.thermalLithosphereThicknessMeters.assign(cellCount, 55000.0F);

    constexpr double baseThermalThicknessMeters = 55000.0;
    constexpr double perturbationAmplitudeMeters = 10000.0;
    const core::Vector3Double perturbationCenter{1.0, 0.0, 0.0};
    std::uint32_t centerCellIndex = 0U;
    double bestCenterDot = -2.0;
    for (std::uint32_t cell = 0U; cell < cellCount; ++cell) {
        const double cosineAngle = core::computeDotProduct(surfaceGrid.cellDirections[cell], perturbationCenter);
        if (cosineAngle > bestCenterDot) {
            bestCenterDot = cosineAngle;
            centerCellIndex = cell;
        }
        const double angleRadians = std::acos(std::clamp(cosineAngle, -1.0, 1.0));
        const double gaussianProfile = std::exp(-0.5 * (angleRadians / 0.14) * (angleRadians / 0.14));
        plateState.thermalLithosphereThicknessMeters[cell] =
            static_cast<float>(baseThermalThicknessMeters - perturbationAmplitudeMeters * gaussianProfile);
    }

    const auto measureThermalDeficit = [&](const crustalSurface::CrustalSurfaceState& candidate) {
        const auto [minimumIterator, maximumIterator] =
            std::ranges::minmax_element(candidate.thermalLithosphereThicknessMeters);
        return std::pair<double, double>{static_cast<double>(*minimumIterator),
                                         static_cast<double>(*maximumIterator) - static_cast<double>(*minimumIterator)};
    };
    const auto [initialMinimumThicknessMeters, initialThermalDeficitMeters] = measureThermalDeficit(plateState);

    const std::vector<double> gravity(cellCount, 9.81);
    const std::vector<double> asthenosphereViscosity(cellCount, 1.0e18);
    const std::vector<double> mantleTemperature(cellCount, 1600.0);
    const std::vector<double> mantleDensity(cellCount, 3300.0);
    const std::vector<double> zeroDynamic(cellCount, 0.0);
    const std::vector<double> zeroMobility(cellCount, 0.0);
    constexpr double mantleThermalExpansionPerKelvin = 3.0e-5;
    constexpr double linearThermalDeficitKelvin = 0.5 * (1600.0 - 260.0);

    double peakSpeedCentimetersPerYear = 0.0;
    std::uint32_t totalNonPositiveEvents = 0U;
    for (int stepIndex = 0; stepIndex < 10; ++stepIndex) {
        crustalSurface::ThinShellCellInputs thinInputs{};
        thinInputs.basalDragCoefficientsPascalSecondsPerMeter.assign(cellCount, 1.0e13);
        thinInputs.basalMantleVelocityEastMetersPerSecond.assign(cellCount, 0.0);
        thinInputs.basalMantleVelocityNorthMetersPerSecond.assign(cellCount, 0.0);
        thinInputs.lithosphereThicknessMeters.resize(cellCount, 55000.0);
        thinInputs.intactCreepViscosityPascalSeconds.assign(cellCount, 1.0e23);
        thinInputs.intactYieldStressPascals.assign(cellCount, 2.0e8);
        thinInputs.asthenosphereViscosityPascalSeconds = asthenosphereViscosity;
        thinInputs.fluidMobilityFactors = zeroMobility;
        thinInputs.crustalThicknessMeters.resize(cellCount, 6000.0);
        thinInputs.crustalDensityKilogramsPerCubicMeter.assign(cellCount, 2950.0);
        thinInputs.upperMantleDensityKilogramsPerCubicMeter = mantleDensity;
        thinInputs.negativeBuoyancyMassPerSquareMeter.assign(cellCount, 0.0);
        thinInputs.thermalLithospherePotentialNewtonsPerMeter.resize(cellCount, 0.0);
        thinInputs.surfaceElevationMeters.resize(cellCount, 0.0);
        thinInputs.surfaceGravityMetersPerSecondSquared = gravity;
        thinInputs.midLithosphereTemperatureKelvin.assign(cellCount, 930.0);
        thinInputs.freeSurfaceStabilizationDurationSeconds = oneMillionYearsSeconds;

        std::vector<double> thermalNegativeBuoyancyMass(cellCount, 0.0);
        for (std::uint32_t cell = 0U; cell < cellCount; ++cell) {
            const double thermalThickness =
                std::max(static_cast<double>(plateState.thermalLithosphereThicknessMeters[cell]), 1000.0);
            const double crustThickness = std::max(
                static_cast<double>(plateState.layerThicknessMeters[crustalSurface::lowerCrustLayerIndex][cell]), 0.0);
            thinInputs.lithosphereThicknessMeters[cell] = std::max(thermalThickness, crustThickness);
            thinInputs.crustalThicknessMeters[cell] = crustThickness;
            thinInputs.surfaceElevationMeters[cell] = crustThickness * (1.0 - 2950.0 / 3300.0);
            const double negativeMass =
                3300.0 * mantleThermalExpansionPerKelvin * linearThermalDeficitKelvin * thermalThickness;
            thermalNegativeBuoyancyMass[cell] = negativeMass;
            thinInputs.thermalLithospherePotentialNewtonsPerMeter[cell] =
                (1.0 / 3.0) * 9.81 * thermalThickness * negativeMass;
        }

        const auto plateSummary = crustalSurface::solveViscoPlasticPlateMotion(
            surfaceGrid, thinInputs, oneMillionYearsSeconds, configuration, plateState);
        requireSimulationCondition(failures, plateSummary.has_value(),
                                   "Spinodal stability plate motion solve succeeds");
        if (!plateSummary) {
            return;
        }
        totalNonPositiveEvents += plateSummary->nonPositivePreconditionerEventCount;
        peakSpeedCentimetersPerYear =
            std::max(peakSpeedCentimetersPerYear,
                     plateSummary->maximumPlateSpeedMetersPerSecond * chronology::secondsPerJulianYear * 100.0);

        const crustalSurface::StratigraphyEvolutionInputs stratigraphyInputs{
            .surfaceGravityMetersPerSecondSquared = gravity,
            .lithosphereThicknessMeters = thinInputs.lithosphereThicknessMeters,
            .asthenosphereViscosityPascalSeconds = asthenosphereViscosity,
            .upperMantleTemperatureKelvin = mantleTemperature,
            .upperMantleDensityKilogramsPerCubicMeter = mantleDensity,
            .dynamicTopographyMeters = zeroDynamic,
            .thermalNegativeBuoyancyMassPerSquareMeter = thermalNegativeBuoyancyMass,
            .fluidMobilityFactors = zeroMobility,
        };
        (void)crustalSurface::evolveCrustalStratigraphy(surfaceGrid, *mapping, lookup, stratigraphyInputs,
                                                        oneMillionYearsSeconds, configuration, plateState);
    }

    const auto [finalMinimumThicknessMeters, finalThermalDeficitMeters] = measureThermalDeficit(plateState);
    const double maximumDamage = static_cast<double>(*std::ranges::max_element(plateState.plasticDamage));
    const double centerThicknessAfterMeters =
        static_cast<double>(plateState.thermalLithosphereThicknessMeters[centerCellIndex]);
    if (currentTest.verbose) {
        std::printf("[Phase 4G-6h spinodal-stability] HthMin=%.1f->%.1f km deficit=%.1f->%.1f km center=%.1f km | "
                    "peakSpeed=%.3f cm/yr maxDamage=%.4f nonPos=%u\n",
                    initialMinimumThicknessMeters * 1.0e-3, finalMinimumThicknessMeters * 1.0e-3,
                    initialThermalDeficitMeters * 1.0e-3, finalThermalDeficitMeters * 1.0e-3,
                    centerThicknessAfterMeters * 1.0e-3, peakSpeedCentimetersPerYear, maximumDamage,
                    totalNonPositiveEvents);
    }
    requireSimulationCondition(
        failures,
        finalMinimumThicknessMeters > initialMinimumThicknessMeters + 5000.0 &&
            finalThermalDeficitMeters < 0.85 * initialThermalDeficitMeters && peakSpeedCentimetersPerYear < 1.5 &&
            maximumDamage < 0.10 && totalNonPositiveEvents == 0U,
        "Oceanic thermal-lid -10 km perturbation on 55 km basalt plate heals monotonically without spinodal bubble "
        "blowup (deficit decays, peakSpeed < 1.5 cm/yr, maxDamage < 0.10, nonPos == 0)");

    // 2. McKenzie & Bickle (1988) / Langmuir et al. (1992) lithospheric lid effect:
    //    Diverging 1620 K mantle beneath a cold 75 km lid (P_LAB ~= 2.43 GPa, T_solidus ~= 1652 K) produces exact
    //    0.0 m^3 decompression basalt, whereas a thin 8 km spreading ridge (P_LAB = 0.50 GPa, T_solidus ~= 1439 K)
    //    accretes fresh basalt crust.
    const auto runDecompressionLidProbe = [&](double initialThermalLidMeters, float initialDamage) {
        auto state = plateState;
        state.layerThicknessMeters[crustalSurface::lowerCrustLayerIndex].assign(cellCount, 2000.0F);
        state.thermalLithosphereThicknessMeters.assign(cellCount, static_cast<float>(initialThermalLidMeters));
        state.plasticDamage.assign(cellCount, initialDamage);
        const double outwardSpeed = 0.06 / chronology::secondsPerJulianYear;
        for (std::uint32_t cell = 0U; cell < cellCount; ++cell) {
            const core::Vector3Double offset =
                core::subtractVectors(surfaceGrid.cellDirections[cell], perturbationCenter);
            const core::Vector3Double tangent = core::projectOntoTangentPlane(offset, surfaceGrid.cellDirections[cell]);
            const double tangentLength = core::computeVectorLength(tangent);
            if (tangentLength > 1.0e-9) {
                const core::Vector3Double velocity = core::scaleVector(tangent, outwardSpeed / tangentLength);
                state.plateVelocityEastMetersPerSecond[cell] =
                    static_cast<float>(core::computeDotProduct(velocity, surfaceGrid.cellEastTangents[cell]));
                state.plateVelocityNorthMetersPerSecond[cell] =
                    static_cast<float>(core::computeDotProduct(velocity, surfaceGrid.cellNorthTangents[cell]));
            }
        }
        const std::vector<double> probeTemperature(cellCount, 1620.0);
        const std::vector<double> probeLithosphere(cellCount, initialThermalLidMeters);
        const crustalSurface::StratigraphyEvolutionInputs probeInputs{
            .surfaceGravityMetersPerSecondSquared = gravity,
            .lithosphereThicknessMeters = probeLithosphere,
            .asthenosphereViscosityPascalSeconds = asthenosphereViscosity,
            .upperMantleTemperatureKelvin = probeTemperature,
            .upperMantleDensityKilogramsPerCubicMeter = mantleDensity,
            .dynamicTopographyMeters = zeroDynamic,
            .fluidMobilityFactors = zeroMobility,
        };
        return crustalSurface::evolveCrustalStratigraphy(surfaceGrid, *mapping, lookup, probeInputs,
                                                         oneMillionYearsSeconds, configuration, state);
    };
    const auto thickLidSummary = runDecompressionLidProbe(75000.0, 0.0F);
    const auto thinRidgeSummary = runDecompressionLidProbe(8000.0, 0.80F);
    requireSimulationCondition(
        failures,
        thickLidSummary.accretedRidgeBasaltVolumeCubicMeters == 0.0 &&
            thinRidgeSummary.accretedRidgeBasaltVolumeCubicMeters > 0.0,
        "McKenzie & Bickle / Langmuir lithospheric lid suppresses decompression melting under 75 km cold plate "
        "(0 m^3 at 1620 K) while active 8 km spreading ridge accretes fresh basalt");
}

inline void checkExtremeLowerCrustalSpikeChannelFlowStress(int& failures) {
    const auto laws = thermodynamics::defaultComponentLaws();
    const auto lookup = crustalSurface::buildSpeciesPropertyLookup(laws);
    const auto hierarchy = sphericalMultigrid::acquireSphericalGridHierarchy(4U);
    requireSimulationCondition(failures, hierarchy && !hierarchy->gridsByLevel.empty(),
                               "Extreme 225 km channel-flow stress test acquires L=4 Voronoi grid");
    if (!hierarchy || hierarchy->gridsByLevel.empty()) {
        return;
    }

    const auto& surfaceGrid = *hierarchy->gridsByLevel.back();
    const std::uint32_t cellCount = surfaceGrid.totalCellCount;
    constexpr double planetRadiusMeters = 6.371e6;
    const double radiusSquared = planetRadiusMeters * planetRadiusMeters;
    const auto mantleKey = static_cast<std::uint8_t>(thermodynamics::forsteriteComponent);
    const auto basaltKey = static_cast<std::uint8_t>(thermodynamics::basaltComponent);
    const auto eclogiteKey = static_cast<std::uint8_t>(thermodynamics::eclogiteComponent);
    const auto felsicKey = static_cast<std::uint8_t>(thermodynamics::felsicComponent);

    crustalSurface::CrustalSurfaceState stateSingle{};
    stateSingle.subdivisionLevel = surfaceGrid.subdivisionLevel;
    stateSingle.mantleSubdivisionLevel = 2U;
    stateSingle.cellCount = cellCount;
    stateSingle.planetRadiusMeters = planetRadiusMeters;
    for (std::uint32_t layer = 0U; layer < crustalSurface::crustalStratigraphyLayerCount; ++layer) {
        stateSingle.layerThicknessMeters[layer].assign(cellCount, 0.0F);
        stateSingle.layerPrimarySpeciesKeys[layer].assign(cellCount, mantleKey);
        stateSingle.layerSecondarySpeciesKeys[layer].assign(cellCount, 0U);
        stateSingle.layerSecondaryFractionBytes[layer].assign(cellCount, 0U);
    }
    stateSingle.layerThicknessMeters[crustalSurface::basementLayerIndex].assign(cellCount, 20000.0F);
    stateSingle.layerThicknessMeters[crustalSurface::lowerCrustLayerIndex].assign(cellCount, 15000.0F);
    stateSingle.layerPrimarySpeciesKeys[crustalSurface::lowerCrustLayerIndex].assign(cellCount, basaltKey);
    stateSingle.layerPrimarySpeciesKeys[crustalSurface::upperCrustLayerIndex].assign(cellCount, felsicKey);
    stateSingle.layerPrimarySpeciesKeys[crustalSurface::surfaceCapLayerIndex].assign(cellCount, basaltKey);
    stateSingle.plateVelocityEastMetersPerSecond.assign(cellCount, 0.0F);
    stateSingle.plateVelocityNorthMetersPerSecond.assign(cellCount, 0.0F);
    stateSingle.strainRateInvariantPerSecond.assign(cellCount, 0.0F);
    stateSingle.plasticDamage.assign(cellCount, 0.0F);
    stateSingle.surfaceElevationMeters.assign(cellCount, 0.0F);
    stateSingle.surfaceSkinTemperatureKelvin.assign(cellCount, 270.0F);
    stateSingle.surfaceFluidHeatFluxWattsPerSquareMeter.assign(cellCount, 0.0F);
    stateSingle.emplacedSurfaceFluidThicknessMeters.assign(cellCount, 0.0F);

    // Seed an extreme 225 km multi-species lower-crustal spike (200 km basalt + 25 km eclogite) at cell 0.
    constexpr std::uint32_t spikeCell = 0U;
    const std::array<crustalSurface::SpeciesThicknessContribution, 2> spikeSpecies{{
        {.speciesKey = basaltKey, .thicknessMeters = 200000.0},
        {.speciesKey = eclogiteKey, .thicknessMeters = 25000.0},
    }};
    std::vector<crustalSurface::StratigraphyCellSpeciesUpdate> seedUpdates;
    crustalSurface::commitLayerSpeciesComposition(stateSingle, crustalSurface::lowerCrustLayerIndex, spikeCell,
                                                  spikeSpecies, seedUpdates, false);
    crustalSurface::applyStratigraphyMultiSpeciesUpdates(
        stateSingle.layerMultiSpeciesInventories[crustalSurface::lowerCrustLayerIndex], seedUpdates);

    const auto measureLowerCrustVolumes = [&](const crustalSurface::CrustalSurfaceState& candidate) {
        std::array<world::CompensatedSum, crustalSurface::maximumIndexedSpeciesKey> speciesSums{};
        world::CompensatedSum totalVolumeSum{};
        std::array<crustalSurface::SpeciesThicknessContribution, crustalSurface::maximumIndexedSpeciesKey> entries{};
        for (std::uint32_t cell = 0U; cell < cellCount; ++cell) {
            const double area = radiusSquared * surfaceGrid.cellSolidAnglesSteradians[cell];
            const std::uint32_t count = crustalSurface::readLayerSpeciesThicknesses(
                candidate, crustalSurface::lowerCrustLayerIndex, cell, entries);
            for (std::uint32_t slot = 0U; slot < count; ++slot) {
                const double volume = entries[slot].thicknessMeters * area;
                world::accumulate(speciesSums[entries[slot].speciesKey], volume);
                world::accumulate(totalVolumeSum, volume);
            }
        }
        return std::array<double, 3>{
            world::combined(totalVolumeSum),
            world::combined(speciesSums[basaltKey]),
            world::combined(speciesSums[eclogiteKey]),
        };
    };

    const auto initialVolumes = measureLowerCrustVolumes(stateSingle);
    auto stateEight = stateSingle;

    const std::vector<double> gravity(cellCount, 9.81);
    const std::vector<double> lithosphere(cellCount, 85000.0);
    const std::vector<double> asthenosphereViscosity(cellCount, 1.0e19);
    const std::vector<double> mantleTemperature(cellCount, 1650.0);
    const std::vector<double> mantleDensity(cellCount, 3300.0);
    const std::vector<double> zeroDynamic(cellCount, 0.0);
    const crustalSurface::StratigraphyEvolutionInputs inputs{
        .surfaceGravityMetersPerSecondSquared = gravity,
        .lithosphereThicknessMeters = lithosphere,
        .asthenosphereViscosityPascalSeconds = asthenosphereViscosity,
        .upperMantleTemperatureKelvin = mantleTemperature,
        .upperMantleDensityKilogramsPerCubicMeter = mantleDensity,
        .dynamicTopographyMeters = zeroDynamic,
    };

    core::WorkQueue eightThreadQueue{8U};
    const double fiveMillionYearsSeconds = 5.0e6 * chronology::secondsPerJulianYear;
    const auto summarySingle = crustalSurface::solveImplicitCrustalChannelFlow(
        surfaceGrid, lookup, inputs, fiveMillionYearsSeconds, stateSingle, nullptr);
    const auto summaryEight = crustalSurface::solveImplicitCrustalChannelFlow(
        surfaceGrid, lookup, inputs, fiveMillionYearsSeconds, stateEight, &eightThreadQueue);

    const auto finalVolumes = measureLowerCrustVolumes(stateSingle);
    const double storedTotalRelativeError =
        std::abs(finalVolumes[0] - initialVolumes[0]) / std::max(initialVolumes[0], 1.0);
    const double storedBasaltRelativeError =
        std::abs(finalVolumes[1] - initialVolumes[1]) / std::max(initialVolumes[1], 1.0);
    const double storedEclogiteRelativeError =
        std::abs(finalVolumes[2] - initialVolumes[2]) / std::max(initialVolumes[2], 1.0);
    const double spikeThicknessAfterMeters =
        static_cast<double>(stateSingle.layerThicknessMeters[crustalSurface::lowerCrustLayerIndex][spikeCell]);

    if (currentTest.verbose) {
        std::printf("[Phase 4G-6i 225 km channel stress] substeps=%u active=%d vol=%.3e m^3 spike=%.0f->%.0f m | "
                    "unconv=%u kkt=%u donor=%u airy=%u | preFloatErr(tot=%.2e, sp=%.2e) "
                    "postFloatErr(tot=%.2e, bas=%.2e, ecl=%.2e) | 1T==8T:%d\n",
                    summarySingle.adaptiveSubstepsCompleted, summarySingle.attemptedActiveStep ? 1 : 0,
                    summarySingle.transportedCrustVolumeCubicMeters, 225000.0, spikeThicknessAfterMeters,
                    summarySingle.unconvergedSubstepCount, summarySingle.kktSignViolationCount,
                    summarySingle.donorClampSubstepCount, summarySingle.airyOvershootSubstepCount,
                    summarySingle.maximumVolumeConservationRelativeError,
                    summarySingle.maximumSpeciesVolumeConservationRelativeError, storedTotalRelativeError,
                    storedBasaltRelativeError, storedEclogiteRelativeError, stateSingle == stateEight ? 1 : 0);
    }

    requireSimulationCondition(
        failures,
        summarySingle.attemptedActiveStep && summarySingle.transportedCrustVolumeCubicMeters > 0.0 &&
            summarySingle.unconvergedSubstepCount == 0U && summarySingle.kktSignViolationCount == 0U &&
            summarySingle.donorClampSubstepCount == 0U && summarySingle.airyOvershootSubstepCount == 0U &&
            summarySingle.maximumVolumeConservationRelativeError < 1.0e-13 &&
            summarySingle.maximumSpeciesVolumeConservationRelativeError < 1.0e-13 &&
            storedTotalRelativeError < 1.0e-5 && storedBasaltRelativeError < 1.0e-5 &&
            storedEclogiteRelativeError < 1.0e-5 && spikeThicknessAfterMeters < 225000.0 && stateSingle == stateEight &&
            summarySingle.transportedCrustVolumeCubicMeters == summaryEight.transportedCrustVolumeCubicMeters &&
            summarySingle.adaptiveSubstepsCompleted == summaryEight.adaptiveSubstepsCompleted &&
            summarySingle.unconvergedSubstepCount == summaryEight.unconvergedSubstepCount,
        "Extreme 225 km lower-crustal spike channel-flow stress test converges cleanly (attemptedActiveStep == true, "
        "transported > 0, 0 unconverged/KKT/donor/Airy violations, < 1e-13 volume/species conservation, 1T == 8T)");
}

} // namespace derivean::simulation::test
