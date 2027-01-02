// Cohesive unified surface-flow core law test suite: verifies Day-Time gravity-wave speed, quiescent zero-forcing
// basin rest, multi-substep ledger aggregation, shoreline solidification into accreted ridges, thin-trough thermal
// boundary-layer continuity & 60 s shore freezing, 1 Myr Deep-Time equipotential leveling, S11 shear heating, and
// bitwise multi-thread determinism.
#include "SimulationTestSupport.hpp"

#include "chronology/constant/JulianTime.hpp"
#include "rheology/fn/ShearViscosity.hpp"
#include "surface-flow/fn/AccumulateSurfaceFlowLedger.hpp"
#include "surface-flow/fn/CellSurfaceThermodynamics.hpp"
#include "surface-flow/fn/EvolveSurfaceFlow.hpp"
#include "surface-flow/fn/SurfaceFlowGraph.hpp"
#include "thermodynamics/constant/MaterialEquationsOfState.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <bit>
#include <cmath>
#include <cstdio>
#include <vector>

namespace derivean::simulation::test {

surfaceFlow::SurfaceFlowCellState makeSilicateLikeSurfaceFlowCell(double bedElevationMeters, double mobileDepthMeters,
                                                                  double temperatureKelvin) {
    const auto& equation = thermodynamics::forsteriteEquationOfState;
    const double solidus = equation.solidus.referenceTemperatureKelvin;
    const double liquidus = equation.liquidus->referenceTemperatureKelvin;
    const double liquidFraction = std::clamp((temperatureKelvin - solidus) / (liquidus - solidus), 0.0, 1.0);
    return surfaceFlow::SurfaceFlowCellState{
        .bedElevationMeters = bedElevationMeters,
        .mobileDepthMeters = mobileDepthMeters,
        .accretedBedThicknessMeters = 0.0,
        .temperatureKelvin = temperatureKelvin,
        .densityKilogramsPerCubicMeter = equation.referenceDensityKilogramsPerCubicMeter,
        .liquidMassFraction = liquidFraction,
        .specificHeatCapacityJoulesPerKilogramKelvin = equation.specificHeatCapacityJoulesPerKilogramKelvin,
        .latentHeatOfFusionJoulesPerKilogram = equation.latentHeatOfFusionJoulesPerKilogram,
        .solidusTemperatureKelvin = solidus,
        .liquidusTemperatureKelvin = liquidus,
        .liquidViscosityPascalSeconds = equation.liquidViscosityPascalSeconds,
        .solidReferenceViscosityPascalSeconds = equation.solidReferenceViscosityPascalSeconds,
        .meltPercolationThreshold = equation.meltPercolationThreshold,
        .thermalConductivityWattsPerMeterKelvin = equation.thermalConductivityWattsPerMeterKelvin,
        .surfaceEmissivity = equation.surfaceThermalEmissivity,
        .surfaceAlbedo = equation.surfaceBondAlbedo,
        .gravityMetersPerSecondSquared = 9.81,
    };
}

namespace {

using namespace surfaceFlow;

SurfaceFlowCellState makeSilicateLikeCell(double bedElevationMeters, double mobileDepthMeters,
                                          double temperatureKelvin) {
    return makeSilicateLikeSurfaceFlowCell(bedElevationMeters, mobileDepthMeters, temperatureKelvin);
}

void checkGravityWaveSpeed(int& failures) {
    constexpr std::uint32_t cellCount = 240U;
    constexpr double cellSpacingMeters = 2.0;
    constexpr double baseDepthMeters = 10.0;
    constexpr double gravity = 9.81;
    constexpr double stepSeconds = 0.05;
    constexpr int stepCount = 160; // 8.0 s total

    auto graph = buildRegularGridSurfaceFlowGraph(cellCount, 1U, cellSpacingMeters);
    requireSimulationCondition(failures, graph.has_value(), "1D wave channel graph builds cleanly");
    if (!graph) {
        return;
    }

    SurfaceFlowState state{};
    state.cells.resize(cellCount);
    state.edgeUnitDischargesSquareMetersPerSecond.assign(graph->edges.size(), 0.0);
    const double centerPosition = 0.5 * static_cast<double>(cellCount - 1U) * cellSpacingMeters;
    constexpr double gaussianSigmaMeters = 16.0;
    for (std::uint32_t index = 0U; index < cellCount; ++index) {
        const double coordinate = static_cast<double>(index) * cellSpacingMeters;
        const double offset = coordinate - centerPosition;
        const double hump = 0.12 * std::exp(-0.5 * (offset * offset) / (gaussianSigmaMeters * gaussianSigmaMeters));
        auto cell = makeSilicateLikeCell(0.0, baseDepthMeters + hump, 2200.0);
        cell.liquidViscosityPascalSeconds = 1.0e-3;
        cell.gravityMetersPerSecondSquared = gravity;
        state.cells[index] = cell;
    }

    SurfaceFlowConfiguration configuration{};
    configuration.turbulentDragCoefficient = 0.0;
    configuration.enableThermalEvolution = false;
    configuration.enablePhaseExchange = false;

    SurfaceFlowWorkspace workspace{};
    double initialVolume = 0.0;
    double maximumVolumeError = 0.0;
    for (int step = 0; step < stepCount; ++step) {
        auto ledger = evolveSurfaceFlow(*graph, state, stepSeconds, configuration, workspace);
        requireSimulationCondition(failures, ledger.has_value(), "Gravity wave step succeeds");
        if (!ledger) {
            return;
        }
        if (step == 0) {
            initialVolume = ledger->initialTotalVolumeCubicMeters;
        }
        maximumVolumeError = std::max(maximumVolumeError, ledger->relativeVolumeConservationError);
    }

    // Locate left and right wave crest peaks via parabolic sub-cell interpolation.
    const auto locatePeakMeters = [&](std::uint32_t beginIndex, std::uint32_t endIndex) {
        std::uint32_t bestIndex = beginIndex;
        for (std::uint32_t index = beginIndex + 1U; index < endIndex; ++index) {
            if (state.cells[index].mobileDepthMeters > state.cells[bestIndex].mobileDepthMeters) {
                bestIndex = index;
            }
        }
        double fractional = static_cast<double>(bestIndex);
        if (bestIndex > beginIndex && bestIndex + 1U < endIndex) {
            const double left = state.cells[bestIndex - 1U].mobileDepthMeters;
            const double mid = state.cells[bestIndex].mobileDepthMeters;
            const double right = state.cells[bestIndex + 1U].mobileDepthMeters;
            const double denominator = left - 2.0 * mid + right;
            if (std::abs(denominator) > 1.0e-15) {
                fractional += 0.5 * (left - right) / denominator;
            }
        }
        return fractional * cellSpacingMeters;
    };

    const double leftPeak = locatePeakMeters(5U, cellCount / 2U);
    const double rightPeak = locatePeakMeters(cellCount / 2U, cellCount - 5U);
    const double measuredTravelMeters = 0.5 * ((centerPosition - leftPeak) + (rightPeak - centerPosition));
    const double theoreticalSpeed = std::sqrt(gravity * baseDepthMeters);
    const double expectedTravelMeters = theoreticalSpeed * (stepSeconds * static_cast<double>(stepCount));
    const double speedRelativeError = std::abs(measuredTravelMeters - expectedTravelMeters) / expectedTravelMeters;
    const double symmetryErrorMeters = std::abs((centerPosition - leftPeak) - (rightPeak - centerPosition));

    if (currentTest.verbose) {
        std::printf("  [wave-speed] c_exact=%.4f m/s travel=%.3f m (expected %.3f m, relErr=%.4f%%) "
                    "volErr=%.3e initialVol=%.1f m^3\n",
                    theoreticalSpeed, measuredTravelMeters, expectedTravelMeters, speedRelativeError * 100.0,
                    maximumVolumeError, initialVolume);
    }
    requireSimulationCondition(failures, speedRelativeError < 0.03,
                               "Gravity wave crest propagates at c = sqrt(g*h) within 3%");
    requireSimulationCondition(failures, symmetryErrorMeters < 1.0e-6, "Split gravity wave crests remain symmetric");
    requireSimulationCondition(failures, maximumVolumeError < 1.0e-13,
                               "Gravity wave conserves mobile volume to < 1e-13");
}

void checkFreezingWaveIntoSolidifiedDune(int& failures) {
    constexpr std::uint32_t cellCount = 64U;
    constexpr double cellSpacingMeters = 2.0;
    auto graph = buildRegularGridSurfaceFlowGraph(cellCount, 1U, cellSpacingMeters);
    requireSimulationCondition(failures, graph.has_value(), "Freezing shore graph builds cleanly");
    if (!graph) {
        return;
    }

    SurfaceFlowState state{};
    state.cells.resize(cellCount);
    state.edgeUnitDischargesSquareMetersPerSecond.assign(graph->edges.size(), 0.0);
    std::vector<double> initialBeds(cellCount, 0.0);

    for (std::uint32_t index = 0U; index < cellCount; ++index) {
        if (index < 20U) {
            auto cell = makeSilicateLikeCell(0.0, 2.2, 1850.0);
            cell.substrateTemperatureKelvin = 1850.0;
            cell.substrateConductanceWattsPerSquareMeterKelvin = 120.0;
            state.cells[index] = cell;
        } else {
            const double slopeElevation = 0.08 * static_cast<double>(index - 19U);
            auto cell = makeSilicateLikeCell(slopeElevation, 0.0, 620.0);
            cell.substrateTemperatureKelvin = 550.0;
            cell.substrateConductanceWattsPerSquareMeterKelvin = 650.0;
            state.cells[index] = cell;
        }
        initialBeds[index] = state.cells[index].bedElevationMeters;
    }
    // Launch a real incoming surge across the pool toward the dry cool shore.
    for (std::uint32_t edgeIndex = 0U; edgeIndex < 19U; ++edgeIndex) {
        state.edgeUnitDischargesSquareMetersPerSecond[edgeIndex] = 9.0;
    }

    SurfaceFlowConfiguration configuration{};
    configuration.enableThermalEvolution = true;
    configuration.enablePhaseExchange = true;
    configuration.coolDryBedSurface = true;

    SurfaceFlowWorkspace workspace{};
    double initialTotalVolume = 0.0;
    double maximumVolumeError = 0.0;
    double dischargeAfterSurge = 0.0;
    double finalDischarge = 0.0;

    for (int step = 0; step < 360; ++step) {
        const double stepDurationSeconds = (step < 120) ? 0.1 : 5.0;
        auto ledger = evolveSurfaceFlow(*graph, state, stepDurationSeconds, configuration, workspace);
        requireSimulationCondition(failures, ledger.has_value(), "Freezing surge step succeeds");
        if (!ledger) {
            return;
        }
        if (step == 0) {
            initialTotalVolume = ledger->initialTotalVolumeCubicMeters;
        }
        maximumVolumeError = std::max(maximumVolumeError, ledger->relativeVolumeConservationError);
        if (step == 5) {
            dischargeAfterSurge = ledger->maximumUnitDischargeSquareMetersPerSecond;
        }
        finalDischarge = ledger->maximumUnitDischargeSquareMetersPerSecond;
    }

    double peakShoreDuneThickness = 0.0;
    double totalAccretedShoreVolume = 0.0;
    double finalTotalVolume = 0.0;
    for (std::uint32_t index = 0U; index < cellCount; ++index) {
        const auto& cell = state.cells[index];
        finalTotalVolume +=
            (cell.mobileDepthMeters + cell.accretedBedThicknessMeters) * graph->cellAreasSquareMeters[index];
        if (index >= 20U) {
            const double bedGrowth = cell.bedElevationMeters - initialBeds[index];
            requireSimulationCondition(failures, std::abs(bedGrowth - cell.accretedBedThicknessMeters) < 1.0e-12,
                                       "Bed elevation growth equals exact accreted solidified thickness");
            peakShoreDuneThickness = std::max(peakShoreDuneThickness, cell.accretedBedThicknessMeters);
            totalAccretedShoreVolume += cell.accretedBedThicknessMeters * graph->cellAreasSquareMeters[index];
        }
    }

    const double endToEndVolumeError =
        std::abs(finalTotalVolume - initialTotalVolume) / std::max(initialTotalVolume, 1.0);
    if (currentTest.verbose) {
        std::printf("  [freezing-dune] peakDune=%.3f m shoreSolidVol=%.2f m^3 q_peak=%.2f -> q_final=%.4e "
                    "volErr=%.3e\n",
                    peakShoreDuneThickness, totalAccretedShoreVolume, dischargeAfterSurge, finalDischarge,
                    endToEndVolumeError);
    }
    requireSimulationCondition(failures, peakShoreDuneThickness > 0.10,
                               "Cooled magma surge solidifies into a permanent rock dune (> 0.10 m)");
    requireSimulationCondition(failures, finalDischarge < 0.05 * dischargeAfterSurge,
                               "Viscosity spike arrests cooled shore flow");
    requireSimulationCondition(failures, maximumVolumeError < 1.0e-13 && endToEndVolumeError < 1.0e-13,
                               "Solidification preserves exact total volume (mobile + solidified bed) to < 1e-13");
}

void checkUnifiedDeepTimeEquipotentialLeveling(int& failures) {
    constexpr std::uint32_t cellCount = 32U;
    constexpr double cellSpacingMeters = 1.0e5; // 100 km Voronoi scale
    auto graph = buildRegularGridSurfaceFlowGraph(cellCount, 1U, cellSpacingMeters);
    requireSimulationCondition(failures, graph.has_value(), "Deep-Time basin graph builds cleanly");
    if (!graph) {
        return;
    }

    SurfaceFlowState state{};
    state.cells.resize(cellCount);
    state.edgeUnitDischargesSquareMetersPerSecond.assign(graph->edges.size(), 0.0);
    for (std::uint32_t index = 0U; index < cellCount; ++index) {
        const double fraction = static_cast<double>(index) / static_cast<double>(cellCount - 1U);
        const double bedElevation = 40.0 * std::sin(3.141592653589793 * fraction);
        const double initialDepth = 500.0 + 200.0 * (fraction - 0.5);
        auto cell = makeSilicateLikeCell(bedElevation, initialDepth, 2200.0);
        // Include a realistic tidal potential gradient across the basin.
        cell.tidalPotentialJoulesPerKilogram = -9.81 * 80.0 * std::cos(3.141592653589793 * fraction);
        state.cells[index] = cell;
    }

    SurfaceFlowConfiguration configuration{};
    configuration.enableThermalEvolution = false;
    configuration.enablePhaseExchange = false;
    const double oneMegayearSeconds = 1.0e6 * chronology::secondsPerJulianYear;

    auto ledger = evolveSurfaceFlow(*graph, state, oneMegayearSeconds, configuration);
    requireSimulationCondition(failures, ledger.has_value(), "Single 1 Myr unified surface-flow step succeeds");
    if (!ledger) {
        return;
    }

    double minimumHead = 1.0e30;
    double maximumHead = -1.0e30;
    for (const auto& cell : state.cells) {
        requireSimulationCondition(failures, cell.mobileDepthMeters > 0.0, "Deep-Time mobile depth stays positive");
        const double head = cell.bedElevationMeters + cell.mobileDepthMeters +
                            cell.tidalPotentialJoulesPerKilogram / cell.gravityMetersPerSecondSquared;
        minimumHead = std::min(minimumHead, head);
        maximumHead = std::max(maximumHead, head);
    }
    const double headSpanMeters = maximumHead - minimumHead;
    if (currentTest.verbose) {
        std::printf("  [deep-time-1Myr] headSpan=%.3e m (initial ~320 m) pcgIters=%u volErr=%.3e\n", headSpanMeters,
                    ledger->linearSolverIterations, ledger->relativeVolumeConservationError);
    }
    requireSimulationCondition(failures, headSpanMeters < 1.0e-3,
                               "Single 1 Myr step relaxes tilted tidal basin to flat equipotential (< 1 mm)");
    requireSimulationCondition(failures, ledger->relativeVolumeConservationError < 1.0e-13,
                               "1 Myr Deep-Time step conserves volume to < 1e-13");
}

void checkDataDrivenViscosityAndShearHeating(int& failures) {
    auto graph = buildRegularGridSurfaceFlowGraph(32U, 1U, 2.0);
    requireSimulationCondition(failures, graph.has_value(), "Viscosity comparison graph builds cleanly");
    if (!graph) {
        return;
    }

    const auto runGravityCurrent = [&](double liquidViscosityPascalSeconds) {
        SurfaceFlowState state{};
        state.cells.resize(32U);
        state.edgeUnitDischargesSquareMetersPerSecond.assign(graph->edges.size(), 0.0);
        for (std::uint32_t index = 0U; index < 32U; ++index) {
            auto cell = makeSilicateLikeCell(0.0, index < 8U ? 1.5 : 0.2, 2000.0);
            cell.liquidViscosityPascalSeconds = liquidViscosityPascalSeconds;
            state.cells[index] = cell;
        }
        SurfaceFlowConfiguration configuration{};
        configuration.turbulentDragCoefficient = 0.0;
        configuration.enableThermalEvolution = false;
        configuration.enablePhaseExchange = false;
        configuration.enableViscousHeating = true;

        SurfaceFlowWorkspace workspace{};
        double totalViscousHeating = 0.0;
        for (int step = 0; step < 25; ++step) {
            auto ledger = evolveSurfaceFlow(*graph, state, 0.2, configuration, workspace);
            requireSimulationCondition(failures, ledger.has_value(), "Viscous current step succeeds");
            if (ledger) {
                totalViscousHeating += ledger->viscousDissipationEnergyJoules;
            }
        }
        return std::pair{state.cells[12U].mobileDepthMeters, totalViscousHeating};
    };

    const auto [lowViscosityDepth, lowViscosityHeat] = runGravityCurrent(1.0);
    const auto [highViscosityDepth, highViscosityHeat] = runGravityCurrent(500.0);
    if (currentTest.verbose) {
        std::printf("  [viscosity-S11] eta=1 Pa*s -> depth[12]=%.4f m Q_visc=%.2f J | "
                    "eta=500 Pa*s -> depth[12]=%.4f m Q_visc=%.2f J\n",
                    lowViscosityDepth, lowViscosityHeat, highViscosityDepth, highViscosityHeat);
    }
    requireSimulationCondition(failures, lowViscosityDepth > highViscosityDepth + 0.05,
                               "Higher data-driven viscosity slows gravity-current spreading");
    requireSimulationCondition(failures, lowViscosityHeat > 0.0 && highViscosityHeat > 0.0,
                               "Viscous shear heating S11 is strictly positive for flowing currents");
}

void checkBitwiseMultiThreadDeterminism(int& failures) {
    auto graph = buildRegularGridSurfaceFlowGraph(64U, 64U, 2.0);
    requireSimulationCondition(failures, graph.has_value(), "64x64 determinism graph builds cleanly");
    if (!graph) {
        return;
    }

    const auto makeInitialState = [&]() {
        SurfaceFlowState state{};
        state.cells.resize(64U * 64U);
        state.edgeUnitDischargesSquareMetersPerSecond.assign(graph->edges.size(), 0.0);
        for (std::uint32_t row = 0U; row < 64U; ++row) {
            for (std::uint32_t column = 0U; column < 64U; ++column) {
                const double eastOffsetCells = static_cast<double>(column) - 31.5;
                const double northOffsetCells = static_cast<double>(row) - 31.5;
                const double radiusSquared = eastOffsetCells * eastOffsetCells + northOffsetCells * northOffsetCells;
                const double bed = 0.03 * static_cast<double>(column);
                const double depth = column < 40U ? (3.0 + 1.5 * std::exp(-radiusSquared / 90.0)) : 0.0;
                const double temperature = column < 40U ? 1680.0 : 720.0;
                auto cell = makeSilicateLikeCell(bed, depth, temperature);
                cell.substrateTemperatureKelvin = column < 40U ? 1650.0 : 650.0;
                cell.substrateConductanceWattsPerSquareMeterKelvin = 300.0;
                state.cells[row * 64U + column] = cell;
            }
        }
        return state;
    };

    SurfaceFlowConfiguration configuration{};
    configuration.enableThermalEvolution = true;
    configuration.enablePhaseExchange = true;

    auto sequentialState = makeInitialState();
    auto singleThreadState = makeInitialState();
    auto fourThreadState = makeInitialState();

    core::WorkQueue singleQueue(1U);
    core::WorkQueue fourQueue(4U);
    SurfaceFlowWorkspace sequentialWorkspace{};
    SurfaceFlowWorkspace singleWorkspace{};
    SurfaceFlowWorkspace fourWorkspace{};

    for (int step = 0; step < 5; ++step) {
        const auto sequentialLedger =
            evolveSurfaceFlow(*graph, sequentialState, 0.05, configuration, sequentialWorkspace, {}, nullptr);
        const auto singleThreadLedger =
            evolveSurfaceFlow(*graph, singleThreadState, 0.05, configuration, singleWorkspace, {}, &singleQueue);
        const auto fourThreadLedger =
            evolveSurfaceFlow(*graph, fourThreadState, 0.05, configuration, fourWorkspace, {}, &fourQueue);
        requireSimulationCondition(
            failures, sequentialLedger.has_value() && singleThreadLedger.has_value() && fourThreadLedger.has_value(),
            "Multi-thread determinism step succeeds");
    }

    bool bitwiseMatch = true;
    for (std::size_t index = 0U; index < sequentialState.cells.size(); ++index) {
        const auto& sequentialCell = sequentialState.cells[index];
        const auto& singleThreadCell = singleThreadState.cells[index];
        const auto& fourThreadCell = fourThreadState.cells[index];
        if (std::bit_cast<std::uint64_t>(sequentialCell.mobileDepthMeters) !=
                std::bit_cast<std::uint64_t>(singleThreadCell.mobileDepthMeters) ||
            std::bit_cast<std::uint64_t>(sequentialCell.mobileDepthMeters) !=
                std::bit_cast<std::uint64_t>(fourThreadCell.mobileDepthMeters) ||
            std::bit_cast<std::uint64_t>(sequentialCell.bedElevationMeters) !=
                std::bit_cast<std::uint64_t>(fourThreadCell.bedElevationMeters) ||
            std::bit_cast<std::uint64_t>(sequentialCell.temperatureKelvin) !=
                std::bit_cast<std::uint64_t>(fourThreadCell.temperatureKelvin)) {
            bitwiseMatch = false;
            break;
        }
    }
    for (std::size_t edgeIndex = 0U; edgeIndex < sequentialState.edgeUnitDischargesSquareMetersPerSecond.size();
         ++edgeIndex) {
        const auto sequentialDischargeBits =
            std::bit_cast<std::uint64_t>(sequentialState.edgeUnitDischargesSquareMetersPerSecond[edgeIndex]);
        const auto fourThreadDischargeBits =
            std::bit_cast<std::uint64_t>(fourThreadState.edgeUnitDischargesSquareMetersPerSecond[edgeIndex]);
        if (sequentialDischargeBits != fourThreadDischargeBits) {
            bitwiseMatch = false;
            break;
        }
    }
    requireSimulationCondition(failures, bitwiseMatch,
                               "64x64 surface-flow solve is 100% bitwise identical across nullptr, 1T, and 4T");
}

void checkThinTroughThermalContinuityAndShoreFreezing(int& failures) {
    constexpr std::uint32_t cellCount = 32U;
    constexpr double cellSpacingMeters = 2.0;
    auto graph = buildRegularGridSurfaceFlowGraph(cellCount, 1U, cellSpacingMeters);
    requireSimulationCondition(failures, graph.has_value(), "Thin-trough continuity graph builds cleanly");
    if (!graph) {
        return;
    }

    // Part A: Wave trough thinning a molten cell down to 2 cm (and 0.5 mm) over 0.05 s must stay thermally smooth.
    SurfaceFlowState troughState{};
    troughState.cells.resize(cellCount);
    troughState.edgeUnitDischargesSquareMetersPerSecond.assign(graph->edges.size(), 0.0);
    for (std::uint32_t index = 0U; index < cellCount; ++index) {
        double depth = 2.0;
        if (index == 15U || index == 17U) {
            depth = 0.02;
        } else if (index == 16U) {
            depth = 0.0005;
        }
        auto cell = makeSilicateLikeCell(0.0, depth, 1720.0);
        cell.substrateTemperatureKelvin = 600.0;
        cell.substrateConductanceWattsPerSquareMeterKelvin = 25.0;
        troughState.cells[index] = cell;
    }
    troughState.edgeUnitDischargesSquareMetersPerSecond[14U] = -0.35;
    troughState.edgeUnitDischargesSquareMetersPerSecond[17U] = 0.35;

    SurfaceFlowConfiguration configuration{};
    configuration.enableThermalEvolution = true;
    configuration.enablePhaseExchange = true;
    configuration.coolDryBedSurface = true;

    SurfaceFlowWorkspace workspace{};
    double firstStepTwoCentimeterDropKelvin = 0.0;
    double maximumTroughStepDeltaKelvin = 0.0;
    double minimumTroughTemperatureKelvin = 1.0e9;
    double maximumTroughVolumeError = 0.0;
    for (int step = 0; step < 20; ++step) {
        std::vector<double> previousTemperatures(cellCount, 0.0);
        for (std::uint32_t index = 0U; index < cellCount; ++index) {
            previousTemperatures[index] = troughState.cells[index].temperatureKelvin;
        }
        auto ledger = evolveSurfaceFlow(*graph, troughState, 0.05, configuration, workspace);
        requireSimulationCondition(failures, ledger.has_value(), "Thin-trough continuity step succeeds");
        if (!ledger) {
            return;
        }
        maximumTroughVolumeError = std::max(maximumTroughVolumeError, ledger->relativeVolumeConservationError);
        if (step == 0) {
            firstStepTwoCentimeterDropKelvin =
                std::abs(troughState.cells[15U].temperatureKelvin - previousTemperatures[15U]);
        }
        for (std::uint32_t index = 0U; index < cellCount; ++index) {
            maximumTroughStepDeltaKelvin =
                std::max(maximumTroughStepDeltaKelvin,
                         std::abs(troughState.cells[index].temperatureKelvin - previousTemperatures[index]));
            minimumTroughTemperatureKelvin =
                std::min(minimumTroughTemperatureKelvin, troughState.cells[index].temperatureKelvin);
        }
    }

    // Part B: Thin molten wave overtopping a cool basalt beach berm (realistic 35 W/(m^2*K) rock conduction +
    // Stefan-Boltzmann radiation) cools smoothly below solidus within 60 s and solidifies into permanent dunes.
    SurfaceFlowState shoreState{};
    shoreState.cells.resize(cellCount);
    shoreState.edgeUnitDischargesSquareMetersPerSecond.assign(graph->edges.size(), 0.0);
    std::vector<double> initialShoreBeds(cellCount, 0.0);
    for (std::uint32_t index = 0U; index < cellCount; ++index) {
        if (index < 8U) {
            auto cell = makeSilicateLikeCell(0.0, 0.55, 1480.0);
            cell.meltPercolationThreshold = 0.06;
            cell.substrateTemperatureKelvin = 1480.0;
            cell.substrateConductanceWattsPerSquareMeterKelvin = 20.0;
            shoreState.cells[index] = cell;
        } else {
            // Coastal basalt berm transitioning onto a flat cool shore bench behind it.
            const double benchElevation = (index == 8U) ? 0.50 : 0.48;
            auto cell = makeSilicateLikeCell(benchElevation, 0.0, 650.0);
            cell.meltPercolationThreshold = 0.06;
            cell.substrateTemperatureKelvin = 600.0;
            cell.substrateConductanceWattsPerSquareMeterKelvin = 35.0;
            shoreState.cells[index] = cell;
        }
        initialShoreBeds[index] = shoreState.cells[index].bedElevationMeters;
    }
    for (std::uint32_t edgeIndex = 0U; edgeIndex < 7U; ++edgeIndex) {
        shoreState.edgeUnitDischargesSquareMetersPerSecond[edgeIndex] = 1.8;
    }

    double maximumShoreStepDeltaKelvin = 0.0;
    double maximumShoreVolumeError = 0.0;
    for (int step = 0; step < 3600; ++step) {
        std::vector<double> previousTemperatures(cellCount, 0.0);
        std::vector<bool> wasWet(cellCount, false);
        for (std::uint32_t index = 0U; index < cellCount; ++index) {
            previousTemperatures[index] = shoreState.cells[index].temperatureKelvin;
            wasWet[index] = shoreState.cells[index].mobileDepthMeters > configuration.wettingThresholdMeters;
        }
        auto ledger = evolveSurfaceFlow(*graph, shoreState, 0.05, configuration, workspace);
        requireSimulationCondition(failures, ledger.has_value(), "Cool-shore 60 s run-up step succeeds");
        if (!ledger) {
            return;
        }
        maximumShoreVolumeError = std::max(maximumShoreVolumeError, ledger->relativeVolumeConservationError);
        for (std::uint32_t index = 0U; index < cellCount; ++index) {
            if (wasWet[index]) {
                maximumShoreStepDeltaKelvin =
                    std::max(maximumShoreStepDeltaKelvin,
                             std::abs(shoreState.cells[index].temperatureKelvin - previousTemperatures[index]));
            }
        }
    }

    double peakShoreDuneMeters = 0.0;
    double minimumSolidifiedShoreTemperatureKelvin = 1.0e9;
    for (std::uint32_t index = 8U; index < cellCount; ++index) {
        const auto& cell = shoreState.cells[index];
        const double bedGrowth = cell.bedElevationMeters - initialShoreBeds[index];
        requireSimulationCondition(failures, std::abs(bedGrowth - cell.accretedBedThicknessMeters) < 1.0e-12,
                                   "60 s shore bed growth matches accreted thickness");
        if (cell.accretedBedThicknessMeters > 0.01) {
            peakShoreDuneMeters = std::max(peakShoreDuneMeters, cell.accretedBedThicknessMeters);
            minimumSolidifiedShoreTemperatureKelvin =
                std::min(minimumSolidifiedShoreTemperatureKelvin, cell.temperatureKelvin);
        }
    }

    if (currentTest.verbose) {
        std::printf("  [thin-trough-thermal] 2cm_dT(0.05s)=%.3f K maxStep_dT=%.3f K minTroughT=%.1f K | "
                    "60s_shore peakDune=%.3f m minSolidifiedT=%.1f K maxWetStep_dT=%.3f K volErr=%.3e\n",
                    firstStepTwoCentimeterDropKelvin, maximumTroughStepDeltaKelvin, minimumTroughTemperatureKelvin,
                    peakShoreDuneMeters, minimumSolidifiedShoreTemperatureKelvin, maximumShoreStepDeltaKelvin,
                    std::max(maximumTroughVolumeError, maximumShoreVolumeError));
    }
    requireSimulationCondition(failures, firstStepTwoCentimeterDropKelvin < 25.0 && maximumTroughStepDeltaKelvin < 25.0,
                               "2 cm and 0.5 mm molten wave troughs cool smoothly (|dT| < 25 K in 0.05 s, zero flash)");
    requireSimulationCondition(failures, minimumTroughTemperatureKelvin > 1650.0,
                               "Thin wave trough stays incandescent molten over 1.0 s (zero pitch-black flash)");
    // Without phantom 2.5 cm thermal-mass fabrication (P0-8), a sub-millimeter wetting-front film physically cools
    // ~75 K in 0.05 s just before crystal-lock solidification; verify it stays bounded (< 120 K, zero numerical
    // blowup).
    requireSimulationCondition(failures, maximumShoreStepDeltaKelvin < 120.0,
                               "Wet cells cool smoothly without numerical blowup across all 1200 steps on cool shore");
    requireSimulationCondition(failures, peakShoreDuneMeters > 0.02,
                               "60 s thin run-up on cool shore solidifies into permanent basalt rock dune");
    requireSimulationCondition(failures, minimumSolidifiedShoreTemperatureKelvin < 1400.0,
                               "60 s thin shore run-up cools smoothly below solidus (1400 K)");
    requireSimulationCondition(failures, maximumTroughVolumeError < 1.0e-13 && maximumShoreVolumeError < 1.0e-13,
                               "Thin-trough and 60 s shore tests conserve volume to < 1e-13");
}

void checkZeroForcingQuiescentBasin(int& failures) {
    constexpr std::uint32_t sideCells = 16U;
    constexpr double spacingMeters = 2.0;
    constexpr double restingDepthMeters = 8.0;
    auto graph = buildRegularGridSurfaceFlowGraph(sideCells, sideCells, spacingMeters);
    requireSimulationCondition(failures, graph.has_value(), "Quiescent basin 16x16 graph builds cleanly");
    if (!graph) {
        return;
    }

    SurfaceFlowState state{};
    state.cells.assign(static_cast<std::size_t>(sideCells) * sideCells,
                       makeSilicateLikeCell(0.0, restingDepthMeters, 2200.0));
    state.edgeUnitDischargesSquareMetersPerSecond.assign(graph->edges.size(), 0.0);

    SurfaceFlowConfiguration configuration{};
    configuration.enableThermalEvolution = false;
    configuration.enablePhaseExchange = false;

    SurfaceFlowWorkspace workspace{};
    double maximumUnitDischarge = 0.0;
    double maximumVolumeError = 0.0;
    for (int step = 0; step < 100; ++step) {
        auto ledger = evolveSurfaceFlow(*graph, state, 0.05, configuration, workspace);
        requireSimulationCondition(failures, ledger.has_value(), "Quiescent basin step succeeds");
        if (!ledger) {
            return;
        }
        maximumUnitDischarge = std::max(maximumUnitDischarge, ledger->maximumUnitDischargeSquareMetersPerSecond);
        maximumVolumeError = std::max(maximumVolumeError, ledger->relativeVolumeConservationError);
    }

    double squaredElevationDeviationSum = 0.0;
    for (const auto& cell : state.cells) {
        const double deviation = (cell.bedElevationMeters + cell.mobileDepthMeters) - restingDepthMeters;
        squaredElevationDeviationSum += deviation * deviation;
    }
    const double surfaceRootMeanSquareMeters =
        std::sqrt(squaredElevationDeviationSum / static_cast<double>(state.cells.size()));
    if (currentTest.verbose) {
        std::printf("  [quiescent-basin] 100 steps RMS=%.3e m maxDischarge=%.3e m^2/s volErr=%.3e\n",
                    surfaceRootMeanSquareMeters, maximumUnitDischarge, maximumVolumeError);
    }
    requireSimulationCondition(failures, surfaceRootMeanSquareMeters < 1.0e-12,
                               "Unforced flat closed molten basin remains at rest (RMS < 1e-12 m across 100 steps)");
    requireSimulationCondition(failures, maximumUnitDischarge < 1.0e-12,
                               "Unforced flat closed molten basin develops zero discharge (< 1e-12 m^2/s)");
    requireSimulationCondition(failures, maximumVolumeError < 1.0e-13,
                               "Unforced flat closed basin conserves volume to < 1e-13");
}

void checkKnownImpulseAndMultiSubstepLedgerAggregation(int& failures) {
    constexpr std::uint32_t cellCount = 64U;
    constexpr double spacingMeters = 2.0;
    auto graph = buildRegularGridSurfaceFlowGraph(cellCount, 1U, spacingMeters);
    requireSimulationCondition(failures, graph.has_value(), "Ledger aggregation 1D graph builds cleanly");
    if (!graph) {
        return;
    }

    SurfaceFlowState state{};
    state.cells.resize(cellCount);
    state.edgeUnitDischargesSquareMetersPerSecond.assign(graph->edges.size(), 0.0);
    for (std::uint32_t index = 0U; index < cellCount; ++index) {
        const double coordinateMeters = static_cast<double>(index) * spacingMeters;
        const double offsetMeters = coordinateMeters - 64.0;
        const double bumpMeters = 0.25 * std::exp(-(offsetMeters * offsetMeters) / (12.0 * 12.0));
        auto cell = makeSilicateLikeCell(0.0, 6.0 + bumpMeters, 1850.0);
        cell.tidalPotentialJoulesPerKilogram = -0.02 * offsetMeters;
        cell.solarIrradianceWattsPerSquareMeter = 600.0;
        cell.substrateTemperatureKelvin = 1950.0;
        cell.substrateConductanceWattsPerSquareMeterKelvin = 5.0;
        state.cells[index] = cell;
    }

    SurfaceFlowConfiguration configuration{};
    configuration.enableThermalEvolution = true;
    configuration.enablePhaseExchange = true;
    configuration.enableViscousHeating = true;

    SurfaceFlowWorkspace workspace{};
    std::vector<SurfaceFlowLedger> substeps;
    SurfaceFlowLedger incremental{};
    double manualRadiated = 0.0;
    double manualSolar = 0.0;
    double manualConduction = 0.0;
    double manualViscous = 0.0;
    double manualBoundary = 0.0;
    double manualSolidified = 0.0;
    double manualMaximumSubstepVolumeResidual = 0.0;
    std::uint32_t manualLinearIterations = 0U;
    for (int step = 0; step < 10; ++step) {
        auto ledger = evolveSurfaceFlow(*graph, state, 0.05, configuration, workspace);
        requireSimulationCondition(failures, ledger.has_value(), "Multi-substep impulse step succeeds");
        if (!ledger) {
            return;
        }
        manualRadiated += ledger->radiatedEnergyJoules;
        manualSolar += ledger->absorbedSolarEnergyJoules;
        manualConduction += ledger->substrateConductionEnergyJoules;
        manualViscous += ledger->viscousDissipationEnergyJoules;
        manualBoundary += ledger->boundaryVolumeFluxCubicMeters;
        manualSolidified += ledger->netSolidifiedVolumeCubicMeters;
        manualMaximumSubstepVolumeResidual =
            std::max(manualMaximumSubstepVolumeResidual, std::abs(ledger->volumeConservationResidualCubicMeters));
        manualLinearIterations += ledger->linearSolverIterations;
        substeps.push_back(*ledger);
        appendSurfaceFlowLedger(incremental, *ledger);
    }

    const SurfaceFlowLedger combined = combineSurfaceFlowLedgers(substeps);
    const auto closeRelative = [](double actual, double expected) {
        const double scale = std::max({std::abs(actual), std::abs(expected), 1.0});
        return std::abs(actual - expected) <= 1.0e-12 * scale;
    };
    requireSimulationCondition(failures, combined.substepCount == 10U && incremental.substepCount == 10U,
                               "Aggregated ledger tracks exact substep count");
    requireSimulationCondition(failures,
                               combined.linearSolverIterations == manualLinearIterations &&
                                   incremental.linearSolverIterations == manualLinearIterations,
                               "Aggregated ledger sums linear solver iterations across all substeps");
    requireSimulationCondition(failures,
                               closeRelative(combined.radiatedEnergyJoules, manualRadiated) &&
                                   closeRelative(incremental.radiatedEnergyJoules, manualRadiated) &&
                                   combined.radiatedEnergyJoules > 0.0,
                               "Aggregated ledger sums radiated energy across all substeps");
    requireSimulationCondition(
        failures,
        closeRelative(combined.absorbedSolarEnergyJoules, manualSolar) &&
            closeRelative(combined.substrateConductionEnergyJoules, manualConduction) &&
            closeRelative(combined.viscousDissipationEnergyJoules, manualViscous) &&
            closeRelative(combined.boundaryVolumeFluxCubicMeters, manualBoundary) &&
            closeRelative(combined.netSolidifiedVolumeCubicMeters, manualSolidified),
        "Aggregated ledger sums solar, conduction, viscous, boundary, and solidification fluxes");
    requireSimulationCondition(
        failures,
        combined.relativeVolumeConservationError < 1.0e-13 &&
            closeRelative(combined.maximumSubstepVolumeResidualCubicMeters, manualMaximumSubstepVolumeResidual),
        "Aggregated ledger checks both full-interval and worst-case per-substep volume residual");
}

void checkColdBedRemeltingHighCflAndThinFilmConservation(int& failures) {
    // 1. P0-6: 1 m of 1600 K lava over 50 m of cold 300 K accreted bed conserves total enthalpy to < 1e-12
    //    (zero 50x thermal energy creation!).
    auto singleCellGraph = buildRegularGridSurfaceFlowGraph(1U, 1U, 4.0);
    requireSimulationCondition(failures, singleCellGraph.has_value(), "P0-6 single-cell graph builds cleanly");
    if (!singleCellGraph) {
        return;
    }
    SurfaceFlowState remeltState{};
    auto remeltCell = makeSilicateLikeCell(50.0, 1.0, 1600.0);
    remeltCell.accretedBedThicknessMeters = 50.0;
    remeltCell.accretedBedTemperatureKelvin = 300.0;
    remeltCell.substrateTemperatureKelvin = 300.0;
    remeltState.cells.push_back(remeltCell);
    remeltState.edgeUnitDischargesSquareMetersPerSecond.clear();

    const double cellArea = singleCellGraph->cellAreasSquareMeters[0U];
    const auto computeColumnEnthalpy = [&](const SurfaceFlowCellState& cell) noexcept {
        const double mobileEnergy = cell.mobileDepthMeters * cell.densityKilogramsPerCubicMeter * cellArea *
                                    computeCellSpecificInternalEnergyJoulesPerKilogram(cell, cell.temperatureKelvin);
        const double bedTemperature = cell.accretedBedTemperatureKelvin > 0.0 ? cell.accretedBedTemperatureKelvin
                                                                              : cell.substrateTemperatureKelvin;
        const double bedEnergy = cell.accretedBedThicknessMeters * cell.densityKilogramsPerCubicMeter * cellArea *
                                 computeCellSpecificInternalEnergyJoulesPerKilogram(cell, bedTemperature);
        return mobileEnergy + bedEnergy;
    };
    const double initialColumnEnthalpy = computeColumnEnthalpy(remeltState.cells[0U]);
    SurfaceFlowConfiguration remeltConfiguration{};
    remeltConfiguration.enableThermalEvolution = false;
    remeltConfiguration.enablePhaseExchange = true;
    remeltConfiguration.enableViscousHeating = false;
    auto remeltLedger = evolveSurfaceFlow(*singleCellGraph, remeltState, 1.0, remeltConfiguration);
    requireSimulationCondition(failures, remeltLedger.has_value(), "Cold-bed remelting step succeeds");
    if (remeltLedger) {
        const double finalColumnEnthalpy = computeColumnEnthalpy(remeltState.cells[0U]);
        const double enthalpyRelativeError =
            std::abs(finalColumnEnthalpy - initialColumnEnthalpy) / std::max(initialColumnEnthalpy, 1.0);
        requireSimulationCondition(
            failures, enthalpyRelativeError < 1.0e-12 && remeltState.cells[0U].mobileDepthMeters < 2.0,
            "Cold-bed remelting conserves total column enthalpy to < 1e-12 and caps remelt by available superheat");
    }

    // 2. P0-7: High-CFL steep flow (CFL > 5) with heterogeneous density & temperature conserves mass & energy < 1e-12.
    auto rampGraph = buildRegularGridSurfaceFlowGraph(12U, 1U, 2.0);
    requireSimulationCondition(failures, rampGraph.has_value(), "P0-7 steep ramp graph builds cleanly");
    if (rampGraph) {
        SurfaceFlowState rampState{};
        rampState.cells.resize(12U);
        rampState.edgeUnitDischargesSquareMetersPerSecond.assign(rampGraph->edges.size(), 0.0);
        double initialMass = 0.0;
        double initialEnergy = 0.0;
        for (std::uint32_t index = 0U; index < 12U; ++index) {
            const double bedMeters = 24.0 - 2.0 * static_cast<double>(index);
            const double depthMeters = index == 0U ? 6.0 : (index < 6U ? 0.4 : 0.2);
            const double temperatureKelvin = 2000.0 - 30.0 * static_cast<double>(index);
            auto cell = makeSilicateLikeCell(bedMeters, depthMeters, temperatureKelvin);
            cell.densityKilogramsPerCubicMeter = 2700.0 + 40.0 * static_cast<double>(index);
            cell.liquidViscosityPascalSeconds = 0.5;
            rampState.cells[index] = cell;
            const double mass =
                depthMeters * rampGraph->cellAreasSquareMeters[index] * cell.densityKilogramsPerCubicMeter;
            initialMass += mass;
            initialEnergy += mass * computeCellSpecificInternalEnergyJoulesPerKilogram(cell, cell.temperatureKelvin);
        }
        SurfaceFlowConfiguration rampConfiguration{};
        rampConfiguration.enableThermalEvolution = false;
        rampConfiguration.enablePhaseExchange = false;
        rampConfiguration.enableViscousHeating = false;
        auto rampLedger = evolveSurfaceFlow(*rampGraph, rampState, 5.0, rampConfiguration);
        requireSimulationCondition(failures, rampLedger.has_value(), "High-CFL heterogeneous steep ramp step succeeds");
        if (rampLedger) {
            double finalMass = 0.0;
            double finalEnergy = 0.0;
            for (std::uint32_t index = 0U; index < 12U; ++index) {
                const auto& cell = rampState.cells[index];
                const double mass = cell.mobileDepthMeters * rampGraph->cellAreasSquareMeters[index] *
                                    cell.densityKilogramsPerCubicMeter;
                finalMass += mass;
                finalEnergy += mass * computeCellSpecificInternalEnergyJoulesPerKilogram(cell, cell.temperatureKelvin);
            }
            const double massError = std::abs(finalMass - initialMass) / std::max(initialMass, 1.0);
            const double energyError = std::abs(finalEnergy - initialEnergy) / std::max(initialEnergy, 1.0);
            requireSimulationCondition(
                failures, massError < 1.0e-12 && energyError < 1.0e-12,
                "High-CFL heterogeneous steep ramp conserves both total mass and total thermal enthalpy to < 1e-12");
        }
    }

    // 3. P0-8: Thin 1 mm film radiates true thermal mass (zero 25x phantom thermal mass fabrication).
    SurfaceFlowState thinState{};
    auto thinCell = makeSilicateLikeCell(0.0, 0.001, 1600.0);
    thinCell.substrateConductanceWattsPerSquareMeterKelvin = 0.0;
    thinState.cells.push_back(thinCell);
    const double thinMass = 0.001 * thinCell.densityKilogramsPerCubicMeter * cellArea;
    const double thinInitialEnergy =
        thinMass * computeCellSpecificInternalEnergyJoulesPerKilogram(thinCell, thinCell.temperatureKelvin);
    SurfaceFlowConfiguration thinConfiguration{};
    thinConfiguration.enableThermalEvolution = true;
    thinConfiguration.enablePhaseExchange = false;
    thinConfiguration.enableViscousHeating = false;
    thinConfiguration.minimumSurfaceThermalSkinMeters = 0.025;
    auto thinLedger = evolveSurfaceFlow(*singleCellGraph, thinState, 0.05, thinConfiguration);
    requireSimulationCondition(failures, thinLedger.has_value(), "Thin 1 mm film cooling step succeeds");
    if (thinLedger) {
        const double thinFinalEnergy = thinMass * computeCellSpecificInternalEnergyJoulesPerKilogram(
                                                      thinState.cells[0U], thinState.cells[0U].temperatureKelvin);
        const double energyBalanceResidual =
            std::abs((thinInitialEnergy - thinFinalEnergy) - thinLedger->radiatedEnergyJoules) /
            std::max(thinLedger->radiatedEnergyJoules, 1.0);
        requireSimulationCondition(
            failures, energyBalanceResidual < 1.0e-9,
            "Thin 1 mm fluid film conserves exact thermal energy against radiated flux (zero 25x phantom mass)");
    }
}

void checkSemiImplicitThetaSchemeWavePreservation(int& failures) {
    // Casulli & Cattani (1994): semi-implicit theta = 0.55 preserves < 1e-12 volume conservation, cuts numerical
    // amplitude decay dramatically vs backward Euler (theta = 1.0) on a 28 m standing/traveling wave, stays
    // unconditionally stable (non-amplifying), and reduces conjugate-gradient solver iterations.
    constexpr std::uint32_t cellCount = 140U; // 10 wavelengths at 28 m / 2 m = 14 cells per wavelength
    constexpr double cellSpacingMeters = 2.0;
    constexpr double wavelengthMeters = 28.0;
    constexpr double baseDepthMeters = 10.0;
    constexpr double gravityMetersPerSecondSquared = 9.81;
    constexpr double waveAmplitudeMeters = 0.15;
    constexpr double stepDurationSeconds = 0.05;
    constexpr int stepCount = 160; // 8.0 s (~2.8 wave periods)

    auto graph = buildRegularGridSurfaceFlowGraph(cellCount, 1U, cellSpacingMeters);
    requireSimulationCondition(failures, graph.has_value(), "Theta-scheme wave channel graph builds cleanly");
    if (!graph) {
        return;
    }

    const auto runStandingSinusoidalWave = [&](double requestedTheta) {
        SurfaceFlowState state{};
        state.cells.resize(cellCount);
        state.edgeUnitDischargesSquareMetersPerSecond.assign(graph->edges.size(), 0.0);
        const double wavenumber = (2.0 * 3.14159265358979323846) / wavelengthMeters;
        for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
            const double coordinateMeters = (static_cast<double>(cellIndex) + 0.5) * cellSpacingMeters;
            const double perturbationMeters = waveAmplitudeMeters * std::cos(wavenumber * coordinateMeters);
            auto cell = makeSilicateLikeCell(0.0, baseDepthMeters + perturbationMeters, 2200.0);
            cell.liquidViscosityPascalSeconds = 1.0e-3;
            cell.gravityMetersPerSecondSquared = gravityMetersPerSecondSquared;
            state.cells[cellIndex] = cell;
        }
        SurfaceFlowConfiguration configuration{};
        configuration.turbulentDragCoefficient = 0.0;
        configuration.freeSurfaceImplicitnessTheta = requestedTheta;
        configuration.enableThermalEvolution = false;
        configuration.enablePhaseExchange = false;
        configuration.enableViscousHeating = false;

        SurfaceFlowWorkspace workspace{};
        double maximumVolumeError = 0.0;
        double initialMechanicalEnergy = 0.0;
        double finalMechanicalEnergy = 0.0;
        std::uint64_t totalLinearIterations = 0U;
        const auto computeChannelWaveEnergy = [&]() {
            double potentialEnergy = 0.0;
            for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
                const double deviation = state.cells[cellIndex].mobileDepthMeters - baseDepthMeters;
                potentialEnergy += 0.5 * gravityMetersPerSecondSquared * deviation * deviation * cellSpacingMeters;
            }
            double kineticEnergy = 0.0;
            for (std::size_t edgeIndex = 0U; edgeIndex < graph->edges.size(); ++edgeIndex) {
                const double discharge = state.edgeUnitDischargesSquareMetersPerSecond[edgeIndex];
                kineticEnergy += 0.5 * (discharge * discharge / baseDepthMeters) * cellSpacingMeters;
            }
            return potentialEnergy + kineticEnergy;
        };
        initialMechanicalEnergy = computeChannelWaveEnergy();
        bool allStepsSucceeded = true;
        for (int stepIndex = 0; stepIndex < stepCount; ++stepIndex) {
            auto ledger = evolveSurfaceFlow(*graph, state, stepDurationSeconds, configuration, workspace);
            if (!ledger) {
                allStepsSucceeded = false;
                break;
            }
            maximumVolumeError = std::max(maximumVolumeError, ledger->relativeVolumeConservationError);
            totalLinearIterations += ledger->linearSolverIterations;
        }
        finalMechanicalEnergy = computeChannelWaveEnergy();
        const double retainedAmplitudeRatio = std::sqrt(std::max(finalMechanicalEnergy, 0.0) / initialMechanicalEnergy);
        struct Outcome {
            bool succeeded = false;
            double maximumVolumeError = 1.0;
            double retainedAmplitudeRatio = 0.0;
            std::uint64_t totalLinearIterations = 0U;
        };
        return Outcome{allStepsSucceeded, maximumVolumeError, retainedAmplitudeRatio, totalLinearIterations};
    };

    const auto backwardEulerOutcome = runStandingSinusoidalWave(1.0);
    const auto semiImplicitOutcome = runStandingSinusoidalWave(0.55);
    const auto lowDissipationOutcome = runStandingSinusoidalWave(0.51);
    const auto clampedLowOutcome = runStandingSinusoidalWave(0.10);

    if (currentTest.verbose) {
        std::printf("  [theta-scheme] theta=1.00 ampRatio=%.4f iters=%llu volErr=%.3e | "
                    "theta=0.55 ampRatio=%.4f iters=%llu volErr=%.3e | "
                    "theta=0.51 ampRatio=%.4f iters=%llu volErr=%.3e | theta=0.10(clamped) ampRatio=%.4f\n",
                    backwardEulerOutcome.retainedAmplitudeRatio,
                    static_cast<unsigned long long>(backwardEulerOutcome.totalLinearIterations),
                    backwardEulerOutcome.maximumVolumeError, semiImplicitOutcome.retainedAmplitudeRatio,
                    static_cast<unsigned long long>(semiImplicitOutcome.totalLinearIterations),
                    semiImplicitOutcome.maximumVolumeError, lowDissipationOutcome.retainedAmplitudeRatio,
                    static_cast<unsigned long long>(lowDissipationOutcome.totalLinearIterations),
                    lowDissipationOutcome.maximumVolumeError, clampedLowOutcome.retainedAmplitudeRatio);
    }

    requireSimulationCondition(failures,
                               backwardEulerOutcome.succeeded && semiImplicitOutcome.succeeded &&
                                   lowDissipationOutcome.succeeded && clampedLowOutcome.succeeded,
                               "Semi-implicit theta-scheme steps succeed across [0.5, 1.0] and clamped inputs");
    requireSimulationCondition(failures,
                               semiImplicitOutcome.maximumVolumeError < 1.0e-12 &&
                                   lowDissipationOutcome.maximumVolumeError < 1.0e-12,
                               "Semi-implicit theta = 0.55 and 0.51 conserve volume to < 1e-12");
    requireSimulationCondition(
        failures,
        semiImplicitOutcome.retainedAmplitudeRatio > backwardEulerOutcome.retainedAmplitudeRatio * 2.0 &&
            semiImplicitOutcome.retainedAmplitudeRatio > 0.70 && semiImplicitOutcome.retainedAmplitudeRatio <= 1.001,
        "Semi-implicit theta = 0.55 preserves >2x amplitude vs theta = 1.0 without instability");
    requireSimulationCondition(
        failures,
        lowDissipationOutcome.retainedAmplitudeRatio > semiImplicitOutcome.retainedAmplitudeRatio &&
            lowDissipationOutcome.retainedAmplitudeRatio > 0.90 &&
            lowDissipationOutcome.retainedAmplitudeRatio <= 1.001,
        "Low-dissipation theta = 0.51 strictly improves wave preservation (> 90%) without energy amplification");
    requireSimulationCondition(
        failures, clampedLowOutcome.retainedAmplitudeRatio <= 1.005 && clampedLowOutcome.maximumVolumeError < 1.0e-12,
        "Out-of-range theta < 0.5 clamps safely to 0.5 without blowing up");
    requireSimulationCondition(failures,
                               semiImplicitOutcome.totalLinearIterations < backwardEulerOutcome.totalLinearIterations &&
                                   lowDissipationOutcome.totalLinearIterations <
                                       backwardEulerOutcome.totalLinearIterations,
                               "Semi-implicit theta = 0.55 and 0.51 reduce conjugate-gradient linear iterations");
}

} // namespace

void runSurfaceFlowConservationAndMultigridChecks(int& failures);

int runSurfaceFlowCoreTests() {
    int failures = 0;
    checkGravityWaveSpeed(failures);
    checkFreezingWaveIntoSolidifiedDune(failures);
    checkUnifiedDeepTimeEquipotentialLeveling(failures);
    checkDataDrivenViscosityAndShearHeating(failures);
    checkBitwiseMultiThreadDeterminism(failures);
    checkThinTroughThermalContinuityAndShoreFreezing(failures);
    checkZeroForcingQuiescentBasin(failures);
    checkKnownImpulseAndMultiSubstepLedgerAggregation(failures);
    checkColdBedRemeltingHighCflAndThinFilmConservation(failures);
    checkSemiImplicitThetaSchemeWavePreservation(failures);
    runSurfaceFlowConservationAndMultigridChecks(failures);
    return failures;
}

} // namespace derivean::simulation::test
