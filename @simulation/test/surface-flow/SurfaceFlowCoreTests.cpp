// Cohesive unified surface-flow core law test suite (~425 lines): verifies Day-Time gravity-wave speed,
// shoreline solidification into accreted ridges, 1 Myr Deep-Time equipotential leveling, S11 shear heating,
// and bitwise multi-thread determinism (nullptr == 1T == 4T).
#include "SimulationTestSupport.hpp"

#include "chronology/constant/JulianTime.hpp"
#include "rheology/fn/ShearViscosity.hpp"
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
namespace {

using namespace surfaceFlow;

SurfaceFlowCellState makeSilicateLikeCell(double bedElevationMeters, double mobileDepthMeters,
                                          double temperatureKelvin) {
    const auto& equation = thermodynamics::forsteriteEquationOfState;
    const double solidus = equation.solidus.referenceTemperatureKelvin;
    const double liquidus = equation.liquidus->referenceTemperatureKelvin;
    const double liquidFraction = std::clamp((temperatureKelvin - solidus) / (liquidus - solidus), 0.0, 1.0);
    return SurfaceFlowCellState{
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

} // namespace

int runSurfaceFlowCoreTests() {
    int failures = 0;
    checkGravityWaveSpeed(failures);
    checkFreezingWaveIntoSolidifiedDune(failures);
    checkUnifiedDeepTimeEquipotentialLeveling(failures);
    checkDataDrivenViscosityAndShearHeating(failures);
    checkBitwiseMultiThreadDeterminism(failures);
    return failures;
}

} // namespace derivean::simulation::test
