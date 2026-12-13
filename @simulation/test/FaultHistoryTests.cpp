#include "SimulationTestSupport.hpp"
#include "fault-history/fn/AdvectFault.hpp"
#include "fault-history/fn/FaultHistory.hpp"
#include "fault-history/fn/SurfaceContact.hpp"
#include "fault-response/fn/FaultResponse.hpp"
#include "planet-checkpoint/fn/FaultFields.hpp"
#include "silicate-strength/fn/SilicateStrength.hpp"
#include "silicate-thermal/fn/SilicateThermalState.hpp"
#include "time/fn/SimulationClockOperations.hpp"
#include "world-balance/fn/Quantities.hpp"

namespace derivean::simulation::test {
namespace {

void checkParallelStrips(int& failures) {
    // Gauge lengths 100 m. After cooling by 6 K and 0 K their free
    // lengths are 99.994 m and 100 m. The second strip is twice as stiff.
    // The common length is 99.998 m with equal and opposite forces.
    const auto first = planet::differentialContraction(-6., 0., 1., 2.);
    const auto second = planet::differentialContraction(0., -6., 2., 1.);
    requireSimulationNear(failures, "Cold strip extension from its free length", first * 100., 0.004, 1.e-16, "m");
    requireSimulationNear(failures, "Warm strip shortening from its free length", second * 100., -0.002, 1.e-16, "m");
    requireSimulationCondition(failures,
                               first == -2. * second && planet::differentialContraction(-6., -6., 1., 2.) == 0. &&
                                   planet::differentialContraction(-6., 0., 1., 0.) == 0.,
                               "Balance force and admit free contraction");

    const auto sample = planet::silicateThermalState(300000., 0.).value();
    const auto strength = planet::silicateStrength(sample, 0., 1.).value();
    const auto load = [&](double cooling) {
        const double strain = planet::differentialContraction(-cooling, 0., 1., 1.);
        return planet::advanceFaultResponse({}, {strain * 100., 0., 0., 100., 1., strength, 0.}).value();
    };
    // 73 GPa times 5e-6 per K. Trial tension at 3 K = 1.095 MPa, less
    // than 1.1 MPa. At 4 K it reaches 1.46 MPa and the free opening is 2 mm.
    const auto parted = load(4.);
    requireSimulationCondition(failures, !load(3.).response.fractured && parted.tensileFailure && !parted.shearFailure,
                               "Compare 3 K and 4 K differential cooling");
    requireSimulationNear(failures, "Relaxation over 1 s at 300 K is below 1e-12", parted.response.openingMeters, 0.002,
                          2.e-15, "m");
}

void checkSurfaceShear(int& failures) {
    const auto grid = world::buildWorldGrid(4, std::array{1.e6, 2.e6}, 1.e6);
    const auto sample = planet::silicateThermalState(300000., 0.).value();
    const auto strength = planet::silicateStrength(sample, 0., 1.).value();
    const world::Vector3Double up{1., 0., 0.};
    const world::Vector3Double normal{0., 1., 0.};
    const planet::FaultMarker marker{.direction = up, .normal = normal, .lengthMeters = 100.};
    const auto cell = world::locateSurfaceCell(*grid, up);
    planet::FaultWorkspace workspace;
    workspace.temperatureChangeKelvin.assign(grid->totalCellCount, 0.);
    workspace.strength.assign(grid->totalCellCount, strength);
    workspace.motion.resize(grid->totalCellCount);
    workspace.motion[cell] = {.up = up, .east = normal, .north = {0., 0., 1.}, .eastNorthStrain = 6.e-5};
    const auto loading = planet::surfaceContactLoading(*grid, workspace, marker, cell, 1.).value();
    const auto sheared = planet::advanceFaultResponse({}, loading).value();
    // In-plane simple shear of 0.12 mm/m contains equal spin and symmetric
    // contributions. Stress uses both reciprocal gradients, slip removes spin.
    requireSimulationNear(failures, "G times engineering shear at 300 K for 1 s", sheared.trialShearStressPascals,
                          3504000., 1.e-5, "Pa");
    requireSimulationCondition(failures,
                               sheared.shearFailure && !sheared.tensileFailure && sheared.response.openingMeters == 0.,
                               "Trial shear exceeds 2.5 MPa without dilatation");
    requireSimulationNear(failures, "A 100 m corotating sample slips by the physical jump",
                          sheared.response.strikeSlipMeters, 0.006, 1.e-14, "m");

    workspace.motion[cell].eastNorthStrain = 0.;
    workspace.motion[cell].heightChangeGradient = {0., 0.00006, 0.};
    const auto tilt = planet::surfaceContactLoading(*grid, workspace, marker, cell, 1.).value();
    const auto lifted = planet::advanceFaultResponse({}, tilt).value();
    requireSimulationNear(failures, "Uplift has no reciprocal radial shear term", lifted.trialShearStressPascals,
                          1752000., 1.e-5, "Pa");
    requireSimulationCondition(failures, !lifted.response.fractured, "Uplift of 6 mm per 100 m stays bonded");
}

void checkMaterialFrame(int& failures) {
    const auto grid = world::buildWorldGrid(4, std::array{1.e6, 2.e6}, 1.e6);
    planet::FaultState initial;
    initial.markers.resize(grid->totalCellCount);
    const auto at = [](double angle) {
        return world::Vector3Double{std::cos(angle), std::sin(angle), 0.};
    };
    const auto middle = std::numbers::pi / 4.;
    const auto direction = at(middle - 0.001);
    const auto owner = world::locateSurfaceCell(*grid, direction);
    initial.markers[owner] = {
        .direction = direction,
        .normal = {0., 0., -1.},
        .response = {.openingMeters = 0.25, .strikeSlipMeters = -1., .verticalSlipMeters = 0.5, .fractured = true},
        .firstFailure = {1.e17, 0.125},
        .lengthMeters = 6000.,
        .depthMeters = 25.,
        .accumulatedSlipMeters = 2.,
        .tensileFailure = true};
    const time::SimulationClock now{1.e17, 0.25};
    requireSimulationCondition(
        failures, planet::validFaultState(initial, *grid, now) && !planet::validFaultState(initial, *grid, {1.e17, 0.}),
        "Preserve first failure at a subsecond split clock");
    auto carried = initial;
    planet::advectFault(carried.markers[owner], {0., 0., 0.002});
    const auto other = world::locateSurfaceCell(*grid, at(middle + 0.001));
    requireSimulationCondition(failures,
                               owner / 16 != other / 16 &&
                                   world::locateSurfaceCell(*grid, carried.markers[owner].direction) == other,
                               "An advected centre changes panel without changing marker identity");

    world::archive::Encoder saved;
    planet::faultFields(saved, carried);
    world::archive::Decoder archive{saved.bytes};
    planet::FaultState restored;
    restored.markers.resize(grid->totalCellCount);
    planet::faultFields(archive, restored);
    archive.finish();
    requireSimulationCondition(failures, planet::sameFaultState(restored, carried), "Every material field round trips");
    const auto balance = world::makeBalance(1., 300000.).value();
    planet::SilicateColumnState columns;
    columns.energyCounts.resize(grid->totalCellCount, balance.internalEnergy);
    columns.massCounts.resize(grid->totalCellCount, balance.mass);
    columns.heightMeters.resize(grid->totalCellCount, 3.);
    const auto survey = planet::surveyFaults(*grid, columns, restored);
    requireSimulationCondition(failures,
                               survey && survey->traces.size() == 1 && survey->traces.front().markerIndex == owner &&
                                   survey->traces.front().cellIndex == other &&
                                   survey->traces.front().strikeSlipMeters == -1. &&
                                   survey->traces.front().verticalSlipMeters == 0.5 &&
                                   survey->tracesByCell[owner].size() == 1 && survey->tracesByCell[other].size() == 1,
                               "One restored section crosses two panels with the original slip components");
    if (survey && !survey->traces.empty()) {
        const auto& trace = survey->traces.front();
        requireSimulationNear(failures, "Analytic wall centre beyond the seam, including 3 m uplift",
                              trace.frame.originMeters.coordinateY, 1000003. * std::sin(middle + 0.001), 1.e-9, "m");
    }

    planet::MantleFlow flow;
    flow.start = now;
    flow.openingFaults = std::make_shared<const planet::FaultState>(initial);
    flow.faults = std::make_shared<const planet::FaultState>(restored);
    planet::FaultWorkspace workspace;
    requireSimulationCondition(failures,
                               planet::beginFaultHistory(workspace, *grid, &flow, now) &&
                                   planet::sameFaultState(workspace.state, initial) &&
                                   planet::beginFaultHistory(workspace, *grid, &flow, {1.e17, 0.5}) &&
                                   planet::sameFaultState(workspace.state, restored),
                               "A partial interval restarts before transport");
    restored.markers[owner].normal = restored.markers[owner].direction;
    requireSimulationCondition(failures,
                               !planet::validFaultState(restored, *grid, now) &&
                                   !planet::beginFaultHistory(workspace, *grid, nullptr, now),
                               "Reject a collapsed basis and missing history");
}

} // namespace

int runFaultHistoryTests() {
    int failures{};
    checkParallelStrips(failures);
    checkSurfaceShear(failures);
    checkMaterialFrame(failures);
    return failures;
}

} // namespace derivean::simulation::test
