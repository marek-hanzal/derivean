#include "PulseCheckpointChecks.hpp"
#include "PulseChecks.hpp"
#include "SimulationTestSupport.hpp"
#include "insert-motion/fn/FaceMotion.hpp"
#include "silicate-stock/fn/LocalState.hpp"
#include "world-body/fn/Ownership.hpp"
#include "world-grid/fn/WorldGrid.hpp"
#include "world-layout/fn/PulseSupport.hpp"
#include "world-layout/fn/SampleMaterial.hpp"
#include "world-transfer/fn/PrepareTransfers.hpp"
#include "world-volume/fn/Volume.hpp"
#include <algorithm>
#include <stdexcept>

namespace derivean::simulation::test {
namespace {

using namespace magma;
using namespace world;
constexpr double radius = 6000.;
constexpr std::array axes{Vector3Double{1, 0, 0}, Vector3Double{0, 1, 0}, Vector3Double{0, 0, 1}};
constexpr MetricCube deeper{{radius - .25, 0., 0.}, axes, .125};
constexpr MetricCube shallower{{radius + .25, 0., 0.}, axes, .125};
constexpr MetricCube boundary{{radius, 0., 0.}, axes, .125};
constexpr double lowPressure = 2.e7;
constexpr double temperature = 3947.93;

std::pair<MaterialInventory, MagmaOcean> exchange(double highPressure, MetricCube source,
                                                  double adjacentOffsetMeters = 0.) {
    auto grid = buildWorldGrid(3, std::array{radius / 2., radius, 1.1 * radius}, radius);
    auto inventory =
        makeInventory(grid, materialCatalog(), {{{{"oxygen", .5}, {"silicon", .5}}}}, {"assembly"}).value();
    MagmaOcean ocean;
    for (const auto& cube : {deeper, shallower}) {
        const auto root = intersectCube(*grid, {}, cube).value().parts.at(0).address;
        const double pressure = cube.centerMeters.coordinateX < radius ? highPressure : lowPressure;
        const auto state = silicateAtPressure(pressure, temperature).value();
        const double mass = state.densityKilogramsPerCubicMeter * volumeCubicMeters(*grid, root);
        const auto balance = makeBalance(mass, mass * state.internalEnergyJoulesPerKilogram).value();
        const MaterialContribution owner{retainedSilicateIdentity(), {balance, 0, 0, root}};
        if (!assignMaterial(inventory, root, std::array{owner})) {
            throw std::runtime_error("Missing host stock");
        }
        auto& layer = ocean.layers.emplace_back();
        layer.radialIndex = root.root[2];
        layer.shell.samplePressurePascals = pressure;
        layer.shell.referenceTemperatureKelvin = temperature;
        layer.shell.temperatureResponseToPotentialTemperature = 1.;
    }
    TransferInterval interval{0., 1., {{source, deeper}, {deeper, source}}};
    if (adjacentOffsetMeters > 0.) {
        auto adjacent = deeper;
        source.centerMeters.coordinateY += adjacentOffsetMeters;
        adjacent.centerMeters.coordinateY += adjacentOffsetMeters;
        interval.moves.push_back({source, adjacent});
        interval.moves.push_back({adjacent, source});
    }
    return {prepareTransfers(inventory, std::array{interval},
                             [](auto, auto) {
                                 return 0.;
                             })
                .value(),
            ocean};
}

QuantityCount totalEnergy(const MaterialInventory& inventory) {
    QuantityCount total{};
    for (const auto& [root, layout] : inventory.layouts) {
        for (const auto& insert : layout.inserts) {
            for (const auto& pulse : insert.outgoing) {
                total += pulse.kineticEnergy;
            }
        }
        for (const auto& portion : materialAt(inventory, root).portions) {
            total += portion.balance.internalEnergy;
        }
    }
    return total;
}

void checkWork(int& failures) {
    constexpr double highPressure = 2.2e9;
    auto [inventory, ocean] = exchange(highPressure, shallower);
    const auto address = inventory.history.back().route.recipient;
    const auto initial = portionAt(inventory, address);
    const auto volume = portionSupportCubicMeters(inventory, address);
    const auto energy = totalEnergy(inventory);
    const auto inner = silicateAtPressure(lowPressure, temperature).value();
    const auto outer = silicateAtPressure(highPressure, temperature).value();
    // Independently intersect both acoustic characteristics in pressure space.
    const double inside = 1. / (inner.densityKilogramsPerCubicMeter * inner.soundSpeedMetersPerSecond);
    const double outside = 1. / (outer.densityKilogramsPerCubicMeter * outer.soundSpeedMetersPerSecond);
    const double pressure = (inside * lowPressure + outside * highPressure) / (inside + outside);
    const double velocity = (lowPressure - pressure) * inside;
    requireSimulationNear(failures, "Inward wall speed",
                          insertFaceSpeedMetersPerSecond(inventory, ocean, address).value(), velocity, 1.e-8, "m/s");
    constexpr double seconds = 1.e-10;
    const double sweep = 6. * deeper.edgeMeters * deeper.edgeMeters * velocity * seconds;
    requireSimulationCondition(failures, advanceInserts(inventory, ocean, seconds),
                               "Acoustic response begins immediately");
    const auto after = portionAt(inventory, address);
    // Linearization over less than 1e-4 of an acoustic crossing.
    requireSimulationNear(failures, "Wall motion", portionSupportCubicMeters(inventory, address) - volume, sweep,
                          1.e-4 * std::abs(sweep), "m^3");
    requireSimulationNear(failures, "Pressure work",
                          internalEnergyJoules(after.balance) - internalEnergyJoules(initial.balance),
                          -pressure * sweep, 1.e-4 * std::abs(pressure * sweep), "J");
    requireSimulationCondition(
        failures,
        advanceInserts(inventory, ocean, .12) && portionAt(inventory, address).balance.mass == initial.balance.mass &&
            portionAt(inventory, address).balance.momentum == initial.balance.momentum &&
            totalEnergy(inventory) == energy && insertFaceSpeedMetersPerSecond(inventory, ocean, address) == 0.,
        "Opposite pressure work conserves exact counts through acoustic relaxation");
    const auto compressed = portionAt(inventory, address);
    const auto finalState =
        localState(compressed.balance, portionSupportCubicMeters(inventory, address), 0., ocean.layers.front().shell)
            .value();
    requireSimulationNear(failures, "Compressed pressure", finalState.pressurePascals, highPressure, .1, "Pa");
}

void checkArrival(int& failures) {
    auto [inventory, ocean] = exchange(2.2e9, shallower);
    const auto energy = totalEnergy(inventory);
    const auto root = intersectCube(*inventory.grid, {}, deeper)->parts.front().address;
    const auto outside = silicateAtPressure(2.2e9, temperature).value();
    const double seconds = 1.e-6;
    const double travel = seconds * outside.soundSpeedMetersPerSecond;
    const double face = deeper.centerMeters.coordinateX + .5 * deeper.edgeMeters;
    const auto sample = [&](double distance) {
        const auto& pulses = inventory.layouts.at(root).inserts.front().outgoing;
        const auto found = std::ranges::find_if(pulses, [&](const auto& pulse) {
            return containsPulsePoint(pulse, {face + distance, 0., 0.});
        });
        return found == pulses.end() ? nullptr : &*found;
    };
    requireSimulationCondition(failures, advanceInserts(inventory, ocean, seconds) && totalEnergy(inventory) == energy,
                               "Face motion stores the kinetic share once");
    const auto arriving = sample(.5 * travel);
    requireSimulationCondition(failures,
                               arriving && arriving->pressureChangePascals < 0. &&
                                   arriving->normalSpeedMetersPerSecond < 0. && arriving->kineticEnergy > 0 &&
                                   !sample(1.5 * travel),
                               "Rarefaction reaches only points in the acoustic cone");
    requireSimulationCondition(failures,
                               advanceInserts(inventory, ocean, seconds) && sample(1.5 * travel) &&
                                   !sample(2.5 * travel) && totalEnergy(inventory) == energy,
                               "A later step propagates the earlier front without repeating work");
}

void checkCut(int& failures) {
    auto [inventory, ocean] = exchange(4.e7, boundary);
    const auto energy = totalEnergy(inventory);
    const auto before = sampleMaterial(inventory, {}, deeper).value();
    requireSimulationCondition(failures, advanceInserts(inventory, ocean, 1.e-6),
                               "Advance a carried cut and its split counterpart together");
    pulses::checkSharedEmitter(failures, inventory, radius);
    const auto& layout = inventory.layouts.at(intersectCube(*inventory.grid, {}, deeper)->parts[0].address);
    const auto found = std::ranges::find_if(layout.inserts, [](const auto& entry) {
        return entry.cut.has_value();
    });
    if (found == layout.inserts.end()) {
        requireSimulationCondition(failures, false, "Retain the carried interface");
        return;
    }
    const auto& insert = *found;
    const auto after = sampleMaterial(inventory, {}, insert.cube).value();
    const double ratio = insert.cube.edgeMeters / deeper.edgeMeters;
    requireSimulationCondition(failures,
                               ratio < 1. && after.shares.size() == 2 && after.contacts.size() == 1 &&
                                   totalEnergy(inventory) == energy,
                               "A scaled curved contact has both owners and no additional boundary");
    requireSimulationNear(failures, "Dilated contact area", after.contacts.at(0).areaSquareMeters,
                          before.contacts.at(0).areaSquareMeters * ratio * ratio, 1.e-11, "m^2");
}

void checkRecoil(int& failures) {
    auto [inventory, ocean] = exchange(lowPressure, shallower);
    const auto root = intersectCube(*inventory.grid, {}, deeper)->parts.front().address;
    const auto view = materialAt(inventory, root);
    auto& host = writableBlock(inventory, root).portions[view.first].balance;
    const double mass = massKilograms(host);
    host.momentum = makeBalance(0., 0., {mass, 0., 0.})->momentum;
    auto wave = pulses::incident();
    const auto packet = makeBalance(0., 50., {10., 0., 0.}).value();
    wave.kineticEnergy = packet.internalEnergy;
    wave.momentum = packet.momentum;
    wave.originMeters = deeper.centerMeters;
    inventory.layouts.at(root).inserts.front().outgoing.push_back(wave);
    const auto energy = totalEnergy(inventory);
    double work = 0.;
    requireSimulationCondition(failures, advanceInserts(inventory, ocean, .001, &work),
                               "Unpaired incident momentum changes host speed on coarsening");
    // ΔK = v Δp + Δp²/(2m). Allow one internal energy quantum for rounding.
    requireSimulationNear(failures, "Recoil at 1 m/s with 10 kg m/s incoming", work, -10. - 50. / mass,
                          std::ldexp(1., -internalEnergyFractionBits), "J");
    requireSimulationCondition(failures, totalEnergy(inventory) - energy == makeBalance(0., work)->internalEnergy,
                               "Only recoil work changes the sum of heat and pulse kinetic energy");
}

void checkRollback(int& failures) {
    auto [inventory, ocean] = exchange(30.e9, shallower);
    const auto address = inventory.history.back().route.recipient;
    const auto prior = portionAt(inventory, address);
    const double volume = portionSupportCubicMeters(inventory, address);
    requireSimulationCondition(failures,
                               advanceInserts(inventory, ocean, 1.e-6) &&
                                   portionSupportCubicMeters(inventory, address) < volume &&
                                   portionAt(inventory, address).balance.internalEnergy > prior.balance.internalEnergy,
                               "A short, supported step starts compression");
    const auto accepted = portionAt(inventory, address);
    const auto support = portionSupportCubicMeters(inventory, address);
    requireSimulationCondition(failures,
                               !advanceInserts(inventory, ocean, 1.e-3) &&
                                   portionAt(inventory, address).balance == accepted.balance &&
                                   portionSupportCubicMeters(inventory, address) == support,
                               "An unsupported final state preserves the last completed step");
}

} // namespace

int runInsertMotionTests() {
    int failures = 0;
    pulses::checkSplit(failures);
    pulses::checkContact(failures);
    auto [active, materials] = exchange(2.2e9, shallower);
    pulses::checkCheckpoint(failures, std::move(active), materials, deeper);
    checkWork(failures);
    checkArrival(failures);
    auto [paired, ocean] = exchange(2.2e9, shallower, .15);
    const auto energy = totalEnergy(paired);
    requireSimulationCondition(failures,
                               advanceInserts(paired, ocean, 1.e-6) && advanceInserts(paired, ocean, .1) &&
                                   totalEnergy(paired) == energy,
                               "A pulse crossing another insert cannot disappear during a long observation");
    checkCut(failures);
    checkRecoil(failures);
    checkRollback(failures);
    return failures;
}
} // namespace derivean::simulation::test
