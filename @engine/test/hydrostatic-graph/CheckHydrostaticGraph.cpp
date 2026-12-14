#include "CheckHydrostaticGraph.hpp"
#include "HeatTransfer.hpp"
#include "calculation-acceptance/Expect.hpp"
#include "hydrostatic-analytical/ControlMaterial.hpp"
#include "hydrostatic-thermal/ThermalInput.hpp"
#include "hydrostatic/fn/InitializePlanet.hpp"
#include "initial-planet/CheckInitialBalance.hpp"
#include "thermodynamics/constant/ComponentKeys.hpp"
#include <array>
#include <chrono>
#include <cstdio>
#include <format>
#include <limits>

namespace derivean::engine::test {
namespace hydrostaticControl {
namespace {
namespace model = simulation::hydrostatic;
namespace clock = simulation::time;
using execution::executeSample;
using execution::ExecutionStatus;
using hydrostatic::Store;
constexpr double forceLimit = 1. / 3;

model::RadialInput iron(double temperatureKelvin) {
    namespace reference = simulation::test::hydrostaticReference;
    auto input = reference::thermalInput(reference::Profile::solidIron, 4);
    input.layers.front().temperatureKelvin = temperatureKelvin;
    return input;
}

void checkEmpty(Store& store, WorkQueue& workers) {
    require(!store.read(), "a new store fabricated a planet or a clock");
    auto pending = hydrostatic::beginPlanetInitialization(store, {}, 2, iron(1500), 0, 0, forceLimit);
    require(executeSample(pending, workers, 1) == ExecutionStatus::paused && !store.read() &&
                pending.counts.repetitions == 1 && pending.counts.evaluations == 1,
            "first sweep did not stay private");
    auto invalid = hydrostatic::beginPlanetInitialization(store, {}, 0, iron(1500), 0, 0, forceLimit);
    require(!executeSample(invalid, workers) && executeSample(pending, workers, 1) == ExecutionStatus::paused &&
                pending.counts.evaluations == 2 && !store.read(),
            "invalid initial clock displaced valid paused work");
    auto unsupported = hydrostatic::initializePlanet(store, {}, workers, 2, iron(1.e5), 0, 0, forceLimit);
    require(!unsupported && unsupported.error().reason.contains("100000 K") && !executeSample(pending, workers) &&
                !pending.working && !store.read(),
            "rejected empty-store attempt left a planet or revived older work");

    // A slowly converging test law must be allowed to exceed the default S03 budget of 32 sweeps.
    namespace analytical = simulation::test::hydrostaticAnalytical;
    auto input = analytical::controlInput(analytical::Control::polytrope, 16);
    input.maximumIterations = 40;
    auto longAttempt = hydrostatic::beginPlanetInitialization(store, {}, 2, input, 0, 0, forceLimit);
    const auto rejected = executeSample(longAttempt, workers);
    require(!rejected && rejected.error().occurrence.iteration == 40 &&
                rejected.error().reason.contains("iteration limit") && longAttempt.counts.repetitions == 39 &&
                longAttempt.counts.evaluations == 40 && !store.read(),
            "graph did not honor the radial iteration budget");
}

void checkRejections(Store& store, WorkQueue& workers) {
    const auto base = store.read();
    require(base->time.mode == clock::TimeMode::DayTime && base->time.elapsedSeconds > 0,
            "missing Day Time rollback control");
    const auto reject = [&](model::RadialInput input, double tolerance, std::string_view reason,
                            std::string_view location = "q=[") {
        const auto estimate = input.initialCentralPressurePascals;
        auto result = hydrostatic::initializePlanet(store, base, workers, 2, std::move(input), 0, 0, tolerance);
        if (result) {
            throw std::runtime_error(std::format("Expected rejection for {} at estimate {} Pa, published {} m, {} Pa",
                                                 reason, estimate, result->radial.radiusMeters,
                                                 result->radial.centralPressurePascals));
        }
        require(store.read() == base, "failed replacement advanced or reset the published sample");
        const auto& text = result.error().reason;
        require(text.contains(reason) && text.contains(location) && text.contains(" Pa") && text.contains(" K"), text);
        std::printf("S06 rejected | %s\n", text.c_str());
        return text;
    };
    // A pressure estimate cannot choose between solid phases or resolve a partial melt.
    using simulation::thermodynamics::forsteriteComponent;
    using simulation::thermodynamics::ironComponent;
    const auto ambiguous = [&](world::ComponentMass inventory, std::size_t shellCount, double temperatureKelvin,
                               std::array<double, 2> estimatesPascals, std::string_view location) {
        auto input = iron(temperatureKelvin);
        input.inventory.front() = inventory;
        auto& layer = input.layers.front();
        layer.components.front().component = inventory.component;
        layer.shellCount = shellCount;
        for (double estimate : estimatesPascals) {
            input.initialCentralPressurePascals = estimate;
            reject(input, forceLimit, "Distinct hydrostatic equilibria", location);
        }
    };
    ambiguous({ironComponent, 1.e22}, 4, 961, {3.e9, 5.e9}, "q=[0.015625, 0.125]");
    ambiguous({ironComponent, 1.e22}, 8, 940, {3.e9, 5.e9}, "q=[0, 0.001953125]");
    ambiguous({ironComponent, 1.6014083965729563e23}, 1, 634.00383140020779, {27023873597.754761, 27024414080.631546},
              "q=[0, 1]");
    ambiguous({ironComponent, 4.4676095285266996e24}, 1, 3727.6905019997444, {351310356770.81189, 351317383048.21014},
              "q=[0, 1]");
    ambiguous({forsteriteComponent, 1.e24}, 4, 2672, {25.e9, 45.e9}, "q=[");
    ambiguous({forsteriteComponent, 2.7686614438136977e24}, 1, 2668.3409835341231,
              {61615047953.36039, 68100842474.766747}, "q=[0, 1]");

    auto shortAttempt = iron(1500);
    shortAttempt.maximumIterations = 1;
    reject(std::move(shortAttempt), forceLimit, "iteration limit");
    reject(iron(1.e5), forceLimit, "100000 K");
    reject(iron(1500), 1. / 6, "relative force residual");
    auto thin = iron(1500);
    thin.layers.front().shellCount = 1;
    thin.layers.resize(3, thin.layers.front());
    thin.layers[0].outerMassFraction = 0.5;
    thin.layers[1].outerMassFraction = 0.51;
    const auto gravityError = reject(thin, forceLimit, "refinement budget", "q=[0.5, 0.51");
    require(gravityError.contains("pair 20, 21") && gravityError.contains("1500 K") &&
                !gravityError.contains("at point 20"),
            gravityError);
    thin.layers[1].outerMassFraction = 0.5 + 1.e-8;
    reject(std::move(thin), forceLimit, "at shell 1 q=[0.5,");

    // The test-only density law has no S04 component. Even converged shells cannot become published matter.
    namespace analytical = simulation::test::hydrostaticAnalytical;
    reject(analytical::controlInput(analytical::Control::incompressible, 4), forceLimit, "Material point 0");

    // A recoverable volume at a different prescribed temperature must fail before gravity is accepted.
    auto inconsistent = iron(1500);
    inconsistent.material = [](model::MaterialRequest request) {
        request.temperatureKelvin += 1;
        return model::evaluateMaterial(request);
    };
    reject(std::move(inconsistent), forceLimit, "differs from S04");
}

void checkProjection(const hydrostatic::Initialization& initial, const model::RadialInput& input) {
    const auto& fields = *initial.sample->matter->fields;
    auto material = initial.material;
    const auto reject = [&](std::string_view expected) {
        auto check = model::binding::verifyProjection(fields, material, initial.layerByPoint, input, initial.radial);
        require(!check && check.error().contains(expected) && check.error().contains("point 0 q=["),
                "projection error missed or unlocated");
        material.front() = initial.material.front();
    };
    auto& point = material.front();
    point.pressurePascals += 1;
    reject("Pa");
    point.temperatureKelvin += 1;
    reject("K");
    point.densityKilogramsPerCubicMeter += 100;
    reject("kg/m³");
    point.components.front().liquidVolumeCubicMeters = std::numeric_limits<double>::quiet_NaN();
    reject("phase");
    point.components.front().liquidMassKilograms = std::numeric_limits<double>::quiet_NaN();
    reject("phase");
    point.internalEnergyJoules *= 2;
    reject("inventory");
    point.components.front().component += 1;
    reject("component");
    point.components.front().liquidMassKilograms += point.components.front().solidMassKilograms / 2;
    point.components.front().solidMassKilograms /= 2;
    reject("phase");

    auto altered = initial.radial;
    altered.shells.front().temperatureKelvin += 1;
    auto check = model::binding::verifyProjection(fields, material, initial.layerByPoint, input, altered);
    require(!check && check.error().contains("prescribed 1500 K at q=["), "unexpected radial temperature was accepted");
}

void run() {
    WorkQueue workers{2};
    Store store;
    checkEmpty(store, workers);
    std::size_t materialCalls = 0;
    auto input = iron(1500);
    input.material = [&](const model::MaterialRequest& request) {
        ++materialCalls;
        return model::evaluateMaterial(request);
    };
    const auto started = std::chrono::steady_clock::now();
    const auto initial = hydrostatic::initializePlanet(store, store.read(), workers, 2, input, 0, 0, forceLimit);
    const auto elapsed = std::chrono::duration<double>(std::chrono::steady_clock::now() - started);
    if (!initial) {
        throw std::runtime_error(initial.error().reason);
    }
    const auto& sample = initial->sample;
    const auto& fields = sample->matter->fields;
    const auto sweeps = initial->radial.diagnostics.iterations;
    require(sample == store.read() && sample->time == clock::deepTimeBoundary(0, 2).value() && fields->revision == 1 &&
                initial->material.size() == 200 && initial->balance.mechanics.field->fields == fields &&
                initial->balance.mechanics.volumes.size() == fields->extents.size() &&
                initial->balance.diagnostics.maximumRelativeForceResidual <= forceLimit && sweeps > 1 &&
                sweeps == initial->counts.evaluations && initial->counts.repetitions + 1 == sweeps &&
                initial->counts.acceptedIntervals == 1 && materialCalls == sweeps * initial->radial.shells.size(),
            "initialization did not publish exactly one verified time-zero sample");
    const auto callsAtPublication = materialCalls;
    std::printf("S06 | %zu points, %zu sweeps, %zu shell evaluations, %.6f s, force residual %.12g\n",
                fields->extents.size(), sweeps, materialCalls, elapsed.count(),
                initial->balance.diagnostics.maximumRelativeForceResidual);
    checkProjection(*initial, input);
    checkInitialBalance(store, workers, *initial, iron(1500), forceLimit);
    checkHeatTransfer(store, workers, *initial);
    require(materialCalls == callsAtPublication, "thermal evolution re-entered the initialization law");
    checkRejections(store, workers);

    const auto before = store.read();
    WorkQueue single;
    auto replacement = hydrostatic::beginPlanetInitialization(store, before, 3, iron(1500), 0,
                                                              initial->radial.radiusMeters, forceLimit);
    require(executeSample(replacement, single, 1) == ExecutionStatus::paused && store.read() == before,
            "replacement trial reset the existing clock");
    auto stale = hydrostatic::beginPlanetInitialization(store, sample, 2, iron(2400), 0, 0, forceLimit);
    require(!executeSample(stale, workers) && executeSample(replacement, single) == ExecutionStatus::committed &&
                replacement.published == store.read() &&
                replacement.published->time == clock::deepTimeBoundary(0, 3).value() &&
                replacement.published->matter->fields->revision == before->matter->fields->revision + 1 &&
                replacement.counts.evaluations == sweeps && !executeSample(replacement, single),
            "stale or closed replacement was accepted or invalidated the pending initialization");
    auto replay = *replacement.published->matter->fields;
    replay.revision = fields->revision;
    compareMatter(replay, *fields);
}
} // namespace
} // namespace hydrostaticControl

bool checkHydrostaticGraph() try {
    hydrostaticControl::run();
    std::puts("S06 | zero-time publication, rollback and persistent heat transfer PASS");
    return true;
} catch (const std::exception& failure) {
    std::fprintf(stderr, "S06 graph failed | %s\n", failure.what());
    return false;
}
} // namespace derivean::engine::test
