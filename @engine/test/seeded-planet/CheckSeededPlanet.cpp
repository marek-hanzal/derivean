#include "CheckSeededPlanet.hpp"
#include "Study.hpp"
#include "calculation-acceptance/CompletionOrder.hpp"
#include "initial-planet/CheckColumn.hpp"
#include "initial-planet/fn/InitializePlanet.hpp"
#include "planet-run/schema/Configuration.hpp"
#include "sample-time/fn/SampleTimeOperations.hpp"
#include "seeded-gravity/CheckGravitySources.hpp"
#include "seeded-planet/fn/InitializePlanet.hpp"
#include "seeded-replay/Continuation.hpp"
#include <charconv>
#include <chrono>
#include <cstdio>

namespace derivean::engine::test {
namespace seededStudy {
namespace {
constexpr auto stepCount = planetRun::Configuration{}.stepCount;

struct Grid {
    std::size_t shells;
    unsigned refinements;

    // Same S06 resolution budget as the S07 manual graph (docs/hydrostatic-balance.md).
    double forceLimit() const {
        return std::ldexp(1. / 3, -static_cast<int>(refinements));
    }
};

struct ObservedQueue {
    OrderedBatches scheduling;
    const seededPlanet::Store& store;
    std::size_t materialBatches = 0;

    void runBatch(std::size_t count, auto&& evaluate) {
        if (count > 1) {
            ++materialBatches;
        }
        scheduling.runBatch(count, [&](std::size_t point) {
            if (point == 0 || point + 1 == count) {
                require(!store.read(), "S08 exposed a partial planet inside an initialization batch");
            }
            evaluate(point);
        });
        require(!store.read(), "S08 exposed a partial planet before the last check");
    }
};

template <typename Number> Number parse(std::string_view input) {
    Number parsed{};
    const auto conversion = std::from_chars(input.data(), input.data() + input.size(), parsed);
    require(conversion.ec == std::errc{} && conversion.ptr == input.data() + input.size(),
            std::format("Invalid S08 argument '{}'", input));
    return parsed;
}

initialPlanet::Initialization baseline(Grid grid) {
    initialPlanet::Store store;
    WorkQueue caller;
    const auto start = std::chrono::steady_clock::now();
    auto result = initialPlanet::initializePlanet(store, {}, caller, stepCount, {}, grid.shells, grid.refinements, 0,
                                                  grid.forceLimit());
    if (!result) {
        throw std::runtime_error("S07 reference failed: " + result.error().reason);
    }
    const std::chrono::duration<double> elapsed = std::chrono::steady_clock::now() - start;
    require(result->planet.sample && result->planet.sample == store.read(), "S07 reference was not published");
    checkColumn(*result, grid.refinements);
    std::printf("S07 reference | %zu points, one worker, %.6f s\n", result->planet.material.size(), elapsed.count());
    return std::move(*result);
}

Initialization measure(Grid grid, std::size_t threads, Settings settings,
                       const initialPlanet::Initialization* original = nullptr,
                       CompletionOrder order = CompletionOrder::unrestricted) {
    seededPlanet::Store store;
    WorkQueue workers{threads};
    ObservedQueue batches{{workers, order}, store};
    const auto label = std::format("seed {} amplitude {:.17g} length {:.17g} m | {} shells refinement {} workers {} {}",
                                   settings.seed, settings.amplitude, settings.lengthMeters, grid.shells,
                                   grid.refinements, threads, order == CompletionOrder::reverse ? "reverse" : "native");
    const auto start = std::chrono::steady_clock::now();
    auto result = seededPlanet::initializePlanet(store, {}, batches, stepCount, {}, grid.shells, grid.refinements, 0,
                                                 grid.forceLimit(), settings);
    const std::chrono::duration<double> elapsed = std::chrono::steady_clock::now() - start;
    if (!result) {
        require(!store.read(), "S08 rejected a planet after publishing it");
        throw std::runtime_error(std::format("{} after {:.6f} s | {}", label, elapsed.count(), result.error().reason));
    }
    require(result->sample && result->sample == store.read() && result->sample->matter &&
                result->sample->matter->fields && fields(*result).revision == 1 &&
                result->sample->time == simulation::time::deepTimeBoundary(0, stepCount).value(),
            label + " failed to publish exactly one new time-zero revision");
    const auto& recorded = result->settings;
    require(result->parameters == simulation::initialPlanet::Parameters{} && recorded.seed == settings.seed &&
                recorded.amplitude == settings.amplitude && recorded.lengthMeters == settings.lengthMeters &&
                result->version == simulation::initialMixing::algorithmVersion && result->shellCount == grid.shells &&
                result->surfaceRefinements == grid.refinements && result->emptyMarginMeters == 0 &&
                result->maximumRelativeForceResidual == grid.forceLimit(),
            label + " inconsistent reproduction metadata");
    const auto count = fields(*result).extents.size();
    compare(static_cast<double>(count),
            std::ldexp(20. * (3. * grid.shells - 2.), 2 * static_cast<int>(grid.refinements)),
            "S08 selected S01 point count");
    std::printf("S08 v%u %s | %zu points, %.6f s, largest batch %zu, fields %zu bytes, index %zu bytes\n",
                result->version, label.c_str(), count, elapsed.count(), batches.scheduling.largestBatch,
                world::materialStorageBytes(fields(*result)), world::indexStorageBytes(*result->sample->matter));
    require(batches.materialBatches >= 2 && batches.scheduling.largestBatch == count,
            "S08 did not visit the source and final material with the selected scheduler");
    inspect(*result, original);
    if (settings.amplitude == 0) {
        checkRest(*result);
    }
    return std::move(*result);
}

void checkForceLimit(Grid grid, const initialPlanet::Initialization& initial) {
    seededPlanet::Store store(*initial.planet.sample);
    WorkQueue workers{2};
    const auto& balance = initial.planet.balance;
    require(balance.corners.has_value(), "S07 missing acceleration limit");
    const auto corner = balance.corners->maximumRelativeResidual;
    const auto volume = balance.diagnostics.maximumRelativeForceResidual;
    const auto limit = std::max(corner, volume);
    const auto replace = [&](double maximum) {
        return seededPlanet::initializePlanet(store, store.read(), workers, stepCount, initial.parameters, grid.shells,
                                              grid.refinements, 0, maximum, {42});
    };
    const auto accepted = replace(limit);
    if (!accepted) {
        throw std::runtime_error("S08 force residual on its limit was rejected | " + accepted.error().reason);
    }
    const auto retained = store.read();
    require(retained == accepted->sample && retained->matter->fields->revision == 2,
            "S08 replacement did not publish at the force limit");
    const auto lower = std::nextafter(limit, 0.);
    const auto rejected = replace(lower);
    const auto expected =
        corner > volume
            ? std::format("corner residual {} exceeds {} at point {} corner {}", corner, lower,
                          balance.corners->worstPoint, balance.corners->worstCorner)
            : std::format("force residual {} exceeds {} at point {}", volume, lower, balance.diagnostics.worstPoint);
    require(!rejected && store.read() == retained && rejected.error().reason.contains(expected),
            rejected ? "S08 published below the measured force limit" : rejected.error().reason);
    std::printf("S08 force boundary | accepted %.17g, retained revision 2 at %.17g | %s\n", limit, lower,
                rejected.error().reason.c_str());
}

void study(Grid grid, std::size_t threads) {
    require(threads >= 2, "S08 study needs at least two workers for comparison with one");
    const auto reference = baseline(grid);
    constexpr Settings settings{42};
    const auto control = measure(grid, threads, {settings.seed, 0}, &reference);
    const auto regular = measure(grid, threads, settings, &reference);
    const double nearby = measureVariation(regular);
    require(nearby < 1,
            std::format("seed 42 nearby squared contrast {:.12g} expected below independent draws", nearby));
    checkReintegratedGravity(regular);
    checkReorderedExchange(reference, regular);
    for (const auto order : {CompletionOrder::unrestricted, CompletionOrder::reverse}) {
        const auto replay = measure(grid, order == CompletionOrder::reverse ? threads : 1, settings, &reference, order);
        compareMatter(fields(replay), fields(regular));
        require(replay.sample->time == regular.sample->time, "S08 replay changed time");
    }
    const auto seedZero = measure(grid, threads, {0}, &reference);
    measureVariation(seedZero);
    const auto seedFortyThree = measure(grid, threads, {43}, &reference);
    measureVariation(seedFortyThree);
    auto reduced = settings;
    reduced.amplitude *= 0.5;
    const auto half = measure(grid, threads, reduced, &reference);
    measureVariation(half);
    checkResponse(control, regular, half, seedZero, seedFortyThree);
    for (const double factor : {0.5, 2.}) {
        auto resized = settings;
        resized.lengthMeters *= factor;
        const auto changed = measure(grid, threads, resized, &reference);
        const double contrast = measureVariation(changed);
        require(std::abs(contrast - nearby) > 64 * epsilon,
                std::format("S08 unchanged normalized contrast {:.12g} vs {:.12g}", contrast, nearby));
        std::printf("S08 length factor %.2g | closest normalized contrast %.12g -> %.12g\n", factor, nearby, contrast);
    }
    std::puts("S08 study PASS");
}
} // namespace
} // namespace seededStudy

void checkSeededControls() {
    using namespace seededStudy;
    checkGravitySources();
    constexpr Grid small{2, 0};
    const auto original = baseline(small);
    checkForceLimit(small, original);
    measure(small, 2, {42, 0}, &original);
    const auto mixed = measure(small, 2, {42}, &original);
    checkReintegratedGravity(mixed);
    checkReorderedExchange(original, mixed);
    measureVariation(mixed);
    checkSeededContinuation();
}

bool checkSeededPlanet(std::span<char*> arguments) try {
    using namespace seededStudy;
    constexpr std::string_view usage =
        "Expected --seeded-planet <shells> <refinements> <workers> or "
        "(--seeded-reference | --seeded-gravity) <shells> <refinements> <workers> <seed> [amplitude [lengthMeters]]";
    require(arguments.size() >= 4, usage);
    const std::string_view mode = arguments.front();
    const Grid grid{parse<std::size_t>(arguments[1]), parse<unsigned>(arguments[2])};
    const auto threads = parse<std::size_t>(arguments[3]);
    require(grid.shells >= 2 && grid.refinements < 16 && threads > 0, usage);
    if (mode == "--seeded-planet" && arguments.size() == 4) {
        study(grid, threads);
    } else {
        require((mode == "--seeded-reference" || mode == "--seeded-gravity") && arguments.size() >= 5 &&
                    arguments.size() <= 7,
                usage);
        Settings settings{parse<std::uint64_t>(arguments[4])};
        if (arguments.size() >= 6) {
            settings.amplitude = parse<double>(arguments[5]);
        }
        if (arguments.size() == 7) {
            settings.lengthMeters = parse<double>(arguments[6]);
        }
        const auto result = measure(grid, threads, settings);
        if (mode == "--seeded-gravity") {
            checkReintegratedGravity(result);
        }
    }
    return true;
} catch (const std::exception& failure) {
    std::fflush(stdout);
    std::fprintf(stderr, "S08 study failed | %s\n", failure.what());
    return false;
}
} // namespace derivean::engine::test
