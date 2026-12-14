#include "planetary-light/CheckPlanetaryLight.hpp"
#include "astronomy/fn/MakeInitialOrbitConfiguration.hpp"
#include "astronomy/fn/PlanetaryAstronomy.hpp"
#include "astronomy/schema/PlanetSkyAstronomyState.hpp"
#include "matter/fn/MaterialFields.hpp"
#include "planet-archive/fn/PlanetArchive.hpp"
#include "planet-restoration/ProductionControl.hpp"
#include "planet-restoration/fn/PlanetRestoration.hpp"
#include "planet-run/TransferModel.hpp"
#include "planet-run/fn/DescribeRevision.hpp"
#include "planetary-light/ReferenceLight.hpp"
#include "planetary-light/fn/Evaluate.hpp"
#include "world-vector/fn/Vector3DoubleOperations.hpp"
#include <algorithm>
#include <array>
#include <chrono>
#include <cstdio>

namespace derivean::engine::test {
namespace {
using namespace planetChecks;
namespace time = simulation::time;
using planetaryLight::Sample;

void verifyReference(const Sample& sample) {
    const auto& clock = sample.revision.time;
    const auto& light = sample.light;
    const auto expected = referenceLight(clock.elapsedSeconds);
    const auto label = std::format(" at {} s", clock.elapsedSeconds.str());
    // Binary64 trig and orbital elements, 106-bit accumulated phase, frozen solstice
    // elements within one second. See the component budgets in docs/planetary-light.md.
    compare(world::computeVectorLength(world::subtractVectors(light.towardStar, expected.towardStar)), 0,
            "planet-fixed direction error" + label, 2e-12);
    compare(light.distanceMeters, expected.distanceMeters, "distance (m)" + label, 0.02);
    compare(light.irradianceWattsPerSquareMeter, expected.irradianceWattsPerSquareMeter, "normal flux (W/m²)" + label,
            5e-10);
}

Sample observe(const TransferRun& run) {
    const auto snapshot = settled(run).snapshot;
    const auto revision = planetRun::describeRevision(*snapshot);
    const auto sample = checked(planetaryLight::evaluate(revision));
    require(sample.revision == revision, "astronomy lost the observed run, revision or exact time");
    verifyReference(sample);
    return sample;
}

Sample jump(bool split, bool visit) {
    std::vector<TransferStore::View> history;
    TransferRun run{TransferModel{history}};
    accept(run.start({.stepCount = 16}));
    const auto origin = settled(run).snapshot;
    if (visit) {
        const auto initial = observe(run);
        for (int frame = 0; frame < 60; ++frame) {
            require(observe(run) == initial, "a paused redraw moved the star");
        }
        require(settled(run).snapshot == origin, "astronomy replaced the current physical state");
    }
    if (split) {
        accept(run.advance(2));
        (void)observe(run);
    }
    accept(run.advance(split ? 3 : 5));
    const auto result = observe(run);
    require(history.size() == 6 && result.revision.revision == 6, "passive observation changed graph history");
    return result;
}

void checkRepeatCost(const Sample& sample) {
    constexpr int repetitions = 128;
    std::array<double, 7> readings{};
    for (double& reading : readings) {
        const auto start = std::chrono::steady_clock::now();
        for (int frame = 0; frame < repetitions; ++frame) {
            require(checked(planetaryLight::evaluate(sample.revision)) == sample, "repeated evaluation changed light");
        }
        const auto elapsed = std::chrono::steady_clock::now() - start;
        reading = std::chrono::duration<double, std::micro>(elapsed).count() / repetitions;
    }
    std::ranges::sort(readings);
    std::printf("S10e | 5/16 source and identity check, 7 x %d reads, median %.3f microseconds/read\n", repetitions,
                readings[readings.size() / 2]);
}

void checkRestoration(const Sample& sample) {
    auto geometry = productionControlGeometry();
    const auto fields = checked(world::assembleMaterialFields(geometry.points, sample.revision.revision));
    const planetArchive::Archive archive{
        {sample.revision.runIdentity, 42, 1, 0, 0}, fields, sample.revision.time, std::move(geometry.layerByPoint), {}};
    const auto bytes = checked(planetArchive::encodeArchive(archive));
    const auto restored = checked(planetRestoration::decode(bytes, 2, 1));
    const auto revision = planetRun::describeRevision(*restored.snapshot);
    const auto after = checked(planetaryLight::evaluate(revision));
    require(after.revision.runIdentity != sample.revision.runIdentity && after.revision.time == sample.revision.time &&
                after.revision.revision == sample.revision.revision && after.light == sample.light,
            "restoration changed the source, reused its run identity or lost the fractional clock");
    verifyReference(after);
}

void checkHandoff() {
    std::vector<TransferStore::View> history;
    TransferRun run{TransferModel{history}};
    accept(run.start({.stepCount = 1, .targetStep = 1}));
    const auto deep = observe(run);
    accept(run.enterDayTime());
    const auto day = observe(run);
    require(deep.light == day.light && deep.revision != day.revision, "Day Time reset the December solstice");
    accept(run.advanceDayTime(ExactSeconds{1, 128}));
    const auto advanced = observe(run);
    require(advanced.light.towardStar != day.light.towardStar, "lost a 128 Hz pulse after 4.568 billion years");
    const auto middle = day.revision.time.elapsedSeconds + ExactSeconds{1, 256};
    const auto middleLight = checked(planetaryLight::evaluateAt(middle));
    require(middleLight != day.light && middleLight != advanced.light, "interior astronomy rounded to an endpoint");
    const auto sky = simulation::astronomy::evaluatePlanetSkyAstronomy(
        simulation::astronomy::makeInitialOrbitConfiguration(), {144'155'116'800'000'000., 1. / 128});
    const auto [prime, north, west] = sky.planet.sunDirectionUnit;
    require(advanced.light.towardStar == world::Vector3Double{prime, -west, north} &&
                advanced.light.distanceMeters == sky.planet.sunDistanceMeters,
            "sky and surface disagree at the split clock");
    checkRestoration(advanced);
}
} // namespace

void checkPlanetaryLight() {
    const auto baseline = jump(false, false);
    checkRepeatCost(baseline);
    require(jump(false, true) == baseline && jump(true, true) == baseline,
            "paused observation or different jump grouping changed planetary light");
    verifyReference(
        planetChecks::checked(planetaryLight::evaluate({1, 3, simulation::time::deepTimeBoundary(2, 7).value()})));
    checkHandoff();
    require(!planetaryLight::evaluate({}) && !planetaryLight::evaluateAt(-1), "invented an instant or a planet");
    std::puts("S10e | stellar geometry, flux, rational clock, jumps, pause, Day Time and restoration PASS");
}
} // namespace derivean::engine::test
