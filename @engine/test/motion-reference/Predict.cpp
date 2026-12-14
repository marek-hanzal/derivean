#include "Predict.hpp"
#include "Compression.hpp"
#include "Distribution.hpp"
#include "GravityCheck.hpp"
#include "gravity/fn/Gravity.hpp"
#include "initial-planet/fn/InitializePlanet.hpp"
#include "sample-time/fn/SampleTimeOperations.hpp"
#include "seeded-planet/fn/InitializePlanet.hpp"
#include <cstdio>

namespace derivean::engine::test::motionReference {
namespace {
void checkStart(const hydrostatic::Store& store, const hydrostatic::Store::View& sample) {
    const auto clock = simulation::time::deepTimeBoundary(0, intervalCount);
    require(clock && sample && sample == store.read() && sample->time == *clock &&
                sample->matter->fields->revision == 1,
            "missing S07/S08 publication at revision one and time zero");
}

void checkPair(const world::MaterialFields& control, const world::MaterialFields& candidate, double mixingAmplitude) {
    require(control.extents.size() == candidate.extents.size() && candidate.fieldGradients.empty(),
            "control and seed must share the same homogeneous support");
    if (mixingAmplitude == 0) {
        compareMatter(control, candidate);
    } else {
        require(control.components != candidate.components, "nonzero S08 case did not change composition");
    }
    for (std::size_t point = 0; point < control.extents.size(); ++point) {
        require(control.extents[point].cornersMeters == candidate.extents[point].cornersMeters &&
                    candidate.momentumKilogramMetersPerSecond[point] == Vector3Double{},
                "S08 changed geometry or momentum");
        compare(massKilograms(candidate, point), massKilograms(control, point), "S08 point mass kg");
    }
}
} // namespace

std::vector<Prediction> predict(unsigned refinement, const Profile& reference, WorkQueue& workers) {
    const double limit = std::ldexp(1. / 3, -static_cast<int>(refinement));
    hydrostatic::Store store;
    const auto control =
        initialPlanet::initializePlanet(store, {}, workers, intervalCount, {}, shellCount, refinement, 0, limit);
    if (!control) {
        throw std::runtime_error(control.error().reason);
    }
    const auto& planet = control->planet;
    checkStart(store, planet.sample);
    const auto& matter = planet.sample->matter;
    const auto& fields = *matter->fields;
    require(fields.extents.size() == (200U << (2 * refinement)), "unexpected S07 resolution");
    const auto observation = observe(matter);
    const auto pressure = pressureForceNewtons(observation, planet.material);
    const auto gravity = checkGravity(observation, fields, planet.radial, reference);
    const auto averages = checkDistribution(matter, reference, observation, planet.material);
    const auto compression = compareCompression(matter, planet.radial, planet.material, averages);
    reportVector(
        "S07-pressure-plus-continuous-gravity-m/s^2",
        addVectors(scaleVector(pressure, 1 / observation.kilograms), gravity.continuousMetersPerSecondSquared));
    reportVector("S07-pressure-N", pressure);
    reportVector("shared-projected-gravity-N", gravity.newtons);
    reportVector("S07-residual-N", addVectors(pressure, gravity.newtons));

    std::vector<Prediction> predictions;
    for (double strength : {0., amplitude, amplitude / 2}) {
        for (unsigned seed : {42U, 43U}) {
            seededPlanet::Store seeded;
            const auto start = seededPlanet::initializePlanet(seeded, {}, workers, intervalCount, {}, shellCount,
                                                              refinement, 0, limit, {seed, strength});
            if (!start) {
                throw std::runtime_error(start.error().reason);
            }
            checkStart(seeded, start->sample);
            checkPair(fields, *start->sample->matter->fields, strength);
            const auto force = pressureForceNewtons(observation, start->material);
            std::println("prediction count={} seed={} amplitude={} owner={} pressure-Pa={:.13g} temperature-K={:.13g}",
                         fields.extents.size(), seed, strength, observation.point,
                         start->material[observation.point].pressurePascals,
                         start->material[observation.point].temperatureKelvin);
            reportVector("S08-resultant-N", addVectors(force, gravity.newtons));
            reportVector("S08-minus-S07-m/s^2",
                         scaleVector(subtractVectors(force, pressure), 1 / observation.kilograms));
            if (strength == 0) {
                compare(computeVectorLength(subtractVectors(force, pressure)), 0, "S07 vs S08 pressure N",
                        observation.kilograms * 1.e-10);
                if (seed == 43) {
                    continue; // Both zero-amplitude physical inputs match S07 exactly.
                }
            }
            double divergence = compression.gravityPerSquareSecond;
            for (std::size_t point = 0; point < compression.pressureWeights.size(); ++point) {
                divergence += compression.pressureWeights[point] * start->material[point].pressurePascals;
            }
            std::println("predicted-inner-s^-2={:.12g}", divergence);
            predictions.push_back({seed, strength, start->sample->matter, observation.point, observation.kilograms,
                                   force, gravity.newtons, gravity.uncertaintyNewtons,
                                   gravity.directMetersPerSecondSquared, divergence});
        }
    }
    std::fflush(stdout);
    return predictions;
}
} // namespace derivean::engine::test::motionReference
