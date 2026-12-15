#include "Predict.hpp"
#include "Compression.hpp"
#include "Conservation.hpp"
#include "Distribution.hpp"
#include "GravityCheck.hpp"
#include "gravity/fn/Gravity.hpp"
#include "initial-planet/fn/InitializePlanet.hpp"
#include "planet-motion/fn/EvaluateMotionGravity.hpp"
#include "sample-time/fn/SampleTimeOperations.hpp"
#include "seeded-planet/fn/InitializePlanet.hpp"
#include "thermodynamics/constant/ComponentKeys.hpp"
#include <cstdio>
#include <numbers>

namespace derivean::engine::test::motionReference {
namespace {
// Preserve each prescribed layer mass. Recover the equal-volume radii of the
// actual occupied layers separately from those of the spherical S07 calculation.
RadialSolution occupiedProfile(const world::MaterialFields& fields, std::span<const std::size_t> layers,
                               RadialSolution profile) {
    std::vector<world::CompensatedSum> volumes(profile.shells.size());
    require(fields.extents.size() == layers.size(), "incomplete S07 layer map");
    for (std::size_t point = 0; point < fields.extents.size(); ++point) {
        accumulate(volumes.at(layers[point]), materialVolumeCubicMeters(fields.extents[point]));
    }
    double enclosed = 0;
    for (std::size_t layer = 0; layer < profile.shells.size(); ++layer) {
        auto& shell = profile.shells[layer];
        shell.volumeCubicMeters = combined(volumes[layer]);
        shell.innerRadiusMeters = layer > 0 ? profile.shells[layer - 1].outerRadiusMeters : 0;
        enclosed += shell.volumeCubicMeters;
        const double radius = std::cbrt(3 * enclosed / (4 * std::numbers::pi));
        std::println("layer={} occupied-radius-m={:.12g} radial-radius-m={:.12g} shift-m={:.12g}", layer, radius,
                     shell.outerRadiusMeters, radius - shell.outerRadiusMeters);
        shell.outerRadiusMeters = radius;
    }
    return profile;
}

// With the S05 source moments held fixed we can resolve a much smaller numerical
// residual than the independent volume quadrature can distinguish. Keep both tests.
Vector3Double conditionalGravity(const world::MatterView& matter, const Observation& observation) {
    const auto source = simulation::motion::evaluateMotionGravity(matter->fields);
    if (!source) {
        throw std::runtime_error(source.error().reason);
    }
    conservation::VectorSum projected;
    for (std::size_t point = 0; point < observation.weights.size(); ++point) {
        for (std::size_t corner = 0; corner < 4; ++corner) {
            projected.add(
                scaleVector(source->cornerForcesNewtons.at(point)[corner], observation.weights[point][corner]));
        }
    }
    return projected.value();
}

void checkStart(const hydrostatic::Store& store, const hydrostatic::Store::View& sample) {
    const auto clock = simulation::time::deepTimeBoundary(0, intervalCount);
    require(clock && sample && sample == store.read() && sample->time == *clock &&
                sample->matter->fields->revision == 1,
            "missing S07/S08 publication at revision one and time zero");
}

void checkSiteMixing(std::span<const Prediction> predictions) {
    std::vector<double> fractions;
    for (const auto& prediction : predictions) {
        const auto components = world::pointComponents(*prediction.initial->fields, prediction.point);
        const auto iron =
            std::ranges::find(components, simulation::thermodynamics::ironComponent, &world::ComponentMass::component);
        require(iron != components.end(), "missing iron at the selected site");
        const double fraction = iron->kilograms / prediction.kilograms;
        const double source = fractions.empty() ? fraction : fractions.front();
        std::println("site owner={} seed={} amplitude={} Fe-fraction={:.15g} change={:.12g}", prediction.point,
                     prediction.seed, prediction.mixingAmplitude, fraction, fraction - source);
        for (const double previous : fractions) {
            if (!(std::abs(fraction - previous) > 64 * std::numeric_limits<double>::epsilon())) {
                throw std::runtime_error(
                    std::format("site Fe fractions unresolved at {:.17g} and {:.17g}", previous, fraction));
            }
        }
        fractions.push_back(fraction);
    }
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
    for (std::size_t point = 0; point < fields.extents.size(); ++point) {
        const auto layer = planet.layerByPoint.at(point);
        // Sample one face of each layer. The relaxed pressures may differ between faces.
        if (point == 0 || (layer != 0 && point >= 3 && planet.layerByPoint.at(point - 3) != layer)) {
            const auto& state = planet.material[point];
            std::println("S07 layer={} owner={} recovered-Pa={:.13g} T-K={:.11g} density-kg/m^3={:.11g}", layer, point,
                         state.pressurePascals, state.temperatureKelvin, state.densityKilogramsPerCubicMeter);
        }
    }
    describeRadial(planet.radial, reference);
    const auto observation = observe(matter, positionMeters);
    const auto opposite = observeOpposite(matter);
    require(opposite.point != observation.point, "depth probes share one owner");
    const auto pressure = pressureForceNewtons(observation, planet.material);
    const auto occupied = occupiedProfile(fields, planet.layerByPoint, planet.radial);
    const auto gravity = checkGravity(observation, opposite, fields, occupied, planet.radial, reference);
    const auto averages = checkDistribution(matter, reference, observation, planet.material);
    const auto compression = compareCompression(matter, occupied, planet.material, averages);
    reportVector(
        "S07-pressure-plus-continuous-gravity-m/s^2",
        addVectors(scaleVector(pressure, 1 / observation.kilograms), gravity.continuousMetersPerSecondSquared));
    reportVector("S07-pressure-N", pressure);
    reportVector("shared-projected-gravity-N", gravity.newtons);
    reportVector("S07-residual-N", addVectors(pressure, gravity.newtons));

    const auto conditional = conditionalGravity(matter, observation);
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
            const auto extrema = std::ranges::minmax_element(
                start->material, {}, &simulation::thermodynamics::ThermodynamicState::pressurePascals);
            std::println("S04 initial seed={} amplitude={} pressure-range-Pa=[{:.12g},{:.12g}] max-owner={}", seed,
                         strength, extrema.min->pressurePascals, extrema.max->pressurePascals,
                         extrema.max - start->material.begin());
            std::println("prediction count={} seed={} amplitude={} owner={} pressure-Pa={:.13g} temperature-K={:.13g}",
                         fields.extents.size(), seed, strength, observation.point,
                         start->material[observation.point].pressurePascals,
                         start->material[observation.point].temperatureKelvin);
            reportVector("S08-resultant-N", addVectors(force, gravity.newtons));
            reportVector("conditional-resultant-N", addVectors(force, conditional));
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
            const auto otherPressure = pressureForceNewtons(opposite, start->material);
            const auto otherAcceleration =
                addVectors(gravity.oppositeAcceleration, scaleVector(otherPressure, 1 / opposite.kilograms));
            std::println("opposite seed={} amplitude={} owner={} prediction-m/s²={} uncertainty-m/s²={:.12g}", seed,
                         strength, opposite.point, coordinates(otherAcceleration), gravity.oppositeDrift);
            predictions.push_back({seed, strength, start->sample->matter, observation.point, observation.kilograms,
                                   force, gravity.newtons, gravity.uncertaintyNewtons,
                                   gravity.directMetersPerSecondSquared, divergence,
                                   start->mechanics.potentialEnergyJoules, conditional, opposite.point,
                                   otherAcceleration, gravity.oppositeDrift});
        }
    }
    checkSiteMixing(predictions);
    std::fflush(stdout);
    return predictions;
}
} // namespace derivean::engine::test::motionReference
