#include "Conservation.hpp"
#include "PressureResolution.hpp"
#include "calculation-acceptance/Expect.hpp"
#include "gravity/constant/NewtonianGravitationalConstant.hpp"
#include "material-geometry/fn/VolumeGeometry.hpp"
#include "planet-motion-stage/fn/EvaluateStage.hpp"
#include "planet-motion/fn/AdvanceMotion.hpp"
#include "planet-motion/fn/MotionLayout.hpp"
#include "planet-motion/fn/MotionVelocities.hpp"
#include "planet-run/schema/PlanetModel.hpp"
#include "sample-time/fn/SampleTimeOperations.hpp"
#include "surface-height/fn/SurfaceHeight.hpp"
#include "thermodynamics/constant/ComponentKeys.hpp"
#include <array>
#include <print>

namespace derivean::engine::test::motionReference {
namespace {
namespace motion = simulation::motion;
namespace clock = simulation::time;
using Snapshot = planetRun::Snapshot;

world::MatterView regularBodies(double scaleMeters, bool pair) {
    std::vector<world::MaterialPointInput> points;
    std::vector<world::MaterialVolume> extents;
    const auto length = scaleMeters;
    for (double offset : {0., 1.e9}) {
        const world::MaterialVolume extent{{{{offset + length, length, length},
                                             {offset + length, -length, -length},
                                             {offset - length, length, -length},
                                             {offset - length, -length, length}}}};
        // The S04 pressure work inventory at 27.246 GPa and 3500 K occupies 1/6 m³.
        const double copies = 6 * materialVolumeCubicMeters(extent);
        const double kilograms = 722.96618139221391 * copies;
        points.push_back({extent,
                          {{simulation::thermodynamics::ironComponent, 0.3 * kilograms},
                           {simulation::thermodynamics::forsteriteComponent, 0.7 * kilograms}},
                          2127681698.9937918 * copies,
                          {}});
        extents.push_back(extent);
        if (!pair) {
            break;
        }
    }
    const auto layout = motion::motionLayout(extents);
    require(layout.has_value(), "cannot lay out separated regular bodies");
    const auto matter = world::makeMatterView(points, 1, *layout);
    require(matter.has_value(), "cannot store separated regular bodies");
    return *matter;
}

double equilibriumScaleMeters() {
    // At fixed density, 3pV scales as length³ and self-gravity as length⁵.
    constexpr double referenceMeters = 1.e6;
    const auto reference = regularBodies(referenceMeters, false);
    const auto stage = motion::evaluateStage(reference, motion::recoverMotionMaterial, {});
    require(stage.has_value(), "cannot evaluate the pressure scale");
    const double volume = materialVolumeCubicMeters(reference->fields->extents.front());
    const double pressure = stage->material.states.front().pressurePascals;
    return referenceMeters * std::sqrt(3 * pressure * volume / -stage->gravity.mechanics.potentialEnergyJoules);
}

std::shared_ptr<const Snapshot> startPair(const world::MatterView& pair, std::uint64_t intervals) {
    auto opening = motion::evaluateStage(pair, motion::recoverMotionMaterial, {});
    if (!opening) {
        throw std::runtime_error(opening.error().reason);
    }
    const auto sample = std::make_shared<const seededPlanet::Store::Sample>(
        pair, clock::deepTimeBoundary(0, intervals).value(), std::monostate{});
    auto report = std::make_shared<motion::MotionReport>();
    report->acceleration = std::move(opening->forces.averages);
    return std::make_shared<const Snapshot>(1, sample, std::move(opening->material.states),
                                            std::move(opening->gravity.mechanics), std::vector<std::size_t>{0, 0},
                                            world::measureSurfaceReference(pair).value(),
                                            simulation::initialMixing::algorithmVersion, 2, std::move(report));
}

double checkAttraction(const world::MaterialFields& initial, const Snapshot& current) {
    constexpr auto gravity = simulation::gravity::newtonianGravitationalConstantCubicMetersPerKilogramSecondSquared;
    const auto& fields = *current.sample->matter->fields;
    const auto seconds = current.sample->time.elapsedSeconds.convert_to<double>();
    constexpr double relativeLimit = 0.0064;
    const double separation = volumeCentroid(initial.extents.at(1)).coordinateX;
    const auto velocity = [&](std::size_t point) {
        return fields.momentumKilogramMetersPerSecond.at(point).coordinateX / massKilograms(fields, point);
    };
    for (std::size_t point : {0U, 1U}) {
        const auto origin = volumeCentroid(initial.extents.at(point));
        const auto& volume = fields.extents.at(point);
        const auto center = volumeCentroid(volume);
        const auto shift = subtractVectors(center, origin);
        require(computeVectorLength(shift) <= 2.e-6 * separation, "pair moved outside the distant-force control");
        for (auto corner : volume.cornersMeters) {
            require(computeVectorLength(subtractVectors(corner, center)) <= 0.011 * separation,
                    "body too large for the distant-force control");
        }
        // Taylor bound for the projected inverse-square force, including both bodies and their
        // change in separation. See docs/motion-time-reference.md#weak-attraction.
        const auto speed = gravity * massKilograms(initial, 1 - point) * seconds / (separation * separation);
        const auto sign = point == 0 ? 1. : -1.;
        compare(velocity(point), sign * speed, "center X velocity m/s", relativeLimit * speed);
        compare(shift.coordinateX, sign * speed * seconds / 2, "center X displacement m",
                relativeLimit * speed * seconds / 2);
    }
    const auto corners = motion::motionVelocities(fields);
    if (!corners) {
        throw std::runtime_error(corners.error().reason);
    }
    return corners->front().front().coordinateX - velocity(0);
}

void checkWeakAttraction(const world::MatterView& pair) {
    WorkQueue workers{2};
    constexpr std::uint64_t coarseIntervals = 144'155'116'800'000;
    constexpr unsigned refinement = 40;
    const auto run = [&](unsigned parts) {
        const auto intervals = coarseIntervals * parts;
        auto current = startPair(pair, intervals);
        const auto potential = current->mechanics.potentialEnergyJoules;
        double allowance = 0;
        double previous = 0;
        std::array<double, 4> relativeSpeeds{};
        unsigned turns = 0;
        for (unsigned index = 1; index <= parts * relativeSpeeds.size(); ++index) {
            const auto prepared = clock::prepareDeepTimeSample(current->sample->time).value();
            auto next = planetRun::PlanetModel::advance(*current, prepared, workers);
            if (!next) {
                throw std::runtime_error(next.error());
            }
            current = *next;
            require(current && current->sample &&
                        current->sample->time == clock::deepTimeBoundary(index, intervals).value() && current->motion &&
                        current->motion->substeps && current->lastInterval &&
                        current->motion->substeps == current->lastInterval->counts.acceptedIntervals &&
                        current->sample->matter->fields->revision == index + 1,
                    "incomplete pair interval");
            allowance += current->motion->balance.energyAllowanceJoules;
            const auto speed = checkAttraction(*pair->fields, *current);
            require(std::isfinite(speed), "invalid turning corner velocity");
            if (speed != 0) {
                if (previous != 0 && std::signbit(speed) != std::signbit(previous)) {
                    ++turns;
                }
                previous = speed;
            }
            if (index % parts == 0) {
                relativeSpeeds[index / parts - 1] = speed;
                const auto& owner = current->sample->matter->fields->extents.front();
                const auto center = volumeCentroid(owner).coordinateX;
                std::println(
                    "pair N={} k={} time-s={} center-X-m={} relative-X-m={} relative-speed-X-m/s={} pressure-Pa={}",
                    current->sample->time.stepCount, index, current->sample->time.elapsedSeconds.str(), center,
                    owner.cornersMeters.front().coordinateX - center -
                        pair->fields->extents.front().cornersMeters.front().coordinateX,
                    speed, current->material.at(0).pressurePascals);
            }
        }
        conservation::check(*pair->fields, potential, *current->sample->matter->fields,
                            current->mechanics.potentialEnergyJoules,
                            current->sample->time.elapsedSeconds.convert_to<double>(), nullptr, allowance);
        return std::pair{relativeSpeeds, turns};
    };
    const auto [fine, referenceTurns] = run(refinement);
    const auto [coarse, turns] = run(1);
    require(referenceTurns > 0 && turns == referenceTurns,
            std::format("observed {} corner reversals, reference {}", turns, referenceTurns));
    for (std::size_t index = 0; index < fine.size(); ++index) {
        require(coarse[index] * fine[index] > 0,
                std::format("turning corner at k={} of {} had {} m/s, reference {} m/s", index + 1, coarseIntervals,
                            coarse[index], fine[index]));
    }
}
} // namespace

void checkPressureBodies() {
    const double equilibrium = equilibriumScaleMeters();
    checkWeakAttraction(regularBodies(1.0001 * equilibrium, true));
    for (double multiplier : {1.0001, 1.001, 1.0025}) {
        const double length = multiplier * equilibrium;
        for (bool pair : {false, true}) {
            const auto start = regularBodies(length, pair);
            const auto opening = motion::evaluateStage(start, motion::recoverMotionMaterial, {});
            require(opening.has_value(), "cannot recover opening pressure of a regular body");
            const auto coarse = motion::advanceMotion(start, 2, 200);
            if (!coarse) {
                throw std::runtime_error(coarse.error().reason);
            }
            const auto fine =
                motion::advanceMotion(start, 2, 200, motion::recoverMotionMaterial, {},
                                      {.maximumSubstepSeconds = 0.5 * coarse->report.shortestSubstepSeconds});
            if (!fine) {
                throw std::runtime_error(fine.error().reason);
            }
            for (const auto* outcome : {&*coarse, &*fine}) {
                compare(outcome->report.elapsedSeconds, 200, "regular body interval s");
                conservation::check(*start->fields, opening->gravity.mechanics.potentialEnergyJoules,
                                    *outcome->matter->fields, outcome->mechanics.potentialEnergyJoules, 200,
                                    &outcome->report);
            }
            require(coarse->report.substeps > 1 && coarse->report.rejectedSubsteps > 0 &&
                        fine->report.longestSubstepSeconds < coarse->report.shortestSubstepSeconds,
                    "regular body requires pressure refinement both alone and with the remote copy");
            for (std::size_t point = 0; point < opening->material.states.size(); ++point) {
                const auto pressure = fine->material.at(point).pressurePascals;
                const double change = std::abs(pressure - opening->material.states[point].pressurePascals);
                const double discrepancy = std::abs(coarse->material.at(point).pressurePascals - pressure);
                std::println(
                    "regular bodies={} point={} scale-m={} attempts={} accepted={} pressure-error/change-Pa={}/{}",
                    opening->material.states.size(), point, length,
                    coarse->report.substeps + coarse->report.rejectedSubsteps, coarse->report.substeps, discrepancy,
                    change);
                require(change > 0, "regular body did not change pressure");
                compare(discrepancy, 0, "regular body pressure discrepancy Pa", 0.01 * change + 0.1);
            }
        }
    }
}
} // namespace derivean::engine::test::motionReference
