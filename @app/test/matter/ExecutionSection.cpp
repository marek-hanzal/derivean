#include "ExecutionSection.hpp"
#include "SectionImage.hpp"
#include "SectionReport.hpp"
#include "calculation-acceptance/Expect.hpp"
#include "calculation-samples/ShortEvent.hpp"
#include "world-vector/fn/Vector3DoubleOperations.hpp"
#include <algorithm>
#include <array>
#include <cmath>
#include <format>

namespace derivean::application::test {
namespace {
using engine::test::compare;
using engine::test::require;

ExecutionSection readExecutionSection(const world::MatterView& matter) {
    auto section = world::readSection(matter, simulation::test::frontSection(1, 0.5)).value();
    auto layers = readLayers(matter, section);
    auto total = world::readVolume(matter, simulation::test::unitCube).value();
    require(total.fields == section.fields, "energy balance and section use different revisions");
    // The opposing momenta cancel over the cube. Account for motion at each contributing point.
    double kineticEnergyJoules = 0;
    for (const auto& contribution : total.contributions) {
        const auto point = world::pointProperties(*total.fields, contribution.point);
        kineticEnergyJoules += 0.5 * contribution.fractionOfPoint * point.massKilograms *
                               world::computeVectorLengthSquared(point.velocityMetersPerSecond);
    }
    return {std::move(section), std::move(layers), std::move(total), kineticEnergyJoules};
}

void checkEvent(const ExecutionSection& before, const ExecutionSection& after,
                const engine::test::ShortEventEvidence& event) {
    using simulation::interval::LocalCoordinate;
    require(before.section.patches == after.section.patches, "energy transfer changed the section geometry");
    require(before.total.fields->components == after.total.fields->components &&
                before.total.fields->componentOffsets == after.total.fields->componentOffsets &&
                before.total.fields->momentumKilogramMetersPerSecond ==
                    after.total.fields->momentumKilogramMetersPerSecond,
            "energy transfer changed composition or motion");
    require(event.wakePositions == std::vector{LocalCoordinate{3, 10}, LocalCoordinate{4, 10}},
            "expected wake positions 3/10 and 4/10 in the sample");
    constexpr std::array boundarySeconds{3, 4, 5, 7, 10};
    require(event.boundaries.size() == boundarySeconds.size() &&
                event.acceptedIntervals == event.boundaries.size() + 1 && event.repetitions > 0,
            std::format("expected five coupled steps, one isolated interval and feedback, got {}, {} total, {} repeats",
                        event.boundaries.size(), event.acceptedIntervals, event.repetitions));
    // #467 uses whole joules at the accepted boundaries. Six equal shares sum exactly after compensated integration.
    compare(before.layers.lower.internalEnergyJoules, 1000, "initial lower J");
    compare(before.layers.upper.internalEnergyJoules, 100, "initial upper J");
    const auto& final = event.boundaries.back();
    compare(final.sentJoules, 20, "forward J");
    compare(final.returnedJoules, 6, "return J");
    compare(final.pendingJoules, 0, "pending J");
    for (std::size_t index = 0; index < event.boundaries.size(); ++index) {
        const auto& step = event.boundaries[index];
        compare(step.seconds, boundarySeconds[index], "accepted boundary s");
        const double net = step.sentJoules - step.returnedJoules;
        compare(step.lowerJoules, before.layers.lower.internalEnergyJoules - net, "lower balance J");
        compare(step.upperJoules, before.layers.upper.internalEnergyJoules + net, "upper balance J");
    }
    compare(after.layers.lower.internalEnergyJoules, final.lowerJoules, "committed lower J");
    compare(after.layers.upper.internalEnergyJoules, final.upperJoules, "committed upper J");
    compare(before.total.internalEnergyJoules, 1100, "initial internal J");
    compare(after.total.internalEnergyJoules, before.total.internalEnergyJoules, "committed internal J");
    compare(before.kineticEnergyJoules, 3000, "initial kinetic J");
    compare(after.kineticEnergyJoules, before.kineticEnergyJoules, "committed kinetic J");
    require(before.total.components == std::vector<world::ComponentMass>{{0, 1200}, {1, 300}} &&
                before.total.momentumKilogramMetersPerSecond == world::Vector3Double{} &&
                before.total.components == after.total.components &&
                before.total.momentumKilogramMetersPerSecond == after.total.momentumKilogramMetersPerSecond,
            "component or momentum imbalance across the sample");
}

// Both components of a layer receive the same diagnostic color. A full 20 J pulse spans one side of the scale.
SDL_FColor energyColor(double changeJoules) {
    constexpr SDL_FColor neutral{168, 188, 208, 1};
    const SDL_FColor end = changeJoules < 0 ? SDL_FColor{48, 178, 248, 1} : SDL_FColor{248, 158, 58, 1};
    const float fraction = static_cast<float>(std::abs(changeJoules) / 20);
    return {std::lerp(neutral.r, end.r, fraction) / 255, std::lerp(neutral.g, end.g, fraction) / 255,
            std::lerp(neutral.b, end.b, fraction) / 255, 1};
}

void appendEnergySection(SectionImage& image, const ExecutionSection& reading, const LayerReadings& initial,
                         float left) {
    const auto appendLayer = [&](const world::VolumeReading& layer, double initialJoules) {
        auto section = reading.section;
        std::erase_if(section.patches, [&](const auto& patch) {
            return !std::ranges::contains(layer.contributions, patch.point, &world::VolumeContribution::point);
        });
        const auto color = energyColor(layer.internalEnergyJoules - initialJoules);
        appendSection(image, section, {left, 254, 392, 392}, std::array{color, color});
    };
    appendLayer(reading.layers.lower, initial.lower.internalEnergyJoules);
    appendLayer(reading.layers.upper, initial.upper.internalEnergyJoules);
}
} // namespace

bool saveExecutionSection(const char* destination) {
    const auto event = engine::test::runShortEvent();
    const auto before = readExecutionSection(event.before);
    const auto after = readExecutionSection(event.after);
    checkEvent(before, after, event);
    SectionImage image;
    image.labels = executionLabels(before, after, event);
    appendEnergySection(image, before, before.layers, 104);
    appendEnergySection(image, after, before.layers, 580);
    // At +/-14 J the two tints are 70% of the way from neutral to their respective endpoints.
    image.witnesses = {{189, 274, 168, 188, 208}, {189, 436, 12, 16, 21}, {189, 625, 168, 188, 208},
                       {665, 274, 224, 167, 103}, {665, 436, 12, 16, 21}, {665, 625, 84, 181, 236}};
    return saveSectionImage(image, destination);
}
} // namespace derivean::application::test
