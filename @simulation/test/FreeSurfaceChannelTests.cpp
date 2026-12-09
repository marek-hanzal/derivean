#include "free-surface-channel/fn/AdvanceFreeSurfaceChannel.hpp"
#include "free-surface-channel/fn/MeasureFreeSurfaceChannel.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <numbers>
#include <utility>

namespace derivean::simulation::test {

namespace {

using namespace freeSurfaceChannel;
constexpr std::size_t cellCount = 32;
constexpr FreeSurfaceChannelGeometry geometry{2.0, 4.0, 2.0, 3000.0, 9.81};
constexpr double timeStepSeconds = 0.02;

[[nodiscard]] FreeSurfaceChannelState uniformState() {
    return {std::vector<double>(cellCount), std::vector<double>(cellCount - 1)};
}

[[nodiscard]] double totalEnergy(const FreeSurfaceChannelBalance& balance) {
    return balance.potentialEnergyJoules + balance.kineticEnergyJoules;
}

} // namespace

int runFreeSurfaceChannelTests() {
    const auto flat = uniformState();
    const auto flatAfter = advanceFreeSurfaceChannel(geometry, flat, timeStepSeconds);
    const bool flatStill = flatAfter && flatAfter->cellSurfaceOffsetsMeters == flat.cellSurfaceOffsetsMeters &&
        flatAfter->faceVelocitiesMetersPerSecond == flat.faceVelocitiesMetersPerSecond;
    auto raised = flat;
    for (double& depth : raised.cellSurfaceOffsetsMeters) depth -= 0.01;
    for (std::size_t cell = cellCount / 2 - 1; cell <= cellCount / 2; ++cell) raised.cellSurfaceOffsetsMeters[cell] += 0.16;
    const auto released = advanceFreeSurfaceChannel(geometry, raised, timeStepSeconds);
    const bool outward = released &&
        released->faceVelocitiesMetersPerSecond[cellCount / 2 - 2] < 0.0 &&
        released->faceVelocitiesMetersPerSecond[cellCount / 2] > 0.0 &&
        released->cellSurfaceOffsetsMeters[cellCount / 2] < raised.cellSurfaceOffsetsMeters[cellCount / 2];

    constexpr double amplitudeMeters = 0.1;
    auto mode = flat;
    for (std::size_t cell = 0; cell < cellCount; ++cell) {
        const double positionFraction = (static_cast<double>(cell) + 0.5) / static_cast<double>(cellCount);
        mode.cellSurfaceOffsetsMeters[cell] += amplitudeMeters * std::cos(std::numbers::pi * positionFraction);
    }
    const double channelLengthMeters = static_cast<double>(cellCount) * geometry.cellLengthMeters;
    const double waveSpeedMetersPerSecond = std::sqrt(geometry.gravityMetersPerSecondSquared * geometry.referenceDepthMeters);
    const double angularFrequency = std::numbers::pi * waveSpeedMetersPerSecond / channelLengthMeters;
    const auto halfPeriodSteps = static_cast<int>(std::lround(std::numbers::pi / (angularFrequency * timeStepSeconds)));
    const auto starting = measureFreeSurfaceChannel(geometry, mode);
    const double firstCellDisplacement = mode.cellSurfaceOffsetsMeters.front();
    double worstRelativeMassError = 0.0;
    double worstRelativeEnergyError = 0.0;
    bool reflected = false;
    for (int step = 1; step <= 3 * halfPeriodSteps; ++step) {
        auto next = advanceFreeSurfaceChannel(geometry, mode, timeStepSeconds);
        if (!next) return 1;
        mode = std::move(*next);
        const auto balance = measureFreeSurfaceChannel(geometry, mode);
        worstRelativeMassError = std::max(worstRelativeMassError, std::abs(balance.massKilograms / starting.massKilograms - 1.0));
        worstRelativeEnergyError = std::max(worstRelativeEnergyError, std::abs(totalEnergy(balance) / totalEnergy(starting) - 1.0));
        if (step == halfPeriodSteps) {
            const double expected = firstCellDisplacement * std::cos(angularFrequency * step * timeStepSeconds);
            reflected = std::abs(mode.cellSurfaceOffsetsMeters.front() - expected) < amplitudeMeters * 0.002;
        }
    }
    const bool rejectsLargeStep = !advanceFreeSurfaceChannel(geometry, raised, 1.0);
    std::printf("[free-surface] flat=%d outward flow=%d reflected mode=%d step guard=%d mass drift %.3g energy drift %.3g\n",
        flatStill, outward, reflected, rejectsLargeStep, worstRelativeMassError, worstRelativeEnergyError);
    return !(flatStill && outward && reflected && rejectsLargeStep &&
        worstRelativeMassError < 1.0e-12 && worstRelativeEnergyError < 1.0e-12);
}

} // namespace derivean::simulation::test
