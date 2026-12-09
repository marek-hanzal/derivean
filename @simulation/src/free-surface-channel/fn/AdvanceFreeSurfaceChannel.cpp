#include "free-surface-channel/fn/AdvanceFreeSurfaceChannel.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::simulation::freeSurfaceChannel {

namespace {

[[nodiscard]] bool positiveFinite(double value) noexcept {
    return value > 0.0 && std::isfinite(value);
}

// Eliminate the midpoint depths from the linear shallow-water equations.
// The unknown on each face is velocity times the square root of its mobile depth fraction.
[[nodiscard]] double faceWeight(std::span<const double> weights, std::size_t face) noexcept {
    return weights.empty() ? 1.0 : weights[face];
}
void solveMidpointVelocities(const FreeSurfaceChannelState& state, double pressureFactor, double coupling,
    std::span<const double> weights, FreeSurfaceChannelWorkspace& workspace) {
    const std::size_t count = state.faceVelocitiesMetersPerSecond.size();
    auto& upperFactors = workspace.upperFactors;
    auto& midpoint = workspace.midpointVelocities;
    upperFactors.resize(count);
    midpoint.resize(count);
    double leftCoupling = 0.0;
    for (std::size_t face = 0; face < count; ++face) {
        const double weight = faceWeight(weights, face);
        const double rightCoupling = face + 1 < count ? coupling * weight * faceWeight(weights, face + 1) : 0.0;
        const double previousFactor = face == 0 ? 0.0 : upperFactors[face - 1];
        const double previousVelocity = face == 0 ? 0.0 : midpoint[face - 1];
        const double diagonal = 1.0 + 2.0 * coupling * weight * weight;
        const double pivot = diagonal - leftCoupling * previousFactor;
        const double drivingVelocity = state.faceVelocitiesMetersPerSecond[face] - pressureFactor * weight *
            (state.cellSurfaceOffsetsMeters[face + 1] - state.cellSurfaceOffsetsMeters[face]);
        upperFactors[face] = rightCoupling / pivot;
        midpoint[face] = (drivingVelocity + leftCoupling * previousVelocity) / pivot;
        leftCoupling = rightCoupling;
    }
    for (std::size_t right = count; right > 1; --right) {
        const std::size_t left = right - 2;
        midpoint[left] += upperFactors[left] * midpoint[left + 1];
    }
}

} // namespace

std::optional<FreeSurfaceChannelState> advanceFreeSurfaceChannel(
    const FreeSurfaceChannelGeometry& geometry, const FreeSurfaceChannelState& state, double stepSeconds,
    std::span<const double> faceDepthWeights) {
    FreeSurfaceChannelState trial;
    FreeSurfaceChannelWorkspace workspace;
    if (!advanceFreeSurfaceChannel(geometry, state, stepSeconds, faceDepthWeights, trial, workspace)) return std::nullopt;
    return trial;
}

bool advanceFreeSurfaceChannel(
    const FreeSurfaceChannelGeometry& geometry, const FreeSurfaceChannelState& state, double stepSeconds,
    std::span<const double> faceDepthWeights, FreeSurfaceChannelState& trial, FreeSurfaceChannelWorkspace& workspace) {
    const auto wetDepth = [&](double offsetMeters) { return positiveFinite(geometry.referenceDepthMeters + offsetMeters); };
    if (&state == &trial || state.cellSurfaceOffsetsMeters.empty() || state.faceVelocitiesMetersPerSecond.size() != state.cellSurfaceOffsetsMeters.size() - 1 ||
        !positiveFinite(geometry.cellLengthMeters) || !positiveFinite(geometry.widthMeters) ||
        !positiveFinite(geometry.referenceDepthMeters) || !positiveFinite(geometry.densityKilogramsPerCubicMeter) ||
        !positiveFinite(geometry.gravityMetersPerSecondSquared) || !std::isfinite(stepSeconds) || stepSeconds < 0.0 ||
        !std::ranges::all_of(state.cellSurfaceOffsetsMeters, wetDepth) ||
        !std::ranges::all_of(state.faceVelocitiesMetersPerSecond, [](double value) { return std::isfinite(value); })) {
        return false;
    }
    if (!faceDepthWeights.empty() && (faceDepthWeights.size() != state.faceVelocitiesMetersPerSecond.size() ||
        !std::ranges::all_of(faceDepthWeights, [](double weight) { return weight >= 0.0 && weight <= 1.0; }))) {
        return false;
    }
    if (stepSeconds == 0.0) {
        trial = state;
        return true;
    }

    const double distanceFactor = stepSeconds / geometry.cellLengthMeters;
    const double transportFactor = geometry.referenceDepthMeters * distanceFactor;
    const double pressureFactor = 0.5 * geometry.gravityMetersPerSecondSquared * distanceFactor;
    const double coupling = 0.5 * transportFactor * pressureFactor;
    // One cell traversal per time step limits temporal dispersion even for the implicit solver.
    if (!std::isfinite(coupling) || coupling > 0.25) return false;
    solveMidpointVelocities(state, pressureFactor, coupling, faceDepthWeights, workspace);
    const auto& midpoint = workspace.midpointVelocities;
    trial = state;
    for (std::size_t face = 0; face < midpoint.size(); ++face) {
        const double transferredDepth = transportFactor * faceWeight(faceDepthWeights, face) * midpoint[face];
        trial.cellSurfaceOffsetsMeters[face] -= transferredDepth;
        trial.cellSurfaceOffsetsMeters[face + 1] += transferredDepth;
        trial.faceVelocitiesMetersPerSecond[face] = 2.0 * midpoint[face] - state.faceVelocitiesMetersPerSecond[face];
    }
    return std::ranges::all_of(trial.cellSurfaceOffsetsMeters, wetDepth) &&
        std::ranges::all_of(trial.faceVelocitiesMetersPerSecond, [](double value) { return std::isfinite(value); });
}

} // namespace derivean::simulation::freeSurfaceChannel
