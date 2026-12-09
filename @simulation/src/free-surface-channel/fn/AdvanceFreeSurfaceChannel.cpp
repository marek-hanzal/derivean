#include "free-surface-channel/fn/AdvanceFreeSurfaceChannel.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::simulation::freeSurfaceChannel {

namespace {

[[nodiscard]] bool positiveFinite(double value) noexcept {
    return value > 0.0 && std::isfinite(value);
}

// Eliminate the midpoint depths from the linear shallow-water equations.
// The remaining tridiagonal system has one unknown per interior face.
[[nodiscard]] std::vector<double> solveMidpointVelocities(
    const FreeSurfaceChannelState& state, double pressureFactor, double coupling) {
    const std::size_t count = state.faceVelocitiesMetersPerSecond.size();
    const double diagonal = 1.0 + 2.0 * coupling;
    std::vector<double> upperFactors(count);
    std::vector<double> midpoint(count);
    double previousFactor = 0.0;
    double previousVelocity = 0.0;
    for (std::size_t face = 0; face < count; ++face) {
        const double pivot = diagonal - coupling * previousFactor;
        const double drivingVelocity = state.faceVelocitiesMetersPerSecond[face] - pressureFactor *
            (state.cellSurfaceOffsetsMeters[face + 1] - state.cellSurfaceOffsetsMeters[face]);
        upperFactors[face] = coupling / pivot;
        midpoint[face] = (drivingVelocity + coupling * previousVelocity) / pivot;
        previousFactor = upperFactors[face];
        previousVelocity = midpoint[face];
    }
    for (std::size_t right = count; right > 1; --right) {
        const std::size_t left = right - 2;
        midpoint[left] += upperFactors[left] * midpoint[left + 1];
    }
    return midpoint;
}

} // namespace

std::optional<FreeSurfaceChannelState> advanceFreeSurfaceChannel(
    const FreeSurfaceChannelGeometry& geometry, const FreeSurfaceChannelState& state, double stepSeconds) {
    const auto wetDepth = [&](double offsetMeters) { return positiveFinite(geometry.referenceDepthMeters + offsetMeters); };
    if (state.cellSurfaceOffsetsMeters.empty() || state.faceVelocitiesMetersPerSecond.size() != state.cellSurfaceOffsetsMeters.size() - 1 ||
        !positiveFinite(geometry.cellLengthMeters) || !positiveFinite(geometry.widthMeters) ||
        !positiveFinite(geometry.referenceDepthMeters) || !positiveFinite(geometry.densityKilogramsPerCubicMeter) ||
        !positiveFinite(geometry.gravityMetersPerSecondSquared) || !std::isfinite(stepSeconds) || stepSeconds < 0.0 ||
        !std::ranges::all_of(state.cellSurfaceOffsetsMeters, wetDepth) ||
        !std::ranges::all_of(state.faceVelocitiesMetersPerSecond, [](double value) { return std::isfinite(value); })) {
        return std::nullopt;
    }
    if (stepSeconds == 0.0) return state;

    const double distanceFactor = stepSeconds / geometry.cellLengthMeters;
    const double transportFactor = geometry.referenceDepthMeters * distanceFactor;
    const double pressureFactor = 0.5 * geometry.gravityMetersPerSecondSquared * distanceFactor;
    const double coupling = 0.5 * transportFactor * pressureFactor;
    // One cell traversal per time step limits temporal dispersion even for the implicit solver.
    if (!std::isfinite(coupling) || coupling > 0.25) return std::nullopt;
    const auto midpoint = solveMidpointVelocities(state, pressureFactor, coupling);
    auto result = state;
    for (std::size_t face = 0; face < midpoint.size(); ++face) {
        const double transferredDepth = transportFactor * midpoint[face];
        result.cellSurfaceOffsetsMeters[face] -= transferredDepth;
        result.cellSurfaceOffsetsMeters[face + 1] += transferredDepth;
        result.faceVelocitiesMetersPerSecond[face] = 2.0 * midpoint[face] - state.faceVelocitiesMetersPerSecond[face];
    }
    if (!std::ranges::all_of(result.cellSurfaceOffsetsMeters, wetDepth) ||
        !std::ranges::all_of(result.faceVelocitiesMetersPerSecond, [](double value) { return std::isfinite(value); })) {
        return std::nullopt;
    }
    return result;
}

} // namespace derivean::simulation::freeSurfaceChannel
