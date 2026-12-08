#include "granular-surface/fn/RelaxGranularSurface.hpp"

#include "granular-surface/fn/MeasureGranularSurface.hpp"

#include <algorithm>
#include <cmath>
#include <limits>

namespace derivean::simulation::granularSurface {

namespace {

[[nodiscard]] double proposeFaceTransfer(double firstMass, double secondMass, double previousTransfer,
    double startMassDifference, double stopMassDifference) noexcept {
    const double difference = firstMass - secondMass;
    const double excess = std::abs(difference) - stopMassDifference;
    // Once a face is within roundoff of its stopping grade, there is no resolvable height excess to move.
    constexpr double roundoff = std::numeric_limits<double>::epsilon();
    const double uncertainty = roundoff * firstMass + roundoff * secondMass + roundoff * stopMassDifference;
    const bool slidingDownhill = previousTransfer != 0.0 && std::signbit(previousTransfer) == std::signbit(difference);
    if (excess <= uncertainty || (!slidingDownhill && std::abs(difference) <= startMassDifference)) {
        return 0.0;
    }
    return std::copysign(0.5 * excess, difference);
}

[[nodiscard]] double limitStepToStoppingGrade(double currentDifference, double proposedChange,
    double stopMassDifference, double stepScale) noexcept {
    const double decrease = currentDifference < 0.0 ? proposedChange : -proposedChange;
    if (decrease > 0.0) {
        return std::min(stepScale, (std::abs(currentDifference) - stopMassDifference) / decrease);
    }
    return stepScale;
}

} // namespace

std::optional<GranularSurfaceState> relaxGranularSurface(
    granularSlope::GranularSlopeGeometry geometry, granularMaterial::GranularMaterial material,
    std::span<const GranularSurfaceFace> faces, const GranularSurfaceState& state) {
    if (faces.size() != state.faceTransferKilograms.size() || !measureGranularSurface(geometry, material, state)) {
        return std::nullopt;
    }
    const double massPerHeight = geometry.cellAreaSquareMeters * material.bulkDensityKilogramsPerCubicMeter;
    const double massPerGrade = massPerHeight * geometry.centerSpacingMeters;
    const double startMassDifference = massPerGrade * std::tan(material.startAngleRadians);
    const double stopMassDifference = massPerGrade * std::tan(material.stopAngleRadians);
    if (!std::isfinite(startMassDifference) || !std::isfinite(stopMassDifference)) {
        return std::nullopt;
    }

    GranularSurfaceState next{state.cellMassKilograms, std::vector<double>(faces.size()), state.dissipatedEnergyJoules};
    std::vector<double> proposedMassChanges(state.cellMassKilograms.size());
    std::vector<std::size_t> activeFacesPerCell(state.cellMassKilograms.size());
    std::size_t maximumActiveFaces = 0;
    for (std::size_t faceIndex = 0; faceIndex < faces.size(); ++faceIndex) {
        const auto [first, second] = faces[faceIndex];
        const double previousTransfer = state.faceTransferKilograms[faceIndex];
        if (first >= state.cellMassKilograms.size() || second >= state.cellMassKilograms.size() ||
            first == second || !std::isfinite(previousTransfer)) {
            return std::nullopt;
        }
        if (geometry.gravityMetersPerSecondSquared == 0.0) {
            continue;
        }
        const double proposal = proposeFaceTransfer(state.cellMassKilograms[first], state.cellMassKilograms[second],
            previousTransfer, startMassDifference, stopMassDifference);
        if (proposal == 0.0) {
            continue;
        }
        next.faceTransferKilograms[faceIndex] = proposal;
        proposedMassChanges[first] -= proposal;
        proposedMassChanges[second] += proposal;
        ++activeFacesPerCell[first];
        ++activeFacesPerCell[second];
        maximumActiveFaces = std::max({maximumActiveFaces, activeFacesPerCell[first], activeFacesPerCell[second]});
    }
    if (maximumActiveFaces == 0) {
        return next;
    }

    // Averaging at most this many isolated half-gap updates preserves a nonnegative inventory.
    double stepScale = 1.0 / static_cast<double>(maximumActiveFaces);
    for (std::size_t faceIndex = 0; faceIndex < faces.size(); ++faceIndex) {
        if (next.faceTransferKilograms[faceIndex] == 0.0) {
            continue;
        }
        const auto [first, second] = faces[faceIndex];
        const double proposedChange = proposedMassChanges[first] - proposedMassChanges[second];
        if (!std::isfinite(proposedChange)) {
            return std::nullopt;
        }
        stepScale = limitStepToStoppingGrade(state.cellMassKilograms[first] - state.cellMassKilograms[second],
            proposedChange, stopMassDifference, stepScale);
    }
    for (std::size_t cellIndex = 0; cellIndex < next.cellMassKilograms.size(); ++cellIndex) {
        next.cellMassKilograms[cellIndex] += proposedMassChanges[cellIndex] * stepScale;
    }

    for (std::size_t faceIndex = 0; faceIndex < faces.size(); ++faceIndex) {
        double& transfer = next.faceTransferKilograms[faceIndex];
        if (transfer == 0.0) {
            continue;
        }
        transfer *= stepScale;
        const auto [first, second] = faces[faceIndex];
        const double initialHead = (state.cellMassKilograms[first] - state.cellMassKilograms[second]) / massPerHeight;
        const double finalHead = (next.cellMassKilograms[first] - next.cellMassKilograms[second]) / massPerHeight;
        // Simultaneous proportional transfers make the head linear during the accepted step.
        next.dissipatedEnergyJoules += transfer *
            (geometry.gravityMetersPerSecondSquared * (0.5 * initialHead + 0.5 * finalHead));
    }
    if (!measureGranularSurface(geometry, material, next)) {
        return std::nullopt;
    }
    return next;
}

} // namespace derivean::simulation::granularSurface
