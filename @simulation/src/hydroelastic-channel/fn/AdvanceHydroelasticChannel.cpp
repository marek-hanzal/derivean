#include "hydroelastic-channel/fn/AdvanceHydroelasticChannel.hpp"

#include "free-surface-channel/fn/MeasureFreeSurfaceChannel.hpp"

#include <algorithm>
#include <cmath>
#include <numeric>

namespace derivean::simulation::hydroelasticChannel {
namespace {

[[nodiscard]] bool positiveFinite(double value) noexcept {
    return value > 0.0 && std::isfinite(value);
}

[[nodiscard]] double riseRate(std::span<const double> velocities, std::size_t cell, double depthOverLength) noexcept {
    const double incoming = cell > 0 ? velocities[cell - 1] : 0.0;
    const double outgoing = cell < velocities.size() ? velocities[cell] : 0.0;
    return depthOverLength * (incoming - outgoing);
}

[[nodiscard]] double curvatureStencil(std::span<const double> offsets, std::size_t cell) noexcept {
    return (offsets[cell + 1] - offsets[cell]) - (offsets[cell] - offsets[cell - 1]);
}

void addBendingPressure(std::span<const double> stiffness, std::span<const double> offsets, std::span<double> pressure) {
    for (std::size_t cell = 1; cell + 1 < offsets.size(); ++cell) {
        const double load = stiffness[cell] * curvatureStencil(offsets, cell);
        pressure[cell - 1] += load;
        pressure[cell] -= 2.0 * load;
        pressure[cell + 1] += load;
    }
}

[[nodiscard]] bool factorMidpointMatrix(std::span<double> matrix, std::size_t count) noexcept {
    for (std::size_t row = 0; row < count; ++row) {
        for (std::size_t column = 0; column <= row; ++column) {
            double entry = matrix[row * count + column];
            for (std::size_t neighbor = 0; neighbor < column; ++neighbor) {
                entry -= matrix[row * count + neighbor] * matrix[column * count + neighbor];
            }
            if (row == column) {
                if (!positiveFinite(entry)) return false;
                matrix[row * count + column] = std::sqrt(entry);
            } else {
                matrix[row * count + column] = entry / matrix[column * count + column];
            }
        }
    }
    return true;
}

void solveMidpoint(std::span<const double> factor, std::span<double> velocities) noexcept {
    const std::size_t count = velocities.size();
    for (std::size_t row = 0; row < count; ++row) {
        for (std::size_t column = 0; column < row; ++column) {
            velocities[row] -= factor[row * count + column] * velocities[column];
        }
        velocities[row] /= factor[row * count + row];
    }
    for (std::size_t remaining = count; remaining > 0; --remaining) {
        const std::size_t row = remaining - 1;
        velocities[row] /= factor[row * count + row];
        for (std::size_t column = 0; column < row; ++column) {
            velocities[column] -= factor[row * count + column] * velocities[row];
        }
    }
}

} // namespace

std::optional<HydroelasticChannelModel> prepareHydroelasticChannel(
    const freeSurfaceChannel::FreeSurfaceChannelGeometry& geometry, std::span<const double> lidThicknessesMeters,
    double lidDensityKilogramsPerCubicMeter, double youngModulusPascals, double poissonRatio, double stepSeconds) {
    if (lidThicknessesMeters.size() < 3 || !positiveFinite(geometry.cellLengthMeters) || !positiveFinite(geometry.widthMeters) ||
        !positiveFinite(geometry.referenceDepthMeters) || !positiveFinite(geometry.densityKilogramsPerCubicMeter) ||
        !positiveFinite(geometry.gravityMetersPerSecondSquared) || !positiveFinite(lidDensityKilogramsPerCubicMeter) ||
        !positiveFinite(youngModulusPascals) || !(poissonRatio > -1.0 && poissonRatio < 0.5) || !positiveFinite(stepSeconds)) {
        return std::nullopt;
    }
    const double cellLength = geometry.cellLengthMeters;
    const double cellLengthSquared = cellLength * cellLength;
    const double stiffnessFactor = youngModulusPascals /
        (12.0 * (1.0 - poissonRatio * poissonRatio) * cellLengthSquared * cellLengthSquared);
    const std::size_t cellCount = lidThicknessesMeters.size();
    const std::size_t faceCount = cellCount - 1;
    HydroelasticChannelModel model{geometry, stepSeconds, std::vector<double>(cellCount),
        std::vector<double>(cellCount), std::vector<double>(faceCount * faceCount)};
    for (std::size_t cell = 0; cell < cellCount; ++cell) {
        const double thickness = lidThicknessesMeters[cell];
        if (!std::isfinite(thickness) || thickness < 0.0) return std::nullopt;
        model.lidMassKilogramsPerSquareMeter[cell] = lidDensityKilogramsPerCubicMeter * thickness;
        model.bendingStiffnessPascalsPerMeter[cell] = stiffnessFactor * thickness * thickness * thickness;
    }
    const double gravity = geometry.gravityMetersPerSecondSquared;
    const double density = geometry.densityKilogramsPerCubicMeter;
    const double depth = geometry.referenceDepthMeters;
    const double maximumStiffness = std::ranges::max(model.bendingStiffnessPascalsPerMeter);
    // Upper bounds of four and sixteen for the staggered Laplacian and the curvature energy stencil.
    const double frequencyBound = 2.0 / cellLength * std::sqrt(depth * (gravity + 16.0 * maximumStiffness / density));
    if (!(stepSeconds * frequencyBound <= 1.0)) return std::nullopt;

    // Apply the normalized midpoint matrix to each basis face velocity once per fixed bench geometry.
    const double depthOverLength = depth / cellLength;
    const double pressureToAcceleration = 1.0 / (density * cellLength);
    const double midpointSquared = 0.25 * stepSeconds * stepSeconds;
    std::vector<double> basis(faceCount);
    std::vector<double> rates(cellCount);
    std::vector<double> pressure(cellCount);
    for (std::size_t column = 0; column < faceCount; ++column) {
        basis[column] = 1.0;
        for (std::size_t cell = 0; cell < cellCount; ++cell) {
            rates[cell] = riseRate(basis, cell, depthOverLength);
            pressure[cell] = density * gravity * rates[cell];
        }
        addBendingPressure(model.bendingStiffnessPascalsPerMeter, rates, pressure);
        for (std::size_t cell = 0; cell < cellCount; ++cell) {
            pressure[cell] = model.lidMassKilogramsPerSquareMeter[cell] * rates[cell] + midpointSquared * pressure[cell];
        }
        for (std::size_t row = column; row < faceCount; ++row) {
            model.midpointFactor[row * faceCount + column] = basis[row] +
                pressureToAcceleration * (pressure[row + 1] - pressure[row]);
        }
        basis[column] = 0.0;
    }

    if (!factorMidpointMatrix(model.midpointFactor, faceCount)) return std::nullopt;
    return model;
}

bool advanceHydroelasticChannel(const HydroelasticChannelModel& model,
    const freeSurfaceChannel::FreeSurfaceChannelState& current, HydroelasticChannelStep& trial,
    HydroelasticChannelWorkspace& workspace) {
    const auto& geometry = model.liquidGeometry;
    const auto& offsets = current.cellSurfaceOffsetsMeters;
    const auto& velocities = current.faceVelocitiesMetersPerSecond;
    const std::size_t cellCount = model.lidMassKilogramsPerSquareMeter.size();
    const double depth = geometry.referenceDepthMeters;
    const auto wetDepth = [&](double offset) { return positiveFinite(depth + offset); };
    if (&current == &trial.surface || offsets.size() != cellCount || velocities.size() + 1 != cellCount ||
        !std::ranges::all_of(offsets, wetDepth) ||
        !std::ranges::all_of(velocities, [](double value) { return std::isfinite(value); })) return false;

    const double step = model.stepSeconds;
    const double densityGravity = geometry.densityKilogramsPerCubicMeter * geometry.gravityMetersPerSecondSquared;
    const double depthOverLength = depth / geometry.cellLengthMeters;
    const double pressureToAcceleration = 1.0 / (geometry.densityKilogramsPerCubicMeter * geometry.cellLengthMeters);
    auto& rates = workspace.heightRates;
    auto& pressure = workspace.pressure;
    auto& midpoint = workspace.midpointVelocities;
    rates.resize(cellCount);
    pressure.resize(cellCount);
    midpoint.resize(velocities.size());
    for (std::size_t cell = 0; cell < cellCount; ++cell) {
        rates[cell] = riseRate(velocities, cell, depthOverLength);
        pressure[cell] = densityGravity * offsets[cell];
    }
    addBendingPressure(model.bendingStiffnessPascalsPerMeter, offsets, pressure);
    for (std::size_t cell = 0; cell < cellCount; ++cell) {
        pressure[cell] = model.lidMassKilogramsPerSquareMeter[cell] * rates[cell] - 0.5 * step * pressure[cell];
    }
    for (std::size_t face = 0; face < midpoint.size(); ++face) {
        midpoint[face] = velocities[face] + pressureToAcceleration * (pressure[face + 1] - pressure[face]);
    }
    solveMidpoint(model.midpointFactor, midpoint);

    auto& next = trial.surface;
    next = current;
    for (std::size_t face = 0; face < midpoint.size(); ++face) {
        const double transferredDepth = step * depthOverLength * midpoint[face];
        next.cellSurfaceOffsetsMeters[face] -= transferredDepth;
        next.cellSurfaceOffsetsMeters[face + 1] += transferredDepth;
        next.faceVelocitiesMetersPerSecond[face] = 2.0 * midpoint[face] - velocities[face];
    }
    if (!std::ranges::all_of(next.cellSurfaceOffsetsMeters, wetDepth)) return false;

    auto& basal = trial.lidPressureAnomaliesPascals;
    auto& head = trial.drivingPressureAnomaliesPascals;
    basal.resize(cellCount);
    head.resize(cellCount);
    for (std::size_t cell = 0; cell < cellCount; ++cell) {
        pressure[cell] = std::midpoint(offsets[cell], next.cellSurfaceOffsetsMeters[cell]);
        const double acceleration = (riseRate(next.faceVelocitiesMetersPerSecond, cell, depthOverLength) - rates[cell]) / step;
        basal[cell] = model.lidMassKilogramsPerSquareMeter[cell] * acceleration;
    }
    addBendingPressure(model.bendingStiffnessPascalsPerMeter, pressure, basal);
    for (std::size_t cell = 0; cell < cellCount; ++cell) head[cell] = basal[cell] + densityGravity * pressure[cell];
    return std::ranges::all_of(head, [](double value) { return std::isfinite(value); });
}

HydroelasticChannelBalance measureHydroelasticChannel(const HydroelasticChannelModel& model,
    const freeSurfaceChannel::FreeSurfaceChannelState& state) noexcept {
    const auto& geometry = model.liquidGeometry;
    const double depthOverLength = geometry.referenceDepthMeters / geometry.cellLengthMeters;
    const double halfCellArea = 0.5 * geometry.cellLengthMeters * geometry.widthMeters;
    HydroelasticChannelBalance balance{freeSurfaceChannel::measureFreeSurfaceChannel(geometry, state)};
    const auto& offsets = state.cellSurfaceOffsetsMeters;
    for (std::size_t cell = 0; cell < offsets.size(); ++cell) {
        const double speed = riseRate(state.faceVelocitiesMetersPerSecond, cell, depthOverLength);
        balance.lidKineticEnergyJoules += halfCellArea * model.lidMassKilogramsPerSquareMeter[cell] * speed * speed;
    }
    for (std::size_t cell = 1; cell + 1 < offsets.size(); ++cell) {
        const double curvature = curvatureStencil(offsets, cell);
        balance.bendingEnergyJoules += halfCellArea * model.bendingStiffnessPascalsPerMeter[cell] * curvature * curvature;
    }
    return balance;
}

} // namespace derivean::simulation::hydroelasticChannel
