#pragma once

#include "mesoscale-incision/constant/MesoscaleIncisionConstants.hpp"
#include "mesoscale-incision/fn/InternalMesoscaleGridHelpers.hpp"
#include "mesoscale-incision/fn/InternalSubsurfaceFluidStencil.hpp"
#include "mesoscale-incision/schema/MesoscaleTileSolverWorkspace.hpp"
#include "mesoscale-incision/schema/PorousPermeabilityField.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <span>

namespace derivean::engine::mesoscaleIncision::detail {

// Symmetric upstream-thickness edge transmissivity T_ij = T_ji >= 0 preventing phantom outflow from dry uphill cells
// while guaranteeing exact pairwise flux cancellation Q_{i->j} + Q_{j->i} == 0 across all active interior edges.
[[nodiscard]] inline double evaluateSymmetricEdgeTransmissivity(double firstConductivity, double secondConductivity,
                                                                double firstHeadMeters, double secondHeadMeters,
                                                                double firstThicknessMeters,
                                                                double secondThicknessMeters) noexcept {
    const double sumConductivity = firstConductivity + secondConductivity;
    if (!(sumConductivity > 0.0)) {
        return 0.0;
    }
    const double harmonicConductivity = (2.0 * firstConductivity * secondConductivity) / sumConductivity;
    double upstreamThicknessMeters = 0.5 * (firstThicknessMeters + secondThicknessMeters);
    if (firstHeadMeters > secondHeadMeters) {
        upstreamThicknessMeters = firstThicknessMeters;
    } else if (secondHeadMeters > firstHeadMeters) {
        upstreamThicknessMeters = secondThicknessMeters;
    }
    return harmonicConductivity * std::max(0.0, upstreamThicknessMeters);
}

// Solves the exact piecewise-quadratic monotone flux balance F_i(h_i) = 0 on [baseMeters, surfaceMeters] in closed
// form, eliminating frozen-thickness Picard instability on steep bedrock slopes where delta_base >> saturatedThickness.
[[nodiscard]] inline double solveExactNonlinearNodeHead(double baseMeters, double surfaceMeters, double rechargeFlux,
                                                        std::uint32_t neighborCount,
                                                        const std::array<double, 4U>& neighborConductivities,
                                                        const std::array<double, 4U>& neighborHeads,
                                                        const std::array<double, 4U>& neighborThicknesses) noexcept {
    const auto evaluateFluxBalance = [&](double candidateHead) noexcept {
        double netOutflow = -rechargeFlux;
        const double candidateThickness = std::max(0.0, candidateHead - baseMeters);
        for (std::uint32_t entryIndex = 0U; entryIndex < neighborCount; ++entryIndex) {
            const double deltaHead = candidateHead - neighborHeads[entryIndex];
            if (deltaHead > 0.0) {
                netOutflow += neighborConductivities[entryIndex] * candidateThickness * deltaHead;
            } else if (deltaHead < 0.0) {
                netOutflow += neighborConductivities[entryIndex] * neighborThicknesses[entryIndex] * deltaHead;
            }
        }
        return netOutflow;
    };

    if (evaluateFluxBalance(baseMeters) >= 0.0) {
        return baseMeters;
    }
    if (evaluateFluxBalance(surfaceMeters) <= 0.0) {
        return surfaceMeters;
    }

    std::array<double, 4U> interiorBreakpoints{};
    std::uint32_t breakpointCount = 0U;
    for (std::uint32_t entryIndex = 0U; entryIndex < neighborCount; ++entryIndex) {
        const double candidateBreakpoint = neighborHeads[entryIndex];
        if (candidateBreakpoint > baseMeters && candidateBreakpoint < surfaceMeters) {
            std::uint32_t insertSlot = breakpointCount;
            while (insertSlot > 0U && interiorBreakpoints[insertSlot - 1U] > candidateBreakpoint) {
                interiorBreakpoints[insertSlot] = interiorBreakpoints[insertSlot - 1U];
                --insertSlot;
            }
            interiorBreakpoints[insertSlot] = candidateBreakpoint;
            ++breakpointCount;
        }
    }

    double lowHead = baseMeters;
    double highHead = surfaceMeters;
    for (std::uint32_t breakpointIndex = 0U; breakpointIndex < breakpointCount; ++breakpointIndex) {
        const double candidateHead = interiorBreakpoints[breakpointIndex];
        if (candidateHead <= lowHead) {
            continue;
        }
        if (evaluateFluxBalance(candidateHead) >= 0.0) {
            highHead = candidateHead;
            break;
        }
        lowHead = candidateHead;
    }
    if (!(highHead > lowHead)) {
        return lowHead;
    }

    double quadraticCoefficient = 0.0;
    double linearCoefficient = 0.0;
    double constantTerm = -rechargeFlux;
    for (std::uint32_t entryIndex = 0U; entryIndex < neighborCount; ++entryIndex) {
        const double conductivity = neighborConductivities[entryIndex];
        const double neighborHead = neighborHeads[entryIndex];
        if (neighborHead <= lowHead) {
            quadraticCoefficient += conductivity;
            linearCoefficient += conductivity * (baseMeters - neighborHead);
        } else {
            const double inflowConductance = conductivity * neighborThicknesses[entryIndex];
            linearCoefficient += inflowConductance;
            constantTerm -= inflowConductance * (neighborHead - baseMeters);
        }
    }

    if (quadraticCoefficient > 0.0) {
        const double discriminant =
            std::max(0.0, linearCoefficient * linearCoefficient - 4.0 * quadraticCoefficient * constantTerm);
        const double squareRootDiscriminant = std::sqrt(discriminant);
        double saturatedThicknessRoot = 0.0;
        if (linearCoefficient >= 0.0) {
            const double denominator = linearCoefficient + squareRootDiscriminant;
            if (denominator > 0.0) {
                saturatedThicknessRoot = -2.0 * constantTerm / denominator;
            }
        } else {
            saturatedThicknessRoot = (-linearCoefficient + squareRootDiscriminant) / (2.0 * quadraticCoefficient);
        }
        return std::clamp(baseMeters + saturatedThicknessRoot, lowHead, highHead);
    }
    if (linearCoefficient > 0.0) {
        return std::clamp(baseMeters - constantTerm / linearCoefficient, lowHead, highHead);
    }
    return highHead;
}

[[nodiscard]] inline double updateSingleNonlinearSubsurfaceNode(
    std::uint32_t nodeIndex, std::uint32_t gridSide, const PorousPermeabilityField& field,
    std::span<const double> surfaceElevationMeters, std::span<const double> rechargeInputCubicMetersPerSecond,
    const SubsurfaceFluidStencil& stencil, std::span<double> hydraulicHeadMeters) noexcept {
    const std::uint32_t rowIndex = nodeIndex / gridSide;
    const std::uint32_t columnIndex = nodeIndex - rowIndex * gridSide;
    const double baseMeters = field.sealingBaseElevationMeters[nodeIndex];
    const double surfaceMeters = surfaceElevationMeters[nodeIndex];
    const double nodeConductivity = field.effectiveHorizontalConductivityMetersPerSecond[nodeIndex];
    std::array<double, 4U> neighborConductivities{};
    std::array<double, 4U> neighborHeads{};
    std::array<double, 4U> neighborThicknesses{};
    std::uint32_t neighborCount = 0U;

    const auto appendNeighbor = [&](std::uint32_t neighborIndex, double harmonicConductivity) noexcept {
        if (field.activePermeableMask[neighborIndex] != 0U) {
            if (harmonicConductivity > 0.0) {
                const double neighborHead = hydraulicHeadMeters[neighborIndex];
                neighborConductivities[neighborCount] = harmonicConductivity;
                neighborHeads[neighborCount] = neighborHead;
                neighborThicknesses[neighborCount] =
                    std::max(0.0, neighborHead - field.sealingBaseElevationMeters[neighborIndex]);
                ++neighborCount;
            }
        } else if (nodeConductivity > 0.0) {
            const double exitHead = std::max(baseMeters, surfaceElevationMeters[neighborIndex]);
            if (exitHead < surfaceMeters) {
                neighborConductivities[neighborCount] = nodeConductivity;
                neighborHeads[neighborCount] = exitHead;
                neighborThicknesses[neighborCount] = 0.0;
                ++neighborCount;
            }
        }
    };

    if (rowIndex > 0U) {
        appendNeighbor(nodeIndex - gridSide, stencil.southHarmonicConductivity[nodeIndex - gridSide]);
    }
    if (rowIndex + 1U < gridSide) {
        appendNeighbor(nodeIndex + gridSide, stencil.southHarmonicConductivity[nodeIndex]);
    }
    if (columnIndex > 0U) {
        appendNeighbor(nodeIndex - 1U, stencil.eastHarmonicConductivity[nodeIndex - 1U]);
    }
    if (columnIndex + 1U < gridSide) {
        appendNeighbor(nodeIndex + 1U, stencil.eastHarmonicConductivity[nodeIndex]);
    }

    const double previousHead = hydraulicHeadMeters[nodeIndex];
    const double solvedHead =
        solveExactNonlinearNodeHead(baseMeters, surfaceMeters, rechargeInputCubicMetersPerSecond[nodeIndex],
                                    neighborCount, neighborConductivities, neighborHeads, neighborThicknesses);
    hydraulicHeadMeters[nodeIndex] = solvedHead;
    return std::abs(solvedHead - previousHead);
}

[[nodiscard]] inline double runSymmetricTopologicalNonlinearSweep(
    std::uint32_t gridSide, const PorousPermeabilityField& field, std::span<const double> surfaceElevationMeters,
    std::span<const double> rechargeInputCubicMetersPerSecond, const SubsurfaceFluidStencil& stencil,
    std::span<double> hydraulicHeadMeters) noexcept {
    double maximumDeltaMeters = 0.0;
    for (const std::uint32_t nodeIndex : stencil.activeNodesDescendingBase) {
        maximumDeltaMeters = std::max(
            maximumDeltaMeters,
            updateSingleNonlinearSubsurfaceNode(nodeIndex, gridSide, field, surfaceElevationMeters,
                                                rechargeInputCubicMetersPerSecond, stencil, hydraulicHeadMeters));
    }
    for (std::size_t reverseIndex = stencil.activeNodesDescendingBase.size(); reverseIndex > 0U; --reverseIndex) {
        const std::uint32_t nodeIndex = stencil.activeNodesDescendingBase[reverseIndex - 1U];
        maximumDeltaMeters = std::max(
            maximumDeltaMeters,
            updateSingleNonlinearSubsurfaceNode(nodeIndex, gridSide, field, surfaceElevationMeters,
                                                rechargeInputCubicMetersPerSecond, stencil, hydraulicHeadMeters));
    }
    return maximumDeltaMeters;
}

} // namespace derivean::engine::mesoscaleIncision::detail
