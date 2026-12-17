#include "crustal-surface/fn/DistributeBuoyantFluidByPermeability.hpp"

#include "matter/fn/MaterialTotals.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>

namespace derivean::simulation::crustalSurface {
namespace {

// Continuous local crustal hydraulic permeability weights:
// k_i = k_base + k_damage * D_i^2 + k_strain * (strainRate_i / (strainRate_i + strainRateReference)).
// Moderated ~4.4x peak-to-baseline permeability contrast focuses eruptions along fractures and rifts while preventing
// broad mantle plumes from draining exclusively into narrow damaged perimeters.
constexpr double baselinePermeabilityFactor = 0.35;
constexpr double damagePermeabilityFactor = 0.85;
constexpr double strainRatePermeabilityFactor = 0.35;
constexpr double referenceTectonicStrainRatePerSecond = 1.0e-15;

} // namespace

double computeFluidLiquidFraction(double temperatureKelvin, double solidusTemperatureKelvin,
                                  double liquidusTemperatureKelvin) noexcept {
    if (liquidusTemperatureKelvin > solidusTemperatureKelvin) {
        return std::clamp((temperatureKelvin - solidusTemperatureKelvin) /
                              (liquidusTemperatureKelvin - solidusTemperatureKelvin),
                          0.0, 1.0);
    }
    return temperatureKelvin > solidusTemperatureKelvin ? 1.0 : 0.0;
}

SurfaceFluidPermeabilityDistribution distributeBuoyantFluidByPermeability(
    const world::voronoiSphere::VoronoiSphereGrid& surfaceGrid, std::span<const std::uint32_t> supportCells,
    const CrustalSurfaceState& state, std::span<const double> barycentricHatWeights) {
    SurfaceFluidPermeabilityDistribution distribution{};
    if (supportCells.empty()) {
        return distribution;
    }

    const bool useHatWeights = barycentricHatWeights.size() == supportCells.size();

    // When C0 L_mantle barycentric hat weights are supplied, apply one exact area-weighted conservative 1-ring
    // smoothing pass over the sparse support + its 1-ring boundary so the smoothed column kernel forms a C1-smooth
    // partition of unity across L_mantle triangle edges without coarse vertex cones or triangle-center dimples.
    std::vector<std::uint32_t> resolvedCells;
    std::vector<double> resolvedHatWeights;
    if (useHatWeights) {
        resolvedCells.reserve(supportCells.size() * 2U);
        std::vector<double> rawWeights;
        rawWeights.reserve(supportCells.size() * 2U);
        const auto findOrInsertCell = [&](std::uint32_t candidateCell) -> std::size_t {
            for (std::size_t index = 0U; index < resolvedCells.size(); ++index) {
                if (resolvedCells[index] == candidateCell) {
                    return index;
                }
            }
            const std::size_t insertedIndex = resolvedCells.size();
            resolvedCells.push_back(candidateCell);
            rawWeights.push_back(0.0);
            return insertedIndex;
        };
        for (std::size_t slot = 0U; slot < supportCells.size(); ++slot) {
            const double weight = std::clamp(barycentricHatWeights[slot], 0.0, 1.0);
            if (!(weight > 0.0)) {
                continue;
            }
            const std::uint32_t cellIndex = supportCells[slot];
            const std::size_t localIndex = findOrInsertCell(cellIndex);
            rawWeights[localIndex] += weight;
            const std::uint8_t neighborCount =
                std::min<std::uint8_t>(surfaceGrid.cellPolygonVertexCounts[cellIndex], 6U);
            for (std::uint8_t neighborSlot = 0U; neighborSlot < neighborCount; ++neighborSlot) {
                (void)findOrInsertCell(surfaceGrid.cellNeighborIndices[cellIndex][neighborSlot]);
            }
        }
        // Sort ascending by cellIndex for deterministic canonical ordering.
        std::vector<std::size_t> sortedOrder(resolvedCells.size());
        for (std::size_t index = 0U; index < sortedOrder.size(); ++index) {
            sortedOrder[index] = index;
        }
        std::ranges::sort(sortedOrder, [&](std::size_t left, std::size_t right) noexcept {
            return resolvedCells[left] < resolvedCells[right];
        });
        std::vector<std::uint32_t> canonicalCells(resolvedCells.size());
        std::vector<double> canonicalRawWeights(rawWeights.size());
        for (std::size_t index = 0U; index < sortedOrder.size(); ++index) {
            canonicalCells[index] = resolvedCells[sortedOrder[index]];
            canonicalRawWeights[index] = rawWeights[sortedOrder[index]];
        }
        resolvedCells.swap(canonicalCells);
        rawWeights.swap(canonicalRawWeights);

        constexpr double smoothingStrength = 0.65;
        constexpr double fluxCoefficient = smoothingStrength / 6.0;
        resolvedHatWeights.resize(resolvedCells.size(), 0.0);
        for (std::size_t localIndex = 0U; localIndex < resolvedCells.size(); ++localIndex) {
            const std::uint32_t cellIndex = resolvedCells[localIndex];
            const double cellSolidAngle = surfaceGrid.cellSolidAnglesSteradians[cellIndex];
            const double centerWeight = rawWeights[localIndex];
            if (!(cellSolidAngle > 0.0)) {
                resolvedHatWeights[localIndex] = centerWeight;
                continue;
            }
            const std::uint8_t neighborCount =
                std::min<std::uint8_t>(surfaceGrid.cellPolygonVertexCounts[cellIndex], 6U);
            double netFlux = 0.0;
            for (std::uint8_t neighborSlot = 0U; neighborSlot < neighborCount; ++neighborSlot) {
                const std::uint32_t neighborCell = surfaceGrid.cellNeighborIndices[cellIndex][neighborSlot];
                const auto iterator = std::ranges::lower_bound(resolvedCells, neighborCell);
                const double neighborWeight =
                    (iterator != resolvedCells.end() && *iterator == neighborCell)
                        ? rawWeights[static_cast<std::size_t>(iterator - resolvedCells.begin())]
                        : 0.0;
                const double symmetricAreaWeight =
                    std::min(cellSolidAngle, surfaceGrid.cellSolidAnglesSteradians[neighborCell]);
                netFlux += symmetricAreaWeight * (neighborWeight - centerWeight);
            }
            resolvedHatWeights[localIndex] = std::max(0.0, centerWeight + (fluxCoefficient * netFlux) / cellSolidAngle);
        }
    }

    const std::size_t candidateCount = useHatWeights ? resolvedCells.size() : supportCells.size();
    distribution.sourceCells.reserve(candidateCount);
    distribution.sourceWeights.reserve(candidateCount);
    world::CompensatedSum totalWeightSum{};

    for (std::size_t slot = 0U; slot < candidateCount; ++slot) {
        const std::uint32_t cellIndex = useHatWeights ? resolvedCells[slot] : supportCells[slot];
        const double solidAngle = surfaceGrid.cellSolidAnglesSteradians[cellIndex];
        const double hatWeight = useHatWeights ? resolvedHatWeights[slot] : 1.0;
        if (!(solidAngle > 0.0) || !(hatWeight > 0.0)) {
            continue;
        }
        const double damage = std::clamp(static_cast<double>(state.plasticDamage[cellIndex]), 0.0, 1.0);
        const double strainRate = std::max(static_cast<double>(state.strainRateInvariantPerSecond[cellIndex]), 0.0);
        const double normalizedStrainRate = strainRate / (strainRate + referenceTectonicStrainRatePerSecond);
        const double hydraulicPermeability = baselinePermeabilityFactor + damagePermeabilityFactor * damage * damage +
                                             strainRatePermeabilityFactor * normalizedStrainRate;
        const double weightedPermeability = hatWeight * hydraulicPermeability * solidAngle;
        if (!(weightedPermeability > 0.0)) {
            continue;
        }
        distribution.sourceCells.push_back(cellIndex);
        distribution.sourceWeights.push_back(weightedPermeability);
        world::accumulate(totalWeightSum, weightedPermeability);
    }

    const double totalWeight = world::combined(totalWeightSum);
    if (totalWeight > 0.0) {
        const double inverseTotalWeight = 1.0 / totalWeight;
        for (double& weight : distribution.sourceWeights) {
            weight *= inverseTotalWeight;
        }
    } else if (!distribution.sourceWeights.empty()) {
        const double uniformWeight = 1.0 / static_cast<double>(distribution.sourceWeights.size());
        std::ranges::fill(distribution.sourceWeights, uniformWeight);
    }
    return distribution;
}

} // namespace derivean::simulation::crustalSurface
