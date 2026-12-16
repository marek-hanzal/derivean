#include "crustal-surface/fn/SelectVolcanicVentCells.hpp"

#include "crustal-surface/fn/CrustalStratigraphyHelpers.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::simulation::crustalSurface {
namespace {

constexpr double stefanBoltzmannConstant = 5.670374419e-8;

} // namespace

double computeFourthPowerValue(double value) noexcept {
    const double squared = value * value;
    return squared * squared;
}

double coolLavaTemperatureRadiatively(double initialTemperatureKelvin, double ambientTemperatureKelvin,
                                      double thicknessMeters, double densityKilogramsPerCubicMeter,
                                      double specificHeatJoulesPerKilogramKelvin, double emissivity,
                                      double exposedCrustFraction, double durationSeconds) noexcept {
    if (!(initialTemperatureKelvin > ambientTemperatureKelvin) || !(durationSeconds > 0.0)) {
        return std::max(initialTemperatureKelvin, ambientTemperatureKelvin);
    }
    const double heatCapacityPerSquareMeter = std::max(
        densityKilogramsPerCubicMeter * specificHeatJoulesPerKilogramKelvin * std::max(thicknessMeters, 0.25), 1.0);
    const double radiationCoefficient = std::max(emissivity * exposedCrustFraction, 1.0e-3) * stefanBoltzmannConstant;
    double temperature = initialTemperatureKelvin;
    const double ambientFourth = computeFourthPowerValue(ambientTemperatureKelvin);
    const double substepSeconds = durationSeconds * 0.25;
    for (int step = 0; step < 4; ++step) {
        const double excessFourth = std::max(0.0, computeFourthPowerValue(temperature) - ambientFourth);
        if (!(excessFourth > 0.0)) {
            return ambientTemperatureKelvin;
        }
        const double coolingRate = (radiationCoefficient * excessFourth) / heatCapacityPerSquareMeter;
        const double temperatureGap = temperature - ambientTemperatureKelvin;
        const double decayRatio = (coolingRate * substepSeconds) / std::max(temperatureGap, 1.0);
        temperature = ambientTemperatureKelvin + temperatureGap / (1.0 + decayRatio);
    }
    return std::max(temperature, ambientTemperatureKelvin);
}

VolcanicVentDistribution selectContinuousTensorVentCells(const world::voronoiSphere::VoronoiSphereGrid& surfaceGrid,
                                                         double planetRadiusMeters,
                                                         std::span<const std::uint32_t> childCells,
                                                         const CrustalSurfaceState& state) {
    VolcanicVentDistribution distribution{};
    if (childCells.empty()) {
        return distribution;
    }

    std::uint32_t pivotCell = childCells.front();
    double bestWeaknessScore = -1.0;
    for (std::uint32_t cell : childCells) {
        const double score = static_cast<double>(state.plasticDamage[cell]) +
                             1.0e14 * static_cast<double>(state.strainRateInvariantPerSecond[cell]);
        if (score > bestWeaknessScore ||
            (score == bestWeaknessScore &&
             state.surfaceElevationMeters[cell] < state.surfaceElevationMeters[pivotCell]) ||
            (score == bestWeaknessScore &&
             state.surfaceElevationMeters[cell] == state.surfaceElevationMeters[pivotCell] && cell < pivotCell)) {
            bestWeaknessScore = score;
            pivotCell = cell;
        }
    }

    const auto& pivotNormal = surfaceGrid.cellDirections[pivotCell];
    const auto& pivotEast = surfaceGrid.cellEastTangents[pivotCell];
    const auto& pivotNorth = surfaceGrid.cellNorthTangents[pivotCell];
    const core::Vector3Double pivotVelocity =
        core::addVectors(core::scaleVector(pivotEast, state.plateVelocityEastMetersPerSecond[pivotCell]),
                         core::scaleVector(pivotNorth, state.plateVelocityNorthMetersPerSecond[pivotCell]));

    double sumDistanceEastEast = 0.0;
    double sumDistanceEastNorth = 0.0;
    double sumDistanceNorthNorth = 0.0;
    double sumVelocityEastDistanceEast = 0.0;
    double sumVelocityEastDistanceNorth = 0.0;
    double sumVelocityNorthDistanceEast = 0.0;
    double sumVelocityNorthDistanceNorth = 0.0;

    for (std::uint32_t cell : childCells) {
        if (cell == pivotCell) {
            continue;
        }
        const core::Vector3Double offset =
            core::scaleVector(core::subtractVectors(surfaceGrid.cellDirections[cell], pivotNormal), planetRadiusMeters);
        const double offsetEast = core::computeDotProduct(offset, pivotEast);
        const double offsetNorth = core::computeDotProduct(offset, pivotNorth);
        const core::Vector3Double cellVelocity = core::addVectors(
            core::scaleVector(surfaceGrid.cellEastTangents[cell], state.plateVelocityEastMetersPerSecond[cell]),
            core::scaleVector(surfaceGrid.cellNorthTangents[cell], state.plateVelocityNorthMetersPerSecond[cell]));
        const core::Vector3Double deltaVelocity = core::subtractVectors(cellVelocity, pivotVelocity);
        const double deltaEast = core::computeDotProduct(deltaVelocity, pivotEast);
        const double deltaNorth = core::computeDotProduct(deltaVelocity, pivotNorth);

        sumDistanceEastEast += offsetEast * offsetEast;
        sumDistanceEastNorth += offsetEast * offsetNorth;
        sumDistanceNorthNorth += offsetNorth * offsetNorth;
        sumVelocityEastDistanceEast += deltaEast * offsetEast;
        sumVelocityEastDistanceNorth += deltaEast * offsetNorth;
        sumVelocityNorthDistanceEast += deltaNorth * offsetEast;
        sumVelocityNorthDistanceNorth += deltaNorth * offsetNorth;
    }

    const double determinant =
        sumDistanceEastEast * sumDistanceNorthNorth - sumDistanceEastNorth * sumDistanceEastNorth;
    if (determinant > 1.0 && childCells.size() >= 3U) {
        const double inverseDeterminant = 1.0 / determinant;
        const double gradientEastEast = (sumDistanceNorthNorth * sumVelocityEastDistanceEast -
                                         sumDistanceEastNorth * sumVelocityEastDistanceNorth) *
                                        inverseDeterminant;
        const double gradientEastNorth =
            (-sumDistanceEastNorth * sumVelocityEastDistanceEast + sumDistanceEastEast * sumVelocityEastDistanceNorth) *
            inverseDeterminant;
        const double gradientNorthEast = (sumDistanceNorthNorth * sumVelocityNorthDistanceEast -
                                          sumDistanceEastNorth * sumVelocityNorthDistanceNorth) *
                                         inverseDeterminant;
        const double gradientNorthNorth = (-sumDistanceEastNorth * sumVelocityNorthDistanceEast +
                                           sumDistanceEastEast * sumVelocityNorthDistanceNorth) *
                                          inverseDeterminant;

        const double meanExtension = 0.5 * (gradientEastEast + gradientNorthNorth);
        const double deviatoricHalf = 0.5 * (gradientEastEast - gradientNorthNorth);
        const double symmetricShear = 0.5 * (gradientEastNorth + gradientNorthEast);
        const double shearRadius = std::hypot(deviatoricHalf, symmetricShear);
        const double principalExtensionOne = meanExtension + shearRadius;
        const double principalExtensionTwo = meanExtension - shearRadius;

        if (principalExtensionOne > 0.0 && principalExtensionOne > 0.25 * std::abs(principalExtensionTwo) &&
            shearRadius + std::abs(meanExtension) > 1.0e-18) {
            const double extensionAngle = 0.5 * std::atan2(2.0 * symmetricShear, 2.0 * deviatoricHalf);
            const core::Vector3Double extensionAxis =
                core::addVectors(core::scaleVector(pivotEast, std::cos(extensionAngle)),
                                 core::scaleVector(pivotNorth, std::sin(extensionAngle)));
            const double cellSpacingMeters =
                planetRadiusMeters * std::sqrt(std::max(surfaceGrid.cellSolidAnglesSteradians[pivotCell], 1.0e-12));
            const double fissureHalfWidthMeters = std::max(0.65 * cellSpacingMeters, 1.0);

            double maximumWeight = 0.0;
            std::vector<double> candidateWeights(childCells.size(), 0.0);
            for (std::size_t index = 0U; index < childCells.size(); ++index) {
                const std::uint32_t cell = childCells[index];
                const core::Vector3Double offset = core::scaleVector(
                    core::subtractVectors(surfaceGrid.cellDirections[cell], pivotNormal), planetRadiusMeters);
                const double perpendicularMeters = std::abs(core::computeDotProduct(offset, extensionAxis));
                const double weight = (0.15 + static_cast<double>(state.plasticDamage[cell])) *
                                      std::exp(-(perpendicularMeters * perpendicularMeters) /
                                               (fissureHalfWidthMeters * fissureHalfWidthMeters));
                candidateWeights[index] = weight;
                maximumWeight = std::max(maximumWeight, weight);
            }

            if (maximumWeight > 0.0) {
                double weightSum = 0.0;
                for (std::size_t index = 0U; index < childCells.size(); ++index) {
                    if (candidateWeights[index] >= 0.15 * maximumWeight) {
                        distribution.ventCells.push_back(childCells[index]);
                        distribution.ventWeights.push_back(candidateWeights[index]);
                        weightSum += candidateWeights[index];
                    }
                }
                if (weightSum > 0.0) {
                    for (double& weight : distribution.ventWeights) {
                        weight /= weightSum;
                    }
                    distribution.isLinearFissure = distribution.ventCells.size() >= 2U;
                    return distribution;
                }
            }
        }
    }

    distribution.ventCells.push_back(pivotCell);
    distribution.ventWeights.push_back(1.0);
    return distribution;
}

void condenseVolcanicVolatileApron(const world::voronoiSphere::VoronoiSphereGrid& surfaceGrid, double radiusSquared,
                                   const VolcanicVentDistribution& vent,
                                   const crustalTectonics::VolcanicColumnEruptionRecord& record,
                                   CrustalSurfaceState& stateInOut) {
    if (record.volatileComponent == 0U || !(record.volatileExsolvedVolumeCubicMeters > 0.0) ||
        !(record.volatileCondensationTemperatureKelvin > 0.0)) {
        return;
    }
    std::vector<std::uint32_t> apronCells;
    std::vector<double> apronWeights;
    double apronWeightSum = 0.0;
    const auto considerCell = [&](std::uint32_t candidateCell, double weight) {
        if (static_cast<double>(stateInOut.surfaceSkinTemperatureKelvin[candidateCell]) >=
            record.volatileCondensationTemperatureKelvin) {
            return;
        }
        for (std::uint32_t existing : apronCells) {
            if (existing == candidateCell) {
                return;
            }
        }
        apronCells.push_back(candidateCell);
        apronWeights.push_back(weight);
        apronWeightSum += weight;
    };
    for (std::uint32_t ventCell : vent.ventCells) {
        considerCell(ventCell, 1.0);
        const std::uint8_t neighborCount = surfaceGrid.cellPolygonVertexCounts[ventCell];
        for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
            considerCell(surfaceGrid.cellNeighborIndices[ventCell][slot], 0.35);
        }
    }
    if (!(apronWeightSum > 0.0)) {
        return;
    }
    const std::uint8_t volatileKey = static_cast<std::uint8_t>(std::min<std::uint32_t>(record.volatileComponent, 255U));
    for (std::size_t slot = 0U; slot < apronCells.size(); ++slot) {
        const std::uint32_t cell = apronCells[slot];
        const double cellArea = radiusSquared * surfaceGrid.cellSolidAnglesSteradians[cell];
        if (!(cellArea > 0.0)) {
            continue;
        }
        const double condensateThickness =
            (record.volatileExsolvedVolumeCubicMeters * (apronWeights[slot] / apronWeightSum)) / cellArea;
        const double existingCap =
            std::max(static_cast<double>(stateInOut.layerThicknessMeters[surfaceCapLayerIndex][cell]), 0.0);
        mixLayerComposition(stateInOut, surfaceCapLayerIndex, cell, existingCap, condensateThickness, volatileKey, 0U,
                            0.0);
    }
}

} // namespace derivean::simulation::crustalSurface
