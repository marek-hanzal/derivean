#include "crustal-tectonics/fn/UpdateMorphologyMemory.hpp"

#include "chronology/constant/JulianTime.hpp"
#include "crustal-tectonics/constant/CrustalTectonicsConstants.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <numbers>

namespace derivean::simulation::crustalTectonics {
namespace {

constexpr double fallbackThrustDipRadians = 29.5 * std::numbers::pi / 180.0;
constexpr double fallbackNormalDipRadians = 60.5 * std::numbers::pi / 180.0;
constexpr double strikeSlipDipRadians = 0.5 * std::numbers::pi;

[[nodiscard]] double selectFaultDipRadians(const TectonicColumnDiagnostics& firstColumn,
                                           const TectonicColumnDiagnostics& secondColumn, FaultRegime targetRegime,
                                           double fallbackRadians) noexcept {
    if (firstColumn.faultRegime == targetRegime && firstColumn.faultDipRadians > 0.05) {
        return firstColumn.faultDipRadians;
    }
    if (secondColumn.faultRegime == targetRegime && secondColumn.faultDipRadians > 0.05) {
        return secondColumn.faultDipRadians;
    }
    return fallbackRadians;
}

void refreshDominantEdgeDip(EdgeMorphologyState& edgeMemory, const TectonicColumnDiagnostics& firstColumn,
                            const TectonicColumnDiagnostics& secondColumn) noexcept {
    const double thrust = edgeMemory.cumulativeThrustShorteningMeters;
    const double rift = edgeMemory.cumulativeRiftExtensionMeters;
    const double strikeSlip = edgeMemory.cumulativeStrikeSlipOffsetMeters;
    if (thrust >= rift && thrust >= strikeSlip && thrust > 0.0) {
        edgeMemory.dominantFaultDipRadians =
            selectFaultDipRadians(firstColumn, secondColumn, FaultRegime::thrust, fallbackThrustDipRadians);
    } else if (rift >= thrust && rift >= strikeSlip && rift > 0.0) {
        edgeMemory.dominantFaultDipRadians =
            selectFaultDipRadians(firstColumn, secondColumn, FaultRegime::normal, fallbackNormalDipRadians);
    } else if (strikeSlip > 0.0) {
        edgeMemory.dominantFaultDipRadians = strikeSlipDipRadians;
    } else {
        edgeMemory.dominantFaultDipRadians = 0.0;
    }
}

} // namespace

PlanetaryMorphologyMemory initializeWorkingMorphologyMemory(const world::voronoiSphere::VoronoiSphereGrid& grid,
                                                            const PlanetaryMorphologyMemory* priorMorphologyMemory,
                                                            std::uint64_t nextRevision) {
    PlanetaryMorphologyMemory memory{};
    if (priorMorphologyMemory != nullptr && priorMorphologyMemory->columns.size() == grid.totalCellCount &&
        priorMorphologyMemory->edges.size() == grid.edges.size()) {
        memory = *priorMorphologyMemory;
    } else {
        memory.columns.assign(grid.totalCellCount, ColumnMorphologyState{});
        memory.edges.assign(grid.edges.size(), EdgeMorphologyState{});
    }
    memory.revision = nextRevision;
    return memory;
}

void updateCrustalMorphologyMemory(PlanetaryMorphologyMemory& morphologyMemory,
                                   const world::voronoiSphere::VoronoiSphereGrid& grid,
                                   const LithosphericStressField& stressField,
                                   std::span<const double> columnHeightChangeMeters, double durationSeconds,
                                   const CrustalTectonicsConfiguration& configuration) noexcept {
    const std::uint32_t columnCount = grid.totalCellCount;
    if (!(durationSeconds > 0.0) || !std::isfinite(durationSeconds) || morphologyMemory.columns.size() != columnCount ||
        morphologyMemory.edges.size() != grid.edges.size() || stressField.columns.size() != columnCount ||
        stressField.surfaceFluidMobilityFactors.size() != columnCount) {
        return;
    }

    const double strainHealingTimescaleSeconds =
        defaultPlasticStrainHealingTimescaleYears * chronology::secondsPerJulianYear;
    const double isostaticRelaxationTimescaleSeconds =
        defaultMorphologyIsostaticRelaxationTimescaleYears * chronology::secondsPerJulianYear;
    const double strainHealingFactor = std::exp(-durationSeconds / strainHealingTimescaleSeconds);
    const double isostaticRelaxationFactor = std::exp(-durationSeconds / isostaticRelaxationTimescaleSeconds);

    for (std::uint32_t columnIndex = 0U; columnIndex < columnCount; ++columnIndex) {
        auto& columnMemory = morphologyMemory.columns[columnIndex];
        const double mobility = std::clamp(stressField.surfaceFluidMobilityFactors[columnIndex], 0.0, 1.0);
        if (mobility >= 0.5) {
            columnMemory.accumulatedPlasticStrain = 0.0;
            columnMemory.cumulativeThrustUpliftMeters = 0.0;
            columnMemory.cumulativeRiftSubsidenceMeters = 0.0;
            continue;
        }

        const double solidFactor = 1.0 - mobility;
        columnMemory.accumulatedPlasticStrain *= strainHealingFactor;
        columnMemory.cumulativeThrustUpliftMeters *= isostaticRelaxationFactor;
        columnMemory.cumulativeRiftSubsidenceMeters *= isostaticRelaxationFactor;

        const auto& diagnostic = stressField.columns[columnIndex];
        if (diagnostic.faultRegime != FaultRegime::none) {
            const double meanStrainRate = 0.5 * diagnostic.horizontalDivergencePerSecond;
            const double strainRateInvariant =
                std::sqrt(3.0 * meanStrainRate * meanStrainRate +
                          diagnostic.shearStrainRatePerSecond * diagnostic.shearStrainRatePerSecond);
            const double plasticStrainIncrement =
                configuration.basalCrustalCouplingEfficiency * solidFactor * strainRateInvariant * durationSeconds;
            if (std::isfinite(plasticStrainIncrement) && plasticStrainIncrement > 0.0) {
                columnMemory.accumulatedPlasticStrain =
                    std::clamp(columnMemory.accumulatedPlasticStrain + plasticStrainIncrement, 0.0,
                               defaultMaximumAccumulatedPlasticStrain);
            }
        }

        if (columnIndex < columnHeightChangeMeters.size()) {
            const double heightDeltaMeters = columnHeightChangeMeters[columnIndex];
            if (std::isfinite(heightDeltaMeters)) {
                if (heightDeltaMeters > 0.0) {
                    columnMemory.cumulativeThrustUpliftMeters += heightDeltaMeters;
                } else if (heightDeltaMeters < 0.0) {
                    columnMemory.cumulativeRiftSubsidenceMeters += -heightDeltaMeters;
                }
            }
        }
    }

    const bool hasBasalVelocities = stressField.basalVelocitiesMetersPerSecond.size() == columnCount;
    for (std::size_t edgeIndex = 0U; edgeIndex < grid.edges.size(); ++edgeIndex) {
        const auto& edge = grid.edges[edgeIndex];
        const std::uint32_t firstColumn = edge.firstCellIndex;
        const std::uint32_t secondColumn = edge.secondCellIndex;
        auto& edgeMemory = morphologyMemory.edges[edgeIndex];

        const double meanMobility = 0.5 * (std::clamp(stressField.surfaceFluidMobilityFactors[firstColumn], 0.0, 1.0) +
                                           std::clamp(stressField.surfaceFluidMobilityFactors[secondColumn], 0.0, 1.0));
        const double solidFactor = 1.0 - meanMobility;
        if (solidFactor <= 0.25) {
            edgeMemory = EdgeMorphologyState{};
            continue;
        }

        edgeMemory.cumulativeThrustShorteningMeters *= isostaticRelaxationFactor;
        edgeMemory.cumulativeRiftExtensionMeters *= isostaticRelaxationFactor;
        edgeMemory.cumulativeStrikeSlipOffsetMeters *= isostaticRelaxationFactor;

        const auto& firstDiagnostic = stressField.columns[firstColumn];
        const auto& secondDiagnostic = stressField.columns[secondColumn];
        if (!hasBasalVelocities ||
            (firstDiagnostic.faultRegime == FaultRegime::none && secondDiagnostic.faultRegime == FaultRegime::none)) {
            continue;
        }

        const core::Vector3Double midpointUnit = core::normalizeVector(edge.midpointDirection);
        const core::Vector3Double centerDelta =
            core::subtractVectors(grid.cellDirections[secondColumn], grid.cellDirections[firstColumn]);
        const core::Vector3Double edgeNormalUnit =
            core::normalizeVector(core::projectOntoTangentPlane(centerDelta, midpointUnit));
        const core::Vector3Double voronoiSpan =
            core::subtractVectors(edge.voronoiEndDirection, edge.voronoiStartDirection);
        const core::Vector3Double edgeStrikeUnit =
            core::normalizeVector(core::projectOntoTangentPlane(voronoiSpan, midpointUnit));

        const core::Vector3Double firstVelocity =
            core::projectOntoTangentPlane(stressField.basalVelocitiesMetersPerSecond[firstColumn], midpointUnit);
        const core::Vector3Double secondVelocity =
            core::projectOntoTangentPlane(stressField.basalVelocitiesMetersPerSecond[secondColumn], midpointUnit);
        const core::Vector3Double relativeVelocity = core::subtractVectors(secondVelocity, firstVelocity);

        const double normalRelativeSpeed = core::computeDotProduct(relativeVelocity, edgeNormalUnit);
        const double shearRelativeSpeed = std::abs(core::computeDotProduct(relativeVelocity, edgeStrikeUnit));
        const double meanUnconstrainedStress = 0.5 * (stressField.unconstrainedViscousStressPascals[firstColumn] +
                                                      stressField.unconstrainedViscousStressPascals[secondColumn]);
        const double meanYieldStress = 0.5 * (firstDiagnostic.yieldStressPascals + secondDiagnostic.yieldStressPascals);
        const double yieldCoupling = (meanUnconstrainedStress + meanYieldStress > 0.0)
                                         ? (meanUnconstrainedStress / (meanUnconstrainedStress + meanYieldStress))
                                         : 0.0;
        const double displacementScale =
            configuration.basalCrustalCouplingEfficiency * solidFactor * yieldCoupling * durationSeconds;

        const double absoluteNormalSpeed = std::abs(normalRelativeSpeed);
        if (absoluteNormalSpeed >= configuration.andersonDivergenceToShearRatio * shearRelativeSpeed &&
            absoluteNormalSpeed > 0.0) {
            if (normalRelativeSpeed < 0.0) {
                edgeMemory.cumulativeThrustShorteningMeters += displacementScale * (-normalRelativeSpeed);
            } else {
                edgeMemory.cumulativeRiftExtensionMeters += displacementScale * normalRelativeSpeed;
            }
        } else if (shearRelativeSpeed > 0.0) {
            edgeMemory.cumulativeStrikeSlipOffsetMeters += displacementScale * shearRelativeSpeed;
        }
        refreshDominantEdgeDip(edgeMemory, firstDiagnostic, secondDiagnostic);
    }
}

void updateVolcanicColumnMorphology(ColumnMorphologyState& columnMemory, const core::Vector3Double& columnDirectionUnit,
                                    double surfaceAreaSquareMeters, double ambientSurfaceTemperatureKelvin,
                                    double surfaceFluidMobilityFactor, double eruptedVolumeCubicMeters,
                                    double eruptedMagmaTemperatureKelvin, double durationSeconds) noexcept {
    if (surfaceFluidMobilityFactor >= 0.5) {
        columnMemory.cumulativeVolcanicVolumeCubicMeters = 0.0;
        columnMemory.cumulativeVolcanicDepositMeters = 0.0;
        columnMemory.volcanicVentDirectionUnit = {};
        columnMemory.volcanicVentTemperatureKelvin = 0.0;
        return;
    }

    if (eruptedVolumeCubicMeters > 0.0 && std::isfinite(eruptedVolumeCubicMeters)) {
        if (core::computeVectorLength(columnMemory.volcanicVentDirectionUnit) < 0.5) {
            columnMemory.volcanicVentDirectionUnit = core::normalizeVector(columnDirectionUnit);
        }
        columnMemory.cumulativeVolcanicVolumeCubicMeters += eruptedVolumeCubicMeters;
        if (surfaceAreaSquareMeters > 0.0) {
            columnMemory.cumulativeVolcanicDepositMeters =
                columnMemory.cumulativeVolcanicVolumeCubicMeters / surfaceAreaSquareMeters;
        }
        columnMemory.volcanicVentTemperatureKelvin =
            std::max(ambientSurfaceTemperatureKelvin, eruptedMagmaTemperatureKelvin);
        return;
    }

    if (columnMemory.cumulativeVolcanicVolumeCubicMeters > 0.0 && durationSeconds > 0.0 &&
        std::isfinite(durationSeconds)) {
        const double coolingTimescaleSeconds =
            defaultVolcanicVentCoolingTimescaleYears * chronology::secondsPerJulianYear;
        const double coolingDecay = std::exp(-durationSeconds / coolingTimescaleSeconds);
        columnMemory.volcanicVentTemperatureKelvin =
            ambientSurfaceTemperatureKelvin +
            (columnMemory.volcanicVentTemperatureKelvin - ambientSurfaceTemperatureKelvin) * coolingDecay;
    }
}

} // namespace derivean::simulation::crustalTectonics
