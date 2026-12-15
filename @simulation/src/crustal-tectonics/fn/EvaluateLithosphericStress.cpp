#include "crustal-tectonics/fn/EvaluateLithosphericStress.hpp"

#include "crustal-tectonics/constant/CrustalTectonicsConstants.hpp"
#include "gravity/constant/NewtonianGravitationalConstant.hpp"
#include "matter/fn/ColumnGeometry.hpp"
#include "matter/fn/MaterialFields.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "rheology/fn/ShearViscosity.hpp"
#include "thermodynamics/fn/ComponentLaws.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"

#include <algorithm>
#include <cmath>
#include <format>
#include <vector>

namespace derivean::simulation::crustalTectonics {
namespace {

struct SurfaceBrittleProperties {
    double frictionCoefficient = 0.0;
    double cohesionPascals = 0.0;
    double fluidMobilityFactor = 0.0;
    bool isMolten = false;
};

[[nodiscard]] std::expected<SurfaceBrittleProperties, std::string> evaluateSurfaceBrittleProperties(
    const thermodynamics::ThermodynamicState& state, std::span<const thermodynamics::ComponentLaw> laws,
    std::uint32_t cellIndex) {
    double totalVolume = 0.0;
    double liquidVolume = 0.0;
    double weightedFriction = 0.0;
    double weightedCohesion = 0.0;
    double weightedPercolation = 0.0;
    for (const auto& phase : state.components) {
        const auto* equation = thermodynamics::findMaterialEquationOfState(laws, phase.component);
        if (equation == nullptr) {
            return std::unexpected(std::format(
                "Crustal tectonics missing equation of state for component {} at cell {}", phase.component, cellIndex));
        }
        const double speciesVolume = phase.solidVolumeCubicMeters + phase.liquidVolumeCubicMeters;
        if (!(speciesVolume > 0.0)) {
            continue;
        }
        totalVolume += speciesVolume;
        liquidVolume += phase.liquidVolumeCubicMeters;
        weightedFriction += speciesVolume * equation->internalFrictionCoefficient;
        weightedCohesion += speciesVolume * equation->cohesionPascals;
        weightedPercolation += speciesVolume * equation->meltPercolationThreshold;
    }
    if (!(totalVolume > 0.0)) {
        return SurfaceBrittleProperties{};
    }
    const double liquidFraction = std::clamp(liquidVolume / totalVolume, 0.0, 1.0);
    const double percolationThreshold = std::clamp(weightedPercolation / totalVolume, 0.0, 1.0);
    return SurfaceBrittleProperties{
        .frictionCoefficient = weightedFriction / totalVolume,
        .cohesionPascals = weightedCohesion / totalVolume,
        .fluidMobilityFactor = rheology::computeSmoothFluidMobilityFactor(liquidFraction, percolationThreshold),
        .isMolten = liquidFraction >= percolationThreshold,
    };
}

} // namespace

std::expected<LithosphericStressField, std::string> evaluateLithosphericStress(
    const world::MaterialFields& fields, std::span<const thermodynamics::ThermodynamicState> states,
    std::span<const thermodynamics::ComponentLaw> laws,
    std::span<const double> upperMantleEdgeVelocitiesMetersPerSecond,
    std::span<const double> cellCreepingViscositiesPascalSeconds,
    std::span<const double> columnConvectiveHeatFluxWattsPerSquareMeter,
    const CrustalTectonicsConfiguration& configuration, const PlanetaryMorphologyMemory* priorMorphologyMemory) {
    const auto& grid = *fields.grid;
    const std::uint32_t columnCount = grid.totalCellCount;
    const std::uint32_t radialLayerCount = fields.radialLayerCount;
    const std::uint32_t upperMantleLayer = radialLayerCount >= 2U ? (radialLayerCount - 2U) : 0U;

    if (upperMantleEdgeVelocitiesMetersPerSecond.size() != grid.edges.size() ||
        cellCreepingViscositiesPascalSeconds.size() != world::cellCount(fields) ||
        columnConvectiveHeatFluxWattsPerSquareMeter.size() != columnCount) {
        return std::unexpected("Lithospheric stress evaluation received inconsistent grid or field dimensions");
    }

    // 1. Reconstruct basal tangent velocity vectors in layer K-2 using exact Perot (2000) Voronoi duality.
    std::vector<core::Vector3Double> basalVelocities(columnCount);
    std::vector<double> horizontalDivergences(columnCount, 0.0);
    std::vector<double> upperMantleRadii(columnCount, 0.0);

    for (std::uint32_t columnIndex = 0U; columnIndex < columnCount; ++columnIndex) {
        const std::uint32_t mantleCell = world::columnCellIndex(columnIndex, upperMantleLayer, radialLayerCount);
        const double radius = world::columnCellCentroidRadiusMeters(fields.innerRadiusMeters[mantleCell],
                                                                    fields.outerRadiusMeters[mantleCell]);
        upperMantleRadii[columnIndex] = radius;
        const double solidAngle = grid.cellSolidAnglesSteradians[columnIndex];
        const std::uint8_t neighborCount = grid.cellPolygonVertexCounts[columnIndex];
        core::Vector3Double tangentAccumulator{};
        double divergenceFlux = 0.0;
        for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
            const std::uint32_t edgeIndex = grid.cellIncidentEdgeIndices[columnIndex][slot];
            const double edgeSign = static_cast<double>(grid.cellIncidentEdgeSigns[columnIndex][slot]);
            const auto& edge = grid.edges[edgeIndex];
            const double outwardSpeed = edgeSign * upperMantleEdgeVelocitiesMetersPerSecond[edgeIndex];
            const auto& outwardTangent =
                (edgeSign > 0.0) ? edge.outwardTangentFromFirst : edge.outwardTangentFromSecond;
            const double weight = edge.edgeArcRadians * edge.centerArcRadians * outwardSpeed;
            tangentAccumulator = core::addVectors(tangentAccumulator, core::scaleVector(outwardTangent, weight));
            divergenceFlux += edge.edgeArcRadians * outwardSpeed;
        }
        if (solidAngle > 0.0) {
            basalVelocities[columnIndex] = core::projectOntoTangentPlane(
                core::scaleVector(tangentAccumulator, 0.5 / solidAngle), grid.cellDirections[columnIndex]);
            horizontalDivergences[columnIndex] = radius > 0.0 ? (divergenceFlux / (solidAngle * radius)) : 0.0;
        }
    }

    // 2. Compute discrete Gauss 2D strain-rate tensor, deviatoric stress, Byerlee yield, and Anderson faults.
    const double totalPlanetMass = world::componentMassKilograms(fields.components);
    constexpr double gravitationalConstant = gravity::newtonianGravitationalConstantCubicMetersPerKilogramSecondSquared;
    LithosphericStressField result{};
    result.columns.resize(columnCount);
    result.unconstrainedViscousStressPascals.assign(columnCount, 0.0);
    result.surfaceFluidMobilityFactors.assign(columnCount, 0.0);
    result.surfaceCohesionPascals.assign(columnCount, 0.0);

    for (std::uint32_t columnIndex = 0U; columnIndex < columnCount; ++columnIndex) {
        const double solidAngle = grid.cellSolidAnglesSteradians[columnIndex];
        const double radius = upperMantleRadii[columnIndex];
        const auto& normal = grid.cellDirections[columnIndex];
        const auto& east = grid.cellEastTangents[columnIndex];
        const auto& north = grid.cellNorthTangents[columnIndex];
        const std::uint8_t neighborCount = grid.cellPolygonVertexCounts[columnIndex];

        double gradientEastEast = 0.0;
        double gradientEastNorth = 0.0;
        double gradientNorthEast = 0.0;
        double gradientNorthNorth = 0.0;
        const double inverseDenominator = (solidAngle > 0.0 && radius > 0.0) ? (1.0 / (solidAngle * radius)) : 0.0;

        for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
            const std::uint32_t edgeIndex = grid.cellIncidentEdgeIndices[columnIndex][slot];
            const std::int8_t edgeSign = grid.cellIncidentEdgeSigns[columnIndex][slot];
            const auto& edge = grid.edges[edgeIndex];
            const std::uint32_t neighborColumn = (edgeSign > 0) ? edge.secondCellIndex : edge.firstCellIndex;
            const auto& outwardTangent = (edgeSign > 0) ? edge.outwardTangentFromFirst : edge.outwardTangentFromSecond;
            const core::Vector3Double transportedNeighbor =
                core::projectOntoTangentPlane(basalVelocities[neighborColumn], normal);
            const core::Vector3Double midpointVelocity =
                core::scaleVector(core::addVectors(basalVelocities[columnIndex], transportedNeighbor), 0.5);
            const double velocityEast = core::computeDotProduct(midpointVelocity, east);
            const double velocityNorth = core::computeDotProduct(midpointVelocity, north);
            const double tangentEast = core::computeDotProduct(outwardTangent, east);
            const double tangentNorth = core::computeDotProduct(outwardTangent, north);
            const double edgeWeight = edge.edgeArcRadians * inverseDenominator;

            gradientEastEast += edgeWeight * velocityEast * tangentEast;
            gradientEastNorth += edgeWeight * velocityEast * tangentNorth;
            gradientNorthEast += edgeWeight * velocityNorth * tangentEast;
            gradientNorthNorth += edgeWeight * velocityNorth * tangentNorth;
        }

        const double divergence = horizontalDivergences[columnIndex];
        const double meanStrainRate = 0.5 * divergence;
        const double deviatoricDifference = 0.5 * (gradientEastEast - gradientNorthNorth);
        const double offDiagonalShear = 0.5 * (gradientEastNorth + gradientNorthEast);
        const double shearStrainRate = std::hypot(deviatoricDifference, offDiagonalShear);
        const double principalExtensionAngle = 0.5 * std::atan2(2.0 * offDiagonalShear, 2.0 * deviatoricDifference);
        const double secondStrainRateInvariant =
            std::sqrt(3.0 * meanStrainRate * meanStrainRate + shearStrainRate * shearStrainRate);

        const std::uint32_t surfaceCell = world::surfaceCellIndex(columnIndex, radialLayerCount);
        auto brittleResult = evaluateSurfaceBrittleProperties(states[surfaceCell], laws, surfaceCell);
        if (!brittleResult) {
            return std::unexpected(std::move(brittleResult.error()));
        }

        // Viscous lithospheric stress driven by basal convective strain rate, capped by depth-averaged effective
        // Byerlee brittle yield across the seismogenic layer [0, z_brittle]
        // (Byerlee 1978; Brace & Kohlstedt 1980; Tackley 2000; Turcotte & Schubert 2014 Ch. 8).
        const double lithosphereViscosity = cellCreepingViscositiesPascalSeconds[surfaceCell];
        const double unconstrainedStress = 2.0 * lithosphereViscosity * secondStrainRateInvariant;
        const double surfaceRadius = std::max(fields.surfaceRadiusMeters[columnIndex], 1.0);
        const double surfaceGravity = gravitationalConstant * totalPlanetMass / (surfaceRadius * surfaceRadius);
        const double seismogenicOverburden = 0.5 * defaultEffectiveOverburdenStressFactor *
                                             states[surfaceCell].densityKilogramsPerCubicMeter * surfaceGravity *
                                             defaultBrittleCrustReferenceDepthMeters;
        const double confiningPressure =
            std::min(std::max(0.0, states[surfaceCell].pressurePascals), seismogenicOverburden);
        const double intactYieldStress =
            brittleResult->cohesionPascals + brittleResult->frictionCoefficient * confiningPressure;
        // Accumulated brittle plastic strain weakens mature fault sutures up to ~40% (Lavier et al. 2000; Tackley
        // 2000).
        const double accumulatedStrain =
            (priorMorphologyMemory != nullptr && columnIndex < priorMorphologyMemory->columns.size() &&
             !brittleResult->isMolten)
                ? std::max(0.0, priorMorphologyMemory->columns[columnIndex].accumulatedPlasticStrain)
                : 0.0;
        const double weakeningFraction = defaultMaximumPlasticWeakeningFraction *
                                         (1.0 - std::exp(-accumulatedStrain / defaultPlasticStrainWeakeningReference));
        const double yieldStress = intactYieldStress * (1.0 - weakeningFraction);
        const double cappedDeviatoricStress =
            yieldStress > 0.0 ? std::min(unconstrainedStress, yieldStress) : unconstrainedStress;

        const AndersonFaultClassification fault = classifyAndersonFault(
            divergence, shearStrainRate, principalExtensionAngle, east, north, brittleResult->frictionCoefficient,
            unconstrainedStress, yieldStress, brittleResult->isMolten, configuration.minimumTectonicStrainRatePerSecond,
            configuration.andersonDivergenceToShearRatio);

        if (fault.faultRegime != FaultRegime::none) {
            ++result.activeFaultColumnCount;
            if (fault.faultRegime == FaultRegime::thrust) {
                ++result.activeThrustFaultColumnCount;
            } else if (fault.faultRegime == FaultRegime::normal) {
                ++result.activeNormalFaultColumnCount;
            } else if (fault.faultRegime == FaultRegime::strikeSlip) {
                ++result.activeStrikeSlipFaultColumnCount;
            }
        }

        result.unconstrainedViscousStressPascals[columnIndex] = unconstrainedStress;
        result.surfaceFluidMobilityFactors[columnIndex] = brittleResult->fluidMobilityFactor;
        result.surfaceCohesionPascals[columnIndex] = brittleResult->cohesionPascals;
        result.columns[columnIndex] = TectonicColumnDiagnostics{
            .faultRegime = fault.faultRegime,
            .faultDipRadians = fault.faultDipRadians,
            .faultStrikeDirectionUnit = fault.faultStrikeDirectionUnit,
            .horizontalDivergencePerSecond = divergence,
            .shearStrainRatePerSecond = shearStrainRate,
            .deviatoricStressPascals = cappedDeviatoricStress,
            .yieldStressPascals = yieldStress,
            .volcanicEruptionRateMetersPerSecond = 0.0,
            .convectiveHeatFluxWattsPerSquareMeter = columnConvectiveHeatFluxWattsPerSquareMeter[columnIndex],
        };
    }

    result.basalVelocitiesMetersPerSecond = std::move(basalVelocities);
    return result;
}

} // namespace derivean::simulation::crustalTectonics
