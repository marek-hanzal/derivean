#include "crustal-tectonics/fn/EvaluateLithosphericStress.hpp"

#include "crustal-tectonics/constant/CrustalTectonicsConstants.hpp"
#include "crustal-tectonics/fn/EvaluateLithosphericStrength.hpp"
#include "gravity/constant/NewtonianGravitationalConstant.hpp"
#include "matter/fn/ColumnGeometry.hpp"
#include "matter/fn/MaterialFields.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"

#include <algorithm>
#include <cmath>
#include <vector>

namespace derivean::simulation::crustalTectonics {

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

    // 2. Compute discrete Gauss 2D strain-rate tensor, England & McKenzie (1982) series basal-lithosphere stress,
    // dry Kohlstedt-Byerlee brittle-ductile yield strength, and post-computation Anderson fault classification.
    const double totalPlanetMass = world::componentMassKilograms(fields.components);
    constexpr double gravitationalConstant = gravity::newtonianGravitationalConstantCubicMetersPerKilogramSecondSquared;
    LithosphericStressField result{};
    result.columns.resize(columnCount);
    result.unconstrainedViscousStressPascals.assign(columnCount, 0.0);
    result.surfaceFluidMobilityFactors.assign(columnCount, 0.0);
    result.surfaceCohesionPascals.assign(columnCount, 0.0);
    result.conductiveCrustThicknessesMeters.assign(columnCount, 0.0);
    result.peakLithosphericStrengthsPascals.assign(columnCount, 0.0);
    result.surfaceSkinTemperaturesKelvin.assign(columnCount, 0.0);
    result.upperMantleViscositiesPascalSeconds.assign(columnCount, 0.0);
    result.accumulatedPlasticStrains.assign(columnCount, 0.0);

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
        const std::uint32_t mantleCell = world::columnCellIndex(columnIndex, upperMantleLayer, radialLayerCount);
        const double surfaceRadius = std::max(fields.surfaceRadiusMeters[columnIndex], 1.0);
        const double surfaceGravity = gravitationalConstant * totalPlanetMass / (surfaceRadius * surfaceRadius);

        auto strengthResult = evaluateLithosphericStrengthProfile(
            fields, states, laws, columnIndex, surfaceCell, mantleCell, surfaceGravity, secondStrainRateInvariant);
        if (!strengthResult) {
            return std::unexpected(std::move(strengthResult.error()));
        }

        // Series basal-to-lithosphere traction coupling (England & McKenzie 1982) using the convective half-wavelength
        // L_half = 0.5 * D, single-sided thermal boundary-layer shear thickness delta_BL = D * (Ra_crit / Ra)^(1/3)
        // (Turcotte & Schubert 2014 Ch. 6), and depth-integrated conductive lid viscosity so a chilled solid crust
        // carries basal traction instead of short-circuiting through hot sub-crustal bulk cell temperature.
        const double lithosphereViscosity = strengthResult->isMolten
                                                ? cellCreepingViscositiesPascalSeconds[surfaceCell]
                                                : std::max(cellCreepingViscositiesPascalSeconds[surfaceCell],
                                                           strengthResult->depthAveragedCreepViscosityPascalSeconds);
        const double mantleViscosity = cellCreepingViscositiesPascalSeconds[mantleCell];
        const double mantleDepthMeters = std::max(surfaceRadius - fields.coreInnerRadiusMeters, 1.0);
        const double convectiveHalfWavelengthMeters = 0.5 * mantleDepthMeters;
        const double lithosphereThicknessMeters =
            std::max(fields.outerRadiusMeters[surfaceCell] - fields.innerRadiusMeters[surfaceCell], 1.0);
        const double mantleLayerThicknessMeters =
            std::max(fields.outerRadiusMeters[mantleCell] - fields.innerRadiusMeters[mantleCell], 1.0);
        constexpr double freeSlipCriticalRayleighNumber = 657.5113644795163; // 27 * pi^4 / 4 (Rayleigh 1916)
        const double asthenosphereRayleigh =
            (states[mantleCell].densityKilogramsPerCubicMeter * surfaceGravity * 3.0e-5 * 1000.0 * mantleDepthMeters *
             mantleDepthMeters * mantleDepthMeters) /
            std::max(1.0e-6 * mantleViscosity, 1.0);
        const double basalShearThicknessMeters =
            asthenosphereRayleigh > freeSlipCriticalRayleighNumber
                ? std::clamp(mantleDepthMeters * std::cbrt(freeSlipCriticalRayleighNumber / asthenosphereRayleigh),
                             1.0e3, mantleLayerThicknessMeters)
                : mantleLayerThicknessMeters;
        const double basalTransferViscosity =
            mantleViscosity * ((convectiveHalfWavelengthMeters * convectiveHalfWavelengthMeters) /
                               (lithosphereThicknessMeters * basalShearThicknessMeters));
        const double effectiveTransferViscosity =
            (lithosphereViscosity > 0.0 && basalTransferViscosity > 0.0)
                ? ((lithosphereViscosity * basalTransferViscosity) / (lithosphereViscosity + basalTransferViscosity))
                : 0.0;
        const double unconstrainedStress = 2.0 * effectiveTransferViscosity * secondStrainRateInvariant;

        // Accumulated brittle plastic strain weakens mature fault sutures up to ~40% (Lavier et al. 2000; Tackley
        // 2000).
        const double accumulatedStrain =
            (priorMorphologyMemory != nullptr && columnIndex < priorMorphologyMemory->columns.size() &&
             !strengthResult->isMolten)
                ? std::max(0.0, priorMorphologyMemory->columns[columnIndex].accumulatedPlasticStrain)
                : 0.0;
        const double weakeningFraction = defaultMaximumPlasticWeakeningFraction *
                                         (1.0 - std::exp(-accumulatedStrain / defaultPlasticStrainWeakeningReference));
        const double yieldStress = strengthResult->intactYieldStressPascals * (1.0 - weakeningFraction);
        const double peakStrength = strengthResult->peakLithosphericStrengthPascals * (1.0 - weakeningFraction);

        const AndersonFaultClassification fault = classifyAndersonFault(
            divergence, shearStrainRate, principalExtensionAngle, east, north, strengthResult->frictionCoefficient,
            unconstrainedStress, yieldStress, strengthResult->isMolten,
            configuration.minimumTectonicStrainRatePerSecond, configuration.andersonDivergenceToShearRatio);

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
        result.surfaceFluidMobilityFactors[columnIndex] = strengthResult->fluidMobilityFactor;
        result.surfaceCohesionPascals[columnIndex] = strengthResult->cohesionPascals;
        result.conductiveCrustThicknessesMeters[columnIndex] = strengthResult->conductiveCrustThicknessMeters;
        result.peakLithosphericStrengthsPascals[columnIndex] = peakStrength;
        result.surfaceSkinTemperaturesKelvin[columnIndex] = strengthResult->estimatedSurfaceSkinTemperatureKelvin;
        result.upperMantleViscositiesPascalSeconds[columnIndex] = mantleViscosity;
        result.accumulatedPlasticStrains[columnIndex] = accumulatedStrain;
        result.columns[columnIndex] = TectonicColumnDiagnostics{
            .faultRegime = fault.faultRegime,
            .faultDipRadians = fault.faultDipRadians,
            .faultStrikeDirectionUnit = fault.faultStrikeDirectionUnit,
            .horizontalDivergencePerSecond = divergence,
            .shearStrainRatePerSecond = shearStrainRate,
            .deviatoricStressPascals = unconstrainedStress,
            .yieldStressPascals = yieldStress,
            .brittleDuctileTransitionDepthMeters = strengthResult->brittleDuctileTransitionDepthMeters,
            .volcanicEruptionRateMetersPerSecond = 0.0,
            .convectiveHeatFluxWattsPerSquareMeter = columnConvectiveHeatFluxWattsPerSquareMeter[columnIndex],
        };
    }

    result.basalVelocitiesMetersPerSecond = std::move(basalVelocities);
    return result;
}

} // namespace derivean::simulation::crustalTectonics
