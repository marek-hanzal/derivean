#include "tectonic-relief/fn/BuildTectonicReliefDescriptors.hpp"

#include "tectonic-relief/constant/TectonicReliefConstants.hpp"
#include "tectonic-relief/fn/BuildEdgeTopology.hpp"
#include "tectonic-relief/fn/ConfigureVolcanicDescriptor.hpp"
#include "tectonic-relief/fn/SmoothInterpolation.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <glm/geometric.hpp>
#include <vector>

namespace derivean::engine::tectonicRelief {
namespace {

using simulation::crustalTectonics::FaultRegime;

void configureSingleEdgeDescriptor(const world::voronoiSphere::VoronoiSphereGrid& grid, std::size_t edgeIndex,
                                   const simulation::crustalTectonics::EdgeMorphologyState& edgeMemory,
                                   std::span<const double> columnElevationsMeters, double edgeSolidFactor,
                                   double safeOuterHalfWidthMeters, double planetRadiusMeters,
                                   TectonicEdgeDescriptor& descriptor, double& maximumEdgeUpliftMeters,
                                   double& maximumEdgeDepressionMeters, bool& hasAnyThrustOverhangs) noexcept {
    const double thrustOffset = edgeMemory.cumulativeThrustShorteningMeters;
    const double riftOffset = edgeMemory.cumulativeRiftExtensionMeters;
    const double strikeSlipOffset = edgeMemory.cumulativeStrikeSlipOffsetMeters;

    const auto& edge = grid.edges[edgeIndex];
    const glm::dvec3 startUnit = glm::normalize(toDoubleVector3(edge.voronoiStartDirection));
    const glm::dvec3 endUnit = glm::normalize(toDoubleVector3(edge.voronoiEndDirection));
    descriptor.midpointUnit = glm::normalize(toDoubleVector3(edge.midpointDirection));
    descriptor.tangentUnit =
        projectUnitTangentVector(endUnit - startUnit, descriptor.midpointUnit, glm::dvec3{1.0, 0.0, 0.0});

    const glm::dvec3 firstCellUnit = toDoubleVector3(grid.cellDirections[edge.firstCellIndex]);
    const glm::dvec3 secondCellUnit = toDoubleVector3(grid.cellDirections[edge.secondCellIndex]);
    const bool firstIsHigher =
        columnElevationsMeters[edge.firstCellIndex] >= columnElevationsMeters[edge.secondCellIndex];
    const glm::dvec3 towardHangingWall =
        firstIsHigher ? (firstCellUnit - secondCellUnit) : (secondCellUnit - firstCellUnit);
    glm::dvec3 rawNormal = glm::cross(descriptor.midpointUnit, descriptor.tangentUnit);
    if (glm::dot(rawNormal, towardHangingWall) < 0.0) {
        rawNormal = -rawNormal;
    }
    descriptor.normalUnit = glm::normalize(rawNormal);
    descriptor.halfLengthMeters = 0.5 * planetRadiusMeters * edge.edgeArcRadians;

    if (thrustOffset >= riftOffset && thrustOffset >= strikeSlipOffset) {
        const double effectiveThrust = std::max(0.0, thrustOffset - minimumEdgeFaultDisplacementMeters);
        descriptor.dominantRegime = FaultRegime::thrust;
        descriptor.outerHalfWidthMeters = std::min(targetThrustBeltOuterHalfWidthMeters, safeOuterHalfWidthMeters);
        descriptor.ridgeAmplitudeMeters = edgeSolidFactor * maximumThrustRidgeAmplitudeMeters *
                                          (effectiveThrust / (thrustShorteningReferenceMeters + effectiveThrust));
        descriptor.faultDipRadians = edgeMemory.dominantFaultDipRadians > 0.1 ? edgeMemory.dominantFaultDipRadians
                                                                              : defaultThrustFaultDipRadians;
        descriptor.faultDipTangent = std::tan(std::clamp(descriptor.faultDipRadians, 0.15, 1.48));
        if (descriptor.ridgeAmplitudeMeters >= minimumThrustOverhangRidgeMeters) {
            const double overhangFraction =
                std::clamp((descriptor.ridgeAmplitudeMeters - minimumThrustOverhangRidgeMeters) / 1'400.0, 0.45, 1.0);
            descriptor.thrustOverhangWidthMeters = maximumThrustOverhangWidthMeters * overhangFraction;
            hasAnyThrustOverhangs = true;
        }
        maximumEdgeUpliftMeters = std::max(maximumEdgeUpliftMeters, descriptor.ridgeAmplitudeMeters + 16.0);
        maximumEdgeDepressionMeters =
            std::max(maximumEdgeDepressionMeters, thrustForelandMoatDepthRatio * descriptor.ridgeAmplitudeMeters);
    } else if (riftOffset >= thrustOffset && riftOffset >= strikeSlipOffset) {
        const double effectiveRift = std::max(0.0, riftOffset - minimumEdgeFaultDisplacementMeters);
        descriptor.dominantRegime = FaultRegime::normal;
        descriptor.outerHalfWidthMeters = std::min(targetRiftBeltOuterHalfWidthMeters, safeOuterHalfWidthMeters);
        descriptor.ridgeAmplitudeMeters = edgeSolidFactor * maximumRiftValleyAmplitudeMeters *
                                          (effectiveRift / (riftExtensionReferenceMeters + effectiveRift));
        descriptor.faultDipRadians = edgeMemory.dominantFaultDipRadians > 0.1 ? edgeMemory.dominantFaultDipRadians
                                                                              : defaultNormalFaultDipRadians;
        descriptor.faultDipTangent = std::tan(std::clamp(descriptor.faultDipRadians, 0.15, 1.48));
        maximumEdgeUpliftMeters =
            std::max(maximumEdgeUpliftMeters, riftHorstCompensationRatio * descriptor.ridgeAmplitudeMeters);
        maximumEdgeDepressionMeters = std::max(maximumEdgeDepressionMeters, descriptor.ridgeAmplitudeMeters);
    } else {
        const double effectiveSlip = std::max(0.0, strikeSlipOffset - minimumEdgeFaultDisplacementMeters);
        descriptor.dominantRegime = FaultRegime::strikeSlip;
        descriptor.outerHalfWidthMeters = std::min(targetStrikeSlipOuterHalfWidthMeters, safeOuterHalfWidthMeters);
        descriptor.ridgeAmplitudeMeters = edgeSolidFactor * maximumStrikeSlipAmplitudeMeters *
                                          (effectiveSlip / (strikeSlipOffsetReferenceMeters + effectiveSlip));
        descriptor.faultDipRadians = defaultStrikeSlipFaultDipRadians;
        descriptor.faultDipTangent = std::tan(1.48);
        maximumEdgeUpliftMeters = std::max(maximumEdgeUpliftMeters,
                                           strikeSlipPressureRidgeCompensationRatio * descriptor.ridgeAmplitudeMeters);
        maximumEdgeDepressionMeters = std::max(maximumEdgeDepressionMeters, descriptor.ridgeAmplitudeMeters);
    }

    // Physical subduction/orogenic arc bow toward the lower foreland basin, strictly zero at both Voronoi endpoints.
    const double elevationContrast =
        std::abs(columnElevationsMeters[edge.firstCellIndex] - columnElevationsMeters[edge.secondCellIndex]);
    const double bowStrength = std::tanh(elevationContrast / 1'800.0);
    descriptor.arcBowMeters =
        -maximumArcBowFractionOfHalfWidth * descriptor.outerHalfWidthMeters * (0.35 + 0.65 * bowStrength);
    descriptor.startVertexAmplitudeMeters = descriptor.ridgeAmplitudeMeters;
    descriptor.endVertexAmplitudeMeters = descriptor.ridgeAmplitudeMeters;
}

} // namespace

std::shared_ptr<const PlanetaryTectonicRelief> buildPlanetaryTectonicRelief(
    const world::voronoiSphere::VoronoiSphereGrid& grid, double referenceRadiusMeters,
    std::span<const double> columnElevationsMeters, std::span<const double> columnIronFractions,
    std::span<const double> columnLiquidFractions,
    const simulation::crustalTectonics::PlanetaryMorphologyMemory* morphologyMemory,
    const simulation::crustalTectonics::TectonicSurfaceState* tectonicSurface) {
    const std::uint32_t columnCount = grid.totalCellCount;
    const std::size_t edgeCount = grid.edges.size();

    auto relief = std::make_shared<PlanetaryTectonicRelief>();
    relief->planetRadiusMeters = referenceRadiusMeters > 0.0 ? referenceRadiusMeters : grid.planetRadiusMeters;
    relief->sourceTectonicRevision = tectonicSurface != nullptr ? tectonicSurface->revision : 0U;
    relief->sourceMorphologyRevision = morphologyMemory != nullptr ? morphologyMemory->revision : 0U;
    if (columnCount == 0U || columnElevationsMeters.size() != columnCount || !(relief->planetRadiusMeters > 0.0)) {
        return relief;
    }

    const bool hasMorphologyColumns = morphologyMemory != nullptr && morphologyMemory->columns.size() == columnCount;
    const bool hasMorphologyEdges = morphologyMemory != nullptr && morphologyMemory->edges.size() == edgeCount;
    const bool hasTectonicColumns = tectonicSurface != nullptr && tectonicSurface->columns.size() == columnCount;
    if (!hasMorphologyColumns && !hasMorphologyEdges) {
        return relief;
    }

    relief->columns.resize(columnCount);
    relief->edges.resize(edgeCount);

    std::vector<double> solidCrustFactors(columnCount, 1.0);
    for (std::uint32_t columnIndex = 0U; columnIndex < columnCount; ++columnIndex) {
        const double liquidFraction =
            columnIndex < columnLiquidFractions.size() ? std::clamp(columnLiquidFractions[columnIndex], 0.0, 1.0) : 0.0;
        const double moltenBlend =
            evaluateSmoothstepUnit((liquidFraction - minimumMoltenAttenuationLiquidFraction) /
                                   (maximumMoltenAttenuationLiquidFraction - minimumMoltenAttenuationLiquidFraction));
        solidCrustFactors[columnIndex] = 1.0 - moltenBlend;
    }

    std::vector<std::array<std::uint32_t, 2>> edgeIncidentTriangles;
    populateTriangleEdgeTopology(grid, relief->triangleEdgeIndices, edgeIncidentTriangles);

    double maximumEdgeUpliftMeters = 0.0;
    double maximumEdgeDepressionMeters = 0.0;
    double maximumVolcanoUpliftMeters = 0.0;
    double maximumVolcanoDepressionMeters = 0.0;
    bool hasAnyActiveRelief = false;
    bool hasAnyThrustOverhangs = false;
    bool hasAnyVolcanoes = false;
    bool hasAnyHotVolcanicVents = false;

    if (hasMorphologyEdges) {
        for (std::size_t edgeIndex = 0U; edgeIndex < edgeCount; ++edgeIndex) {
            const auto& edgeMemory = morphologyMemory->edges[edgeIndex];
            const double peakOffset =
                std::max({edgeMemory.cumulativeThrustShorteningMeters, edgeMemory.cumulativeRiftExtensionMeters,
                          edgeMemory.cumulativeStrikeSlipOffsetMeters});
            if (!(peakOffset >= minimumEdgeFaultDisplacementMeters)) {
                continue;
            }
            const auto& edge = grid.edges[edgeIndex];
            const double edgeSolidFactor =
                0.5 * (solidCrustFactors[edge.firstCellIndex] + solidCrustFactors[edge.secondCellIndex]);
            if (!(edgeSolidFactor > 0.05)) {
                continue;
            }
            const double safeOuterHalfWidth = computeSafeEdgeOuterHalfWidthMeters(
                grid, static_cast<std::uint32_t>(edgeIndex), edgeIncidentTriangles[edgeIndex],
                relief->triangleEdgeIndices, relief->planetRadiusMeters);
            if (!(safeOuterHalfWidth > 100.0)) {
                continue;
            }

            TectonicEdgeDescriptor descriptor{};
            configureSingleEdgeDescriptor(grid, edgeIndex, edgeMemory, columnElevationsMeters, edgeSolidFactor,
                                          safeOuterHalfWidth, relief->planetRadiusMeters, descriptor,
                                          maximumEdgeUpliftMeters, maximumEdgeDepressionMeters, hasAnyThrustOverhangs);
            if (descriptor.ridgeAmplitudeMeters > 1.0) {
                hasAnyActiveRelief = true;
                relief->edges[edgeIndex] = descriptor;
            }
        }
        markConnectedFaultJunctions(grid, *relief);
    }

    for (std::uint32_t columnIndex = 0U; columnIndex < columnCount; ++columnIndex) {
        const glm::dvec3 normalUnit = glm::normalize(toDoubleVector3(grid.cellDirections[columnIndex]));
        TectonicColumnDescriptor descriptor{};
        descriptor.columnDirectionUnit = normalUnit;
        descriptor.volcanicVentDirectionUnit = normalUnit;

        if (hasMorphologyColumns) {
            const double liquidFraction = columnIndex < columnLiquidFractions.size()
                                              ? std::clamp(columnLiquidFractions[columnIndex], 0.0, 1.0)
                                              : 0.0;
            const double ironFraction =
                columnIndex < columnIronFractions.size() ? std::clamp(columnIronFractions[columnIndex], 0.0, 1.0) : 0.0;
            const double basaltFactor = std::clamp(ironFraction * 3.0 + 0.25, 0.0, 1.0);
            const double volcanicCrustFactor = 1.0 - evaluateSmoothstepUnit((liquidFraction - 0.35) / 0.25);
            const bool isActivelyErupting =
                hasTectonicColumns && tectonicSurface->columns[columnIndex].volcanicEruptionRateMetersPerSecond > 0.0;
            const double minimumNeighborArc = computeMinimumNeighborArcRadians(grid, columnIndex);

            double columnUpliftBound = 0.0;
            double columnDepressionBound = 0.0;
            const double columnAreaSquareMeters =
                columnIndex < grid.cellAreasSquareMeters.size() ? grid.cellAreasSquareMeters[columnIndex] : 0.0;
            configureVolcanicEdificeDescriptor(descriptor, morphologyMemory->columns[columnIndex], isActivelyErupting,
                                               minimumNeighborArc, columnAreaSquareMeters, relief->planetRadiusMeters,
                                               normalUnit, basaltFactor, volcanicCrustFactor, columnUpliftBound,
                                               columnDepressionBound, hasAnyVolcanoes, hasAnyHotVolcanicVents);
            if (columnUpliftBound > 0.0 || columnDepressionBound > 0.0) {
                hasAnyActiveRelief = true;
                maximumVolcanoUpliftMeters = std::max(maximumVolcanoUpliftMeters, columnUpliftBound);
                maximumVolcanoDepressionMeters = std::max(maximumVolcanoDepressionMeters, columnDepressionBound);
            }
        }
        relief->columns[columnIndex] = descriptor;
    }

    relief->maximumUpliftMeters = maximumEdgeUpliftMeters + maximumVolcanoUpliftMeters;
    relief->maximumDepressionMeters = maximumEdgeDepressionMeters + maximumVolcanoDepressionMeters;
    relief->hasActiveRelief = hasAnyActiveRelief;
    relief->hasThrustOverhangs = hasAnyThrustOverhangs;
    relief->hasVolcanoes = hasAnyVolcanoes;
    relief->hasHotVolcanicVents = hasAnyHotVolcanicVents;
    return relief;
}

} // namespace derivean::engine::tectonicRelief
