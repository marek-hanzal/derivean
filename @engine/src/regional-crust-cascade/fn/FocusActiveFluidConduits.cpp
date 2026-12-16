// Cohesive single-owner continuous Stefan-Boltzmann thermal conduit pass (~507 lines): builds the global-lattice
// world-fixed curved terrain/fracture affinity window with smooth C^1 magma-ocean bypass and local sample filtering,
// solves exact chilled-margin plateau power conservation, and refines molten channels into local Stage A/B valleys and
// fractures with zero elevation or fluid modification.
#include "regional-crust-cascade/fn/FocusActiveFluidConduits.hpp"

#include "crustal-surface/fn/CrustalStratigraphyHelpers.hpp"
#include "regional-crust-cascade/constant/RegionalCrustCascadeConstants.hpp"
#include "regional-crust-cascade/fn/EvaluateFieldConduitAffinity.hpp"
#include "regional-crust-cascade/fn/EvaluateSmoothVoronoiScalarField.hpp"
#include "regional-crust-cascade/fn/FocusLocalThermalMicroChannels.hpp"
#include "regional-crust-cascade/fn/ReadSurfaceCapMeltingWindow.hpp"
#include "regional-crust-cascade/fn/RegionalCubeSphereAddressing.hpp"
#include "regional-crust-cascade/fn/RegionalVoronoiNeighborhoodHelpers.hpp"
#include "regional-crust-cascade/fn/SolveThermalConduitPlateau.hpp"
#include "thermodynamics/fn/ComponentLaws.hpp"
#include "vector/fn/GeographicTangents.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <numbers>
#include <span>
#include <vector>

namespace derivean::engine::regionalCrustCascade {
namespace {

constexpr double stefanBoltzmannConstant = 5.670374419e-8;
constexpr std::uint32_t sideCells = regionalTileTotalSideCells;
constexpr std::size_t totalCells = regionalTileTotalCellCount;
constexpr double magmaOceanFocusFadeStartFraction = 0.65;
constexpr double magmaOceanFocusFadeEndFraction = 0.85;
constexpr std::int64_t maximumWindowSampleSpan = 40;

struct PreparedThermalConduit {
    double ambientFourthPower = 0.0;
    double emissivity = 0.9;
    double thermalPowerWatts = 0.0;
    double focusFadeWeight = 1.0;
    double effectiveTargetAreaSquareMeters = 0.0;
    double windowRadiusMeters = 0.0;
    double windowRadiusSquared = 0.0;
    core::Vector3Double conduitCenter{1.0, 0.0, 0.0};
    std::int64_t minimumGlobalColumn = 0;
    std::int64_t maximumGlobalColumn = 0;
    std::int64_t minimumGlobalRow = 0;
    std::int64_t maximumGlobalRow = 0;
};

[[nodiscard]] double computeFourthPower(double value) noexcept {
    const double squared = value * value;
    return squared * squared;
}

} // namespace

void applyActiveFluidConduitLocalization(const RegionalCrustSourceView& sourceView,
                                         std::span<const core::Vector3Double> cellUnitDirections,
                                         std::span<const std::uint32_t> touchedVoronoiCells,
                                         std::span<const float> cellSpacingMetersU,
                                         std::span<const float> cellSpacingMetersV,
                                         std::span<const float> principalAxisU, std::span<const float> principalAxisV,
                                         RegionalCrustTile& tileInOut, const RegionalCrustTile* parentStageATile) {
    static_cast<void>(principalAxisU);
    static_cast<void>(principalAxisV);

    const auto* crustal = sourceView.crustalSurface;
    const auto* surfaceGrid = sourceView.surfaceGrid;
    if (crustal == nullptr || surfaceGrid == nullptr || touchedVoronoiCells.empty() ||
        cellUnitDirections.size() != totalCells ||
        crustal->surfaceFluidHeatFluxWattsPerSquareMeter.size() != surfaceGrid->totalCellCount ||
        crustal->surfaceSkinTemperatureKelvin.size() != surfaceGrid->totalCellCount) {
        return;
    }

    const auto candidateCells = collectExpandedVoronoiNeighborhood(*surfaceGrid, touchedVoronoiCells);
    std::vector<std::uint32_t> activeConduitCells;
    activeConduitCells.reserve(candidateCells.size());
    for (const std::uint32_t voronoiCell : candidateCells) {
        if (voronoiCell < crustal->surfaceFluidHeatFluxWattsPerSquareMeter.size()) {
            const float heatFlux = crustal->surfaceFluidHeatFluxWattsPerSquareMeter[voronoiCell];
            if (std::isfinite(heatFlux) && heatFlux > 0.0f) {
                activeConduitCells.push_back(voronoiCell);
            }
        }
    }
    if (activeConduitCells.empty()) {
        return;
    }

    const simulation::crustalSurface::SpeciesPropertyLookup ownedSpeciesLookup =
        sourceView.speciesLookup != nullptr ? *sourceView.speciesLookup
                                            : simulation::crustalSurface::buildSpeciesPropertyLookup(
                                                  simulation::thermodynamics::defaultComponentLaws());
    const double radiusMeters = std::max(sourceView.planetRadiusMeters, 1'000.0);
    const double radiusSquared = radiusMeters * radiusMeters;
    const std::uint32_t capLayer = simulation::crustalSurface::surfaceCapLayerIndex;
    const double totalCoreSide =
        static_cast<double>(tileInOut.faceGridResolution) * static_cast<double>(regionalTileCoreSideCells);
    const double cellStep = 2.0 / totalCoreSide;
    const double inverseCellStep = 1.0 / cellStep;
    const std::int64_t tileGlobalOriginColumn =
        static_cast<std::int64_t>(tileInOut.key.tileX) * static_cast<std::int64_t>(regionalTileCoreSideCells) -
        static_cast<std::int64_t>(regionalTileHaloCells);
    const std::int64_t tileGlobalOriginRow =
        static_cast<std::int64_t>(tileInOut.key.tileY) * static_cast<std::int64_t>(regionalTileCoreSideCells) -
        static_cast<std::int64_t>(regionalTileHaloCells);
    const std::int64_t tileGlobalEndColumn = tileGlobalOriginColumn + static_cast<std::int64_t>(sideCells) - 1;
    const std::int64_t tileGlobalEndRow = tileGlobalOriginRow + static_cast<std::int64_t>(sideCells) - 1;

    std::vector<PreparedThermalConduit> preparedConduits;
    preparedConduits.reserve(activeConduitCells.size());
    for (const std::uint32_t voronoiCell : activeConduitCells) {
        const double cellHeatFlux = static_cast<double>(crustal->surfaceFluidHeatFluxWattsPerSquareMeter[voronoiCell]);
        const double ambientSkinKelvin =
            std::max(static_cast<double>(crustal->surfaceSkinTemperatureKelvin[voronoiCell]), 50.0);
        const double ambientFourthPower = computeFourthPower(ambientSkinKelvin);
        const auto thermalProperties = simulation::crustalSurface::computeLayerThermalProperties(
            *crustal, ownedSpeciesLookup, capLayer, voronoiCell);
        const double emissivity = std::clamp(thermalProperties.thermalEmissivity, 0.2, 1.0);
        const auto meltingWindow = readSurfaceCapMeltingWindowKelvin(crustal, ownedSpeciesLookup, voronoiCell);
        const double meltTemperatureKelvin =
            meltingWindow.solidusKelvin + 0.85 * (meltingWindow.liquidusKelvin - meltingWindow.solidusKelvin);
        if (!(meltTemperatureKelvin > ambientSkinKelvin + 1.0)) {
            continue;
        }

        const double cellAreaSquareMeters = radiusSquared * surfaceGrid->cellSolidAnglesSteradians[voronoiCell];
        const double thermalPowerWatts = cellHeatFlux * cellAreaSquareMeters;
        if (!(thermalPowerWatts > 0.0) || !(cellAreaSquareMeters > 0.0)) {
            continue;
        }
        const double meltRadiantFlux = emissivity * stefanBoltzmannConstant *
                                       std::max(computeFourthPower(meltTemperatureKelvin) - ambientFourthPower, 1.0);
        const double idealAreaSquareMeters = std::clamp(thermalPowerWatts / meltRadiantFlux, 0.0, cellAreaSquareMeters);
        const double idealAreaFraction = std::clamp(idealAreaSquareMeters / cellAreaSquareMeters, 0.0, 1.0);
        // Smooth C^1 magma-ocean bypass: uniformly molten Voronoi cells (>= 85% molten area) need zero narrow fissure
        // focusing, ramping smoothly to 0 across [0.65, 0.85] with zero step discontinuity.
        if (idealAreaFraction >= magmaOceanFocusFadeEndFraction) {
            continue;
        }
        double focusFadeWeight = 1.0;
        if (idealAreaFraction > magmaOceanFocusFadeStartFraction) {
            const double fadeParameter = (magmaOceanFocusFadeEndFraction - idealAreaFraction) /
                                         (magmaOceanFocusFadeEndFraction - magmaOceanFocusFadeStartFraction);
            focusFadeWeight = fadeParameter * fadeParameter * (3.0 - 2.0 * fadeParameter);
        }

        const core::Vector3Double conduitCenter =
            computePermeabilityWeightedConduitDirection(*surfaceGrid, crustal, voronoiCell);
        double conduitU = 0.0;
        double conduitV = 0.0;
        if (!projectUnitDirectionToFaceExtended(tileInOut.key.faceIndex, conduitCenter, conduitU, conduitV)) {
            continue;
        }

        const auto centerGeometry =
            computeCubeSphereCellGeometry(tileInOut.key.faceIndex, conduitU, conduitV, cellStep, radiusMeters);
        const double referenceSpacingMeters = 0.5 * (centerGeometry.spacingMetersU + centerGeometry.spacingMetersV);
        const double effectiveTargetAreaSquareMeters =
            std::hypot(idealAreaSquareMeters, 2.5 * referenceSpacingMeters * referenceSpacingMeters);
        const double windowRadiusMeters =
            std::max(2.6 * std::sqrt(effectiveTargetAreaSquareMeters / std::numbers::pi), 3.8 * referenceSpacingMeters);
        const double globalCenterColumn = 0.5 * (conduitU + 1.0) * totalCoreSide - 0.5;
        const double globalCenterRow = 0.5 * (conduitV + 1.0) * totalCoreSide - 0.5;
        const double cellRadius = ((2.45 * windowRadiusMeters) / radiusMeters) * inverseCellStep + 2.0;
        const std::int64_t minimumGlobalColumn = static_cast<std::int64_t>(std::floor(globalCenterColumn - cellRadius));
        const std::int64_t maximumGlobalColumn = static_cast<std::int64_t>(std::ceil(globalCenterColumn + cellRadius));
        const std::int64_t minimumGlobalRow = static_cast<std::int64_t>(std::floor(globalCenterRow - cellRadius));
        const std::int64_t maximumGlobalRow = static_cast<std::int64_t>(std::ceil(globalCenterRow + cellRadius));
        if (maximumGlobalColumn < tileGlobalOriginColumn || minimumGlobalColumn > tileGlobalEndColumn ||
            maximumGlobalRow < tileGlobalOriginRow || minimumGlobalRow > tileGlobalEndRow) {
            continue;
        }

        preparedConduits.push_back(PreparedThermalConduit{
            .ambientFourthPower = ambientFourthPower,
            .emissivity = emissivity,
            .thermalPowerWatts = thermalPowerWatts,
            .focusFadeWeight = focusFadeWeight,
            .effectiveTargetAreaSquareMeters = effectiveTargetAreaSquareMeters,
            .windowRadiusMeters = windowRadiusMeters,
            .windowRadiusSquared = windowRadiusMeters * windowRadiusMeters,
            .conduitCenter = conduitCenter,
            .minimumGlobalColumn = minimumGlobalColumn,
            .maximumGlobalColumn = maximumGlobalColumn,
            .minimumGlobalRow = minimumGlobalRow,
            .maximumGlobalRow = maximumGlobalRow,
        });
    }
    if (preparedConduits.empty()) {
        return;
    }

    const auto sampleBuild = buildVoronoiBrittleFieldSamples(sourceView, ownedSpeciesLookup, activeConduitCells);
    const double cellSpacingMeters =
        sourceView.characteristicCellSpacingMeters > 1'000.0
            ? sourceView.characteristicCellSpacingMeters
            : radiusMeters *
                  std::sqrt((4.0 * std::numbers::pi) / static_cast<double>(std::max(surfaceGrid->totalCellCount, 1U)));
    const double blendRadiusMeters = 1.42 * cellSpacingMeters;
    const double inverseBlendRadiusSquared = 1.0 / (blendRadiusMeters * blendRadiusMeters);
    const double blendRatio = std::min(blendRadiusMeters / radiusMeters, 1.4);
    const double minimumDotProduct = 1.0 - 0.52 * blendRatio * blendRatio;
    const double macroConduitWidthMeters = std::clamp(0.03 * cellSpacingMeters, 600.0, 2'400.0);

    const auto evaluateGeologyAffinity = [&](std::span<const VoronoiBrittleFieldSample> localSamples,
                                             const core::Vector3Double& pointDirection, double coordinateU,
                                             double coordinateV) noexcept -> double {
        double geologyAffinity = 0.0;
        if (!localSamples.empty()) {
            core::Vector3Double localEast{};
            core::Vector3Double localNorth{};
            core::computeGeographicEastNorthTangents(pointDirection, localEast, localNorth);
            const auto evaluation =
                evaluateSmoothVoronoiBrittleFields(localSamples, pointDirection, localEast, localNorth, radiusMeters,
                                                   inverseBlendRadiusSquared, minimumDotProduct);
            if (evaluation.valid) {
                const double fieldAffinity = evaluateContinuousFieldConduitAffinity(
                    evaluation, cellSpacingMeters, radiusMeters, macroConduitWidthMeters);
                geologyAffinity = 1.0 - (1.0 - fieldAffinity) * (1.0 - 0.45 * evaluation.plasticDamage);
            }
        }
        if (parentStageATile != nullptr) {
            const double parentAffinity =
                sampleParentStageAValleyAndDamageAffinity(parentStageATile, coordinateU, coordinateV);
            geologyAffinity = 1.0 - (1.0 - geologyAffinity) * (1.0 - parentAffinity);
        }
        return geologyAffinity;
    };

    const auto evaluatePointAffinity = [&](std::span<const VoronoiBrittleFieldSample> localSamples,
                                           const core::Vector3Double& pointDirection,
                                           const core::Vector3Double& conduitCenter, double windowRadiusSquared,
                                           double coordinateU, double coordinateV) noexcept -> double {
        const core::Vector3Double chordMeters =
            core::scaleVector(core::subtractVectors(pointDirection, conduitCenter), radiusMeters);
        const double distanceSquared = core::computeDotProduct(chordMeters, chordMeters);
        if (!(distanceSquared < windowRadiusSquared)) {
            return 0.0;
        }
        const double radialEnvelope = 1.0 - (distanceSquared / windowRadiusSquared);
        const double geologyAffinity = evaluateGeologyAffinity(localSamples, pointDirection, coordinateU, coordinateV);
        return (radialEnvelope * radialEnvelope) * (0.18 + 0.82 * geologyAffinity);
    };

    std::vector<double> fourthPowerExcessKelvin(totalCells, 0.0);
    std::vector<double> weightedAmbientFourthKelvin(totalCells, 0.0);
    std::vector<double> coarseGeologyAffinity;
    std::uint32_t coarseLatticeSideCount = 0U;
    std::array<std::uint32_t, sideCells> coarseBracketIndex{};
    std::array<double, sideCells> coarseBracketFraction{};
    std::vector<VoronoiBrittleFieldSample> localConduitSamples;
    std::vector<ThermalConduitGridSample> windowSamples;
    std::vector<double> axisTangentU;
    std::vector<double> axisDerivativeU;
    std::vector<double> axisCoordinateU;
    bool anyActiveCellApplied = false;

    const auto ensureCoarseGeologyAffinityLattice = [&]() {
        if (!coarseGeologyAffinity.empty()) {
            return;
        }
        // World-grid-aligned stride (4 on Stage A = 1 km, 8 on Stage B = 128 m): halo=24 and core=256 are multiples
        // of both 4 and 8 so adjacent tiles evaluate identical lattice nodes across >= 16 halo cells (>> 2-cell focus).
        const std::uint32_t latticeStride = (parentStageATile != nullptr) ? 8U : 4U;
        std::vector<std::uint32_t> latticeIndices;
        latticeIndices.reserve(sideCells / latticeStride + 2U);
        for (std::uint32_t index = 0U; index < sideCells; index += latticeStride) {
            latticeIndices.push_back(index);
        }
        if (latticeIndices.back() != sideCells - 1U) {
            latticeIndices.push_back(sideCells - 1U);
        }
        coarseLatticeSideCount = static_cast<std::uint32_t>(latticeIndices.size());

        constexpr std::uint32_t centerAxis = sideCells / 2U;
        const core::Vector3Double tileCenterDirection =
            cellUnitDirections[static_cast<std::size_t>(centerAxis) * sideCells + centerAxis];
        const std::array<std::size_t, 4U> cornerIndices{
            0U,
            static_cast<std::size_t>(sideCells - 1U),
            static_cast<std::size_t>(sideCells - 1U) * sideCells,
            totalCells - 1U,
        };
        double maximumCornerChordSquared = 0.0;
        for (const std::size_t cornerIndex : cornerIndices) {
            const core::Vector3Double cornerChord = core::scaleVector(
                core::subtractVectors(cellUnitDirections[cornerIndex], tileCenterDirection), radiusMeters);
            maximumCornerChordSquared =
                std::max(maximumCornerChordSquared, core::computeDotProduct(cornerChord, cornerChord));
        }
        const double tileSupportRadiusMeters = 1.02 * std::sqrt(maximumCornerChordSquared) + 1.05 * blendRadiusMeters;
        const double tileSupportRatio = std::min(tileSupportRadiusMeters / radiusMeters, 2.0);
        const double minimumTileSampleDotProduct = 1.0 - 0.5 * tileSupportRatio * tileSupportRatio;
        std::vector<VoronoiBrittleFieldSample> tileSamples;
        tileSamples.reserve(sampleBuild.samples.size());
        for (const auto& sample : sampleBuild.samples) {
            if (core::computeDotProduct(sample.unitDirection, tileCenterDirection) >= minimumTileSampleDotProduct) {
                tileSamples.push_back(sample);
            }
        }

        coarseGeologyAffinity.assign(static_cast<std::size_t>(coarseLatticeSideCount) * coarseLatticeSideCount, 0.0);
        for (std::uint32_t latticeRow = 0U; latticeRow < coarseLatticeSideCount; ++latticeRow) {
            const std::uint32_t localRow = latticeIndices[latticeRow];
            const std::size_t tileRowOffset = static_cast<std::size_t>(localRow) * sideCells;
            const std::size_t coarseRowOffset = static_cast<std::size_t>(latticeRow) * coarseLatticeSideCount;
            const double coordinateV =
                -1.0 + 2.0 * (static_cast<double>(tileGlobalOriginRow + localRow) + 0.5) / totalCoreSide;
            for (std::uint32_t latticeColumn = 0U; latticeColumn < coarseLatticeSideCount; ++latticeColumn) {
                const std::uint32_t localColumn = latticeIndices[latticeColumn];
                const double coordinateU =
                    -1.0 + 2.0 * (static_cast<double>(tileGlobalOriginColumn + localColumn) + 0.5) / totalCoreSide;
                coarseGeologyAffinity[coarseRowOffset + latticeColumn] = evaluateGeologyAffinity(
                    tileSamples, cellUnitDirections[tileRowOffset + localColumn], coordinateU, coordinateV);
            }
        }

        std::uint32_t currentBracket = 0U;
        for (std::uint32_t index = 0U; index < sideCells; ++index) {
            while (currentBracket + 2U < coarseLatticeSideCount && index >= latticeIndices[currentBracket + 1U]) {
                ++currentBracket;
            }
            coarseBracketIndex[index] = currentBracket;
            const double span =
                static_cast<double>(latticeIndices[currentBracket + 1U] - latticeIndices[currentBracket]);
            coarseBracketFraction[index] =
                span > 0.0 ? std::clamp(static_cast<double>(index - latticeIndices[currentBracket]) / span, 0.0, 1.0)
                           : 0.0;
        }
    };

    for (const auto& conduit : preparedConduits) {
        const double conduitSampleRadiusMeters = blendRadiusMeters + 2.5 * conduit.windowRadiusMeters;
        const double conduitSampleRatio = std::min(conduitSampleRadiusMeters / radiusMeters, 2.0);
        const double minimumConduitSampleDotProduct = 1.0 - 0.5 * conduitSampleRatio * conduitSampleRatio;
        localConduitSamples.clear();
        for (const auto& sample : sampleBuild.samples) {
            if (core::computeDotProduct(sample.unitDirection, conduit.conduitCenter) >=
                minimumConduitSampleDotProduct) {
                localConduitSamples.push_back(sample);
            }
        }

        const std::int64_t maximumSpan = std::max(conduit.maximumGlobalColumn - conduit.minimumGlobalColumn + 1,
                                                  conduit.maximumGlobalRow - conduit.minimumGlobalRow + 1);
        std::int64_t globalStride = 1;
        while ((maximumSpan / globalStride) > maximumWindowSampleSpan) {
            globalStride *= 2;
        }
        const std::int64_t alignedMinimumColumn =
            alignCoordinateDownToStride(conduit.minimumGlobalColumn, globalStride);
        const std::int64_t alignedMinimumRow = alignCoordinateDownToStride(conduit.minimumGlobalRow, globalStride);
        const std::size_t sampleColumnCount =
            static_cast<std::size_t>((conduit.maximumGlobalColumn - alignedMinimumColumn) / globalStride + 1);
        axisTangentU.resize(sampleColumnCount);
        axisDerivativeU.resize(sampleColumnCount);
        axisCoordinateU.resize(sampleColumnCount);
        constexpr double quarterPi = 0.25 * std::numbers::pi;
        for (std::size_t columnSlot = 0U; columnSlot < sampleColumnCount; ++columnSlot) {
            const std::int64_t globalColumn =
                alignedMinimumColumn + static_cast<std::int64_t>(columnSlot) * globalStride;
            const double coordinateU = -1.0 + 2.0 * (static_cast<double>(globalColumn) + 0.5) / totalCoreSide;
            const double tangentValue = std::tan(quarterPi * coordinateU);
            axisCoordinateU[columnSlot] = coordinateU;
            axisTangentU[columnSlot] = tangentValue;
            axisDerivativeU[columnSlot] = quarterPi * (1.0 + tangentValue * tangentValue);
        }

        windowSamples.clear();
        const double strideAreaFactor = static_cast<double>(globalStride * globalStride);
        double maximumAffinityScore = 0.0;
        for (std::int64_t globalRow = alignedMinimumRow; globalRow <= conduit.maximumGlobalRow;
             globalRow += globalStride) {
            const double coordinateV = -1.0 + 2.0 * (static_cast<double>(globalRow) + 0.5) / totalCoreSide;
            const double tangentV = std::tan(quarterPi * coordinateV);
            const double derivativeV = quarterPi * (1.0 + tangentV * tangentV);
            const std::int64_t localRow = globalRow - tileGlobalOriginRow;
            const bool rowInsideTile = localRow >= 0 && localRow < static_cast<std::int64_t>(sideCells);
            for (std::size_t columnSlot = 0U; columnSlot < sampleColumnCount; ++columnSlot) {
                const std::int64_t globalColumn =
                    alignedMinimumColumn + static_cast<std::int64_t>(columnSlot) * globalStride;
                const std::int64_t localColumn = globalColumn - tileGlobalOriginColumn;
                const bool insideTile =
                    rowInsideTile && localColumn >= 0 && localColumn < static_cast<std::int64_t>(sideCells);
                core::Vector3Double pointDirection{};
                double cellArea = 0.0;
                if (insideTile) {
                    const std::size_t cellIndex =
                        static_cast<std::size_t>(localRow) * sideCells + static_cast<std::size_t>(localColumn);
                    pointDirection = cellUnitDirections[cellIndex];
                    cellArea = static_cast<double>(cellSpacingMetersU[cellIndex]) *
                               static_cast<double>(cellSpacingMetersV[cellIndex]);
                } else {
                    const auto geometry = computeCubeSphereCellGeometryFromTangents(
                        tileInOut.key.faceIndex, axisTangentU[columnSlot], axisDerivativeU[columnSlot], tangentV,
                        derivativeV, cellStep, radiusMeters);
                    pointDirection = geometry.unitDirection;
                    cellArea = geometry.spacingMetersU * geometry.spacingMetersV;
                }
                const double affinityScore =
                    evaluatePointAffinity(localConduitSamples, pointDirection, conduit.conduitCenter,
                                          conduit.windowRadiusSquared, axisCoordinateU[columnSlot], coordinateV);
                if (affinityScore > 0.0) {
                    maximumAffinityScore = std::max(maximumAffinityScore, affinityScore);
                    windowSamples.push_back(ThermalConduitGridSample{
                        .localColumn = insideTile ? localColumn : -1,
                        .localRow = insideTile ? localRow : -1,
                        .cellAreaSquareMeters = cellArea * strideAreaFactor,
                        .affinityScore = affinityScore,
                    });
                }
            }
        }

        const auto plateau = solveChilledMarginPlateauThreshold(windowSamples, maximumAffinityScore,
                                                                conduit.effectiveTargetAreaSquareMeters);
        if (!plateau.valid) {
            continue;
        }
        const double amplitudeFourthPower =
            (conduit.focusFadeWeight * conduit.thermalPowerWatts) /
            (conduit.emissivity * stefanBoltzmannConstant * plateau.discreteWeightedAreaSquareMeters);
        const auto splatTileCell = [&](std::size_t cellIndex, double score) noexcept {
            const double weight = evaluateChilledMarginPlateauWeight(score, plateau.threshold, maximumAffinityScore);
            if (weight > 0.0) {
                const double cellExcessFourth = amplitudeFourthPower * weight;
                fourthPowerExcessKelvin[cellIndex] += cellExcessFourth;
                weightedAmbientFourthKelvin[cellIndex] += cellExcessFourth * conduit.ambientFourthPower;
                anyActiveCellApplied = true;
            }
        };

        if (globalStride == 1) {
            for (const auto& sample : windowSamples) {
                if (sample.localColumn >= 0 && sample.localRow >= 0) {
                    splatTileCell(static_cast<std::size_t>(sample.localRow) * sideCells +
                                      static_cast<std::size_t>(sample.localColumn),
                                  sample.affinityScore);
                }
            }
        } else {
            ensureCoarseGeologyAffinityLattice();
            const std::uint32_t beginRow =
                static_cast<std::uint32_t>(std::max<std::int64_t>(0, conduit.minimumGlobalRow - tileGlobalOriginRow));
            const std::uint32_t endRow = static_cast<std::uint32_t>(std::min<std::int64_t>(
                static_cast<std::int64_t>(sideCells) - 1, conduit.maximumGlobalRow - tileGlobalOriginRow));
            const std::uint32_t beginColumn = static_cast<std::uint32_t>(
                std::max<std::int64_t>(0, conduit.minimumGlobalColumn - tileGlobalOriginColumn));
            const std::uint32_t endColumn = static_cast<std::uint32_t>(std::min<std::int64_t>(
                static_cast<std::int64_t>(sideCells) - 1, conduit.maximumGlobalColumn - tileGlobalOriginColumn));
            for (std::uint32_t localRow = beginRow; localRow <= endRow; ++localRow) {
                const std::size_t rowOffset = static_cast<std::size_t>(localRow) * sideCells;
                const std::size_t coarseRow0 =
                    static_cast<std::size_t>(coarseBracketIndex[localRow]) * coarseLatticeSideCount;
                const std::size_t coarseRow1 = coarseRow0 + coarseLatticeSideCount;
                const double weightRow1 = coarseBracketFraction[localRow];
                const double weightRow0 = 1.0 - weightRow1;
                for (std::uint32_t localColumn = beginColumn; localColumn <= endColumn; ++localColumn) {
                    const std::size_t cellIndex = rowOffset + localColumn;
                    const core::Vector3Double pointDirection = cellUnitDirections[cellIndex];
                    const core::Vector3Double chordMeters =
                        core::scaleVector(core::subtractVectors(pointDirection, conduit.conduitCenter), radiusMeters);
                    const double distanceSquared = core::computeDotProduct(chordMeters, chordMeters);
                    if (!(distanceSquared < conduit.windowRadiusSquared)) {
                        continue;
                    }
                    const std::uint32_t columnBracket = coarseBracketIndex[localColumn];
                    const double weightColumn1 = coarseBracketFraction[localColumn];
                    const double weightColumn0 = 1.0 - weightColumn1;
                    const double geologyAffinity =
                        weightRow0 * (weightColumn0 * coarseGeologyAffinity[coarseRow0 + columnBracket] +
                                      weightColumn1 * coarseGeologyAffinity[coarseRow0 + columnBracket + 1U]) +
                        weightRow1 * (weightColumn0 * coarseGeologyAffinity[coarseRow1 + columnBracket] +
                                      weightColumn1 * coarseGeologyAffinity[coarseRow1 + columnBracket + 1U]);
                    const double radialEnvelope = 1.0 - (distanceSquared / conduit.windowRadiusSquared);
                    const double affinityScore = (radialEnvelope * radialEnvelope) * (0.18 + 0.82 * geologyAffinity);
                    splatTileCell(cellIndex, affinityScore);
                }
            }
        }
    }

    if (!anyActiveCellApplied) {
        return;
    }
    focusThermalPowerIntoLocalValleysAndFractures(cellSpacingMetersU, cellSpacingMetersV, tileInOut,
                                                  fourthPowerExcessKelvin, weightedAmbientFourthKelvin);

    tileInOut.radiantTemperatureOverrideKelvin.assign(totalCells, 0.0f);
    tileInOut.hasActiveFluidConduit = true;
    for (std::size_t cellIndex = 0U; cellIndex < totalCells; ++cellIndex) {
        const double excessFourth = fourthPowerExcessKelvin[cellIndex];
        if (excessFourth > 1.0e-3) {
            const double ambientFourth = weightedAmbientFourthKelvin[cellIndex] / excessFourth;
            tileInOut.radiantTemperatureOverrideKelvin[cellIndex] =
                static_cast<float>(std::pow(ambientFourth + excessFourth, 0.25));
        }
    }
}

} // namespace derivean::engine::regionalCrustCascade
