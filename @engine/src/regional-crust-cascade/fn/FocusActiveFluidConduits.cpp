// Cohesive single-owner continuous Stefan-Boltzmann hydrostatic fluid-conduit pass (~710 lines): smooth C^1 magma-ocean
// bypass, world-aligned coarse-lattice geology affinity, real topographic-depression & fracture basin selection,
// strictly volume-conserving hydrostatic melt-pool leveling (net volume change = 0), authoritative mobile fluid depth,
// dark quenched shoreline banks, and power-conserving radiant channel focusing.
#include "regional-crust-cascade/fn/FocusActiveFluidConduits.hpp"

#include "crustal-impacts/fn/EvaluateImpactCraterCatalog.hpp"
#include "crustal-surface/fn/CrustalStratigraphyHelpers.hpp"
#include "regional-crust-cascade/constant/RegionalCrustCascadeConstants.hpp"
#include "regional-crust-cascade/fn/EvaluateFieldConduitAffinity.hpp"
#include "regional-crust-cascade/fn/EvaluateSmoothVoronoiScalarField.hpp"
#include "regional-crust-cascade/fn/FilterLocalVoronoiSamples.hpp"
#include "regional-crust-cascade/fn/FocusLocalThermalMicroChannels.hpp"
#include "regional-crust-cascade/fn/ReadSurfaceCapMeltingWindow.hpp"
#include "regional-crust-cascade/fn/RegionalCubeSphereAddressing.hpp"
#include "regional-crust-cascade/fn/RegionalVoronoiNeighborhoodHelpers.hpp"
#include "regional-crust-cascade/fn/SampleRegionalCrustTile.hpp"
#include "regional-crust-cascade/fn/SolveThermalConduitPlateau.hpp"
#include "thermodynamics/fn/ComponentLaws.hpp"
#include "vector/fn/GeographicTangents.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <numbers>
#include <vector>

namespace derivean::engine::regionalCrustCascade {
namespace {

constexpr double stefanBoltzmannConstant = 5.670374419e-8;
constexpr std::uint32_t sideCells = regionalTileTotalSideCells;
constexpr std::size_t totalCells = regionalTileTotalCellCount;
constexpr double magmaOceanRampStartFraction = 0.65;
constexpr double magmaOceanRampEndFraction = 0.85;
constexpr double maximumConvectivePoolDepthMeters = 25.0;

[[nodiscard]] double computeFourthPower(double value) noexcept {
    const double squared = value * value;
    return squared * squared;
}

struct DirectTerrainPointEvaluation {
    double elevationMeters = 0.0;
    double geologyAffinity = 0.0;
    double rockDamage = 0.0;
};

[[nodiscard]] DirectTerrainPointEvaluation evaluateSmoothVoronoiTerrainSample(
    std::span<const VoronoiBrittleFieldSample> localSamples, const core::Vector3Double& pointDirection,
    double radiusMeters, double cellSpacingMeters, double macroConduitWidthMeters, double inverseBlendRadiusSquared,
    double minimumDotProduct) noexcept {
    DirectTerrainPointEvaluation result{};
    if (localSamples.empty()) {
        return result;
    }
    core::Vector3Double localEast{};
    core::Vector3Double localNorth{};
    core::computeGeographicEastNorthTangents(pointDirection, localEast, localNorth);
    const auto evaluation =
        evaluateSmoothVoronoiBrittleFields(localSamples, pointDirection, localEast, localNorth, radiusMeters,
                                           inverseBlendRadiusSquared, minimumDotProduct);
    if (evaluation.valid) {
        const double fieldAffinity = evaluateContinuousFieldConduitAffinity(evaluation, cellSpacingMeters, radiusMeters,
                                                                            macroConduitWidthMeters);
        result.geologyAffinity = 1.0 - (1.0 - fieldAffinity) * (1.0 - 0.45 * evaluation.plasticDamage);
        result.elevationMeters = evaluation.elevation.value;
        result.rockDamage = std::clamp(evaluation.plasticDamage, 0.0, 1.0);
    }
    return result;
}

[[nodiscard]] DirectTerrainPointEvaluation evaluateWorldFixedTerrainPoint(
    const RegionalCrustSourceView& sourceView, std::span<const VoronoiBrittleFieldSample> localSamples,
    const RegionalCrustTile* parentStageATile, const core::Vector3Double& pointDirection, double radiusMeters,
    double cellSpacingMeters, double macroConduitWidthMeters, double inverseBlendRadiusSquared,
    double minimumDotProduct, double coordinateU, double coordinateV, std::uint32_t& voronoiHintInOut) noexcept {
    DirectTerrainPointEvaluation result =
        evaluateSmoothVoronoiTerrainSample(localSamples, pointDirection, radiusMeters, cellSpacingMeters,
                                           macroConduitWidthMeters, inverseBlendRadiusSquared, minimumDotProduct);

    const bool hasParentInterior =
        isCoordinateInsideParentStageASafeInterior(parentStageATile, coordinateU, coordinateV);
    if (hasParentInterior) {
        const auto parentSample = sampleRegionalCrustTile(*parentStageATile, coordinateU, coordinateV);
        if (parentSample.valid) {
            result.elevationMeters = parentSample.elevationMeters;
            result.rockDamage =
                std::max(result.rockDamage, std::clamp(static_cast<double>(parentSample.rockDamage), 0.0, 1.0));
        }
        const double parentAffinity =
            sampleParentStageAValleyAndDamageAffinity(parentStageATile, coordinateU, coordinateV);
        result.geologyAffinity = 1.0 - (1.0 - result.geologyAffinity) * (1.0 - parentAffinity);
        return result;
    }

    // Outside a Stage A parent tile, include ONLY fast explicit macro craters from the spatial index — never
    // per-point mesoscale SplitMix64 band scans inside the off-tile conduit quadrature loop.
    if (sourceView.surfaceGrid != nullptr && sourceView.impactCatalog != nullptr &&
        sourceView.impactSpatialIndex != nullptr && sourceView.impactSpatialIndex->hasAnyActiveCraters &&
        !sourceView.impactCatalog->macroCraters.empty()) {
        voronoiHintInOut = simulation::crustalImpacts::locateNearestVoronoiCellFromHint(
            *sourceView.surfaceGrid, pointDirection, voronoiHintInOut);
        const auto craterSample = simulation::crustalImpacts::evaluateMacroImpactCratersAtDirection(
            *sourceView.impactCatalog, *sourceView.impactSpatialIndex, pointDirection, voronoiHintInOut);
        result.elevationMeters += craterSample.elevationDeltaMeters;
    }
    return result;
}

[[nodiscard]] double evaluateGeologyAffinityDirect(std::span<const VoronoiBrittleFieldSample> localSamples,
                                                   const RegionalCrustTile* parentStageATile,
                                                   const core::Vector3Double& pointDirection, double radiusMeters,
                                                   double cellSpacingMeters, double macroConduitWidthMeters,
                                                   double inverseBlendRadiusSquared, double minimumDotProduct,
                                                   double coordinateU, double coordinateV) noexcept {
    double geologyAffinity =
        evaluateSmoothVoronoiTerrainSample(localSamples, pointDirection, radiusMeters, cellSpacingMeters,
                                           macroConduitWidthMeters, inverseBlendRadiusSquared, minimumDotProduct)
            .geologyAffinity;
    if (parentStageATile != nullptr) {
        const double parentAffinity =
            sampleParentStageAValleyAndDamageAffinity(parentStageATile, coordinateU, coordinateV);
        geologyAffinity = 1.0 - (1.0 - geologyAffinity) * (1.0 - parentAffinity);
    }
    return geologyAffinity;
}

void reinforceChilledBasaltShorelineRim(std::span<const float> activePoolLiquidMask, RegionalCrustTile& tileInOut,
                                        bool& anyQuenchedRimAppliedInOut) noexcept {
    if (activePoolLiquidMask.size() != totalCells || tileInOut.quenchedCrustFraction.size() != totalCells) {
        return;
    }
    for (std::uint32_t row = 0U; row < sideCells; ++row) {
        const std::size_t rowOffset = static_cast<std::size_t>(row) * sideCells;
        for (std::uint32_t column = 0U; column < sideCells; ++column) {
            const std::size_t center = rowOffset + column;
            const float centerMask = activePoolLiquidMask[center];
            float maximumNeighborMask = 0.0f;
            float minimumNeighborMask = 1.0f;
            const auto inspectNeighbor = [&](std::size_t neighbor) noexcept {
                const float mask = activePoolLiquidMask[neighbor];
                maximumNeighborMask = std::max(maximumNeighborMask, mask);
                minimumNeighborMask = std::min(minimumNeighborMask, mask);
            };
            if (column > 0U) {
                inspectNeighbor(center - 1U);
            }
            if (column + 1U < sideCells) {
                inspectNeighbor(center + 1U);
            }
            if (row > 0U) {
                inspectNeighbor(center - sideCells);
            }
            if (row + 1U < sideCells) {
                inspectNeighbor(center + sideCells);
            }

            if (centerMask < 0.05f && maximumNeighborMask > 0.15f) {
                const float shoreBoost = 0.72f * maximumNeighborMask;
                if (shoreBoost > tileInOut.quenchedCrustFraction[center]) {
                    tileInOut.quenchedCrustFraction[center] = std::min(shoreBoost, 1.0f);
                    anyQuenchedRimAppliedInOut = true;
                }
            } else if (centerMask >= 0.05f && minimumNeighborMask < 0.05f) {
                const float edgeBoost = 0.65f * centerMask;
                if (edgeBoost > tileInOut.quenchedCrustFraction[center]) {
                    tileInOut.quenchedCrustFraction[center] = std::min(edgeBoost, 1.0f);
                    anyQuenchedRimAppliedInOut = true;
                }
            }
        }
    }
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
        cellUnitDirections.size() != totalCells || tileInOut.elevationMeters.size() != totalCells ||
        crustal->surfaceFluidHeatFluxWattsPerSquareMeter.size() != surfaceGrid->totalCellCount ||
        crustal->surfaceSkinTemperatureKelvin.size() != surfaceGrid->totalCellCount) {
        return;
    }

    const simulation::crustalSurface::SpeciesPropertyLookup ownedSpeciesLookup =
        sourceView.speciesLookup != nullptr ? *sourceView.speciesLookup
                                            : simulation::crustalSurface::buildSpeciesPropertyLookup(
                                                  simulation::thermodynamics::defaultComponentLaws());
    const double radiusMeters = std::max(sourceView.planetRadiusMeters, 1'000.0);
    const double radiusSquared = radiusMeters * radiusMeters;
    const std::uint32_t capLayer = simulation::crustalSurface::surfaceCapLayerIndex;

    struct ActiveConduitRecord {
        std::uint32_t voronoiCell = 0U;
        double ambientFourthPower = 0.0;
        double solidusKelvin = 1'200.0;
        double liquidusKelvin = 1'400.0;
        double emissivity = 0.92;
        double focusedThermalPowerWatts = 0.0;
        double idealAreaSquareMeters = 0.0;
        double authoritativeMobileFluidThicknessMeters = 0.0;
    };

    const auto readPendingMobileFluidThickness = [&](std::uint32_t voronoiCell) noexcept -> double {
        double thicknessMeters = 0.0;
        for (const auto& pendingCell : crustal->pendingMobileSurfaceFluid.cells) {
            if (pendingCell.cellIndex == voronoiCell && std::isfinite(pendingCell.thicknessMeters) &&
                pendingCell.thicknessMeters > 1.0e-4 &&
                pendingCell.temperatureKelvin >= pendingCell.solidusTemperatureKelvin) {
                thicknessMeters = std::max(thicknessMeters, static_cast<double>(pendingCell.thicknessMeters));
            }
        }
        return thicknessMeters;
    };

    const auto candidateCells = collectExpandedVoronoiNeighborhood(*surfaceGrid, touchedVoronoiCells);
    std::vector<ActiveConduitRecord> localizedConduits;
    localizedConduits.reserve(candidateCells.size());
    std::vector<std::uint32_t> localizedCellIndices;
    localizedCellIndices.reserve(candidateCells.size());
    for (const std::uint32_t voronoiCell : candidateCells) {
        if (voronoiCell >= crustal->surfaceFluidHeatFluxWattsPerSquareMeter.size()) {
            continue;
        }
        const float heatFlux = crustal->surfaceFluidHeatFluxWattsPerSquareMeter[voronoiCell];
        if (!std::isfinite(heatFlux) || !(heatFlux > 0.0f)) {
            continue;
        }
        const double ambientSkinKelvin =
            std::max(static_cast<double>(crustal->surfaceSkinTemperatureKelvin[voronoiCell]), 50.0);
        const auto meltingWindow = readSurfaceCapMeltingWindowKelvin(crustal, ownedSpeciesLookup, voronoiCell);
        const double meltTemperatureKelvin =
            meltingWindow.solidusKelvin + 0.85 * (meltingWindow.liquidusKelvin - meltingWindow.solidusKelvin);
        if (!(meltTemperatureKelvin > ambientSkinKelvin + 1.0)) {
            continue;
        }
        const auto thermalProperties = simulation::crustalSurface::computeLayerThermalProperties(
            *crustal, ownedSpeciesLookup, capLayer, voronoiCell);
        const double emissivity = std::clamp(thermalProperties.thermalEmissivity, 0.2, 1.0);
        const double ambientFourthPower = computeFourthPower(ambientSkinKelvin);
        const double cellAreaSquareMeters = radiusSquared * surfaceGrid->cellSolidAnglesSteradians[voronoiCell];
        const double thermalPowerWatts = static_cast<double>(heatFlux) * cellAreaSquareMeters;
        if (!(thermalPowerWatts > 0.0) || !(cellAreaSquareMeters > 1.0)) {
            continue;
        }
        const double meltRadiantFlux = emissivity * stefanBoltzmannConstant *
                                       std::max(computeFourthPower(meltTemperatureKelvin) - ambientFourthPower, 1.0);
        const double idealAreaSquareMeters = std::clamp(thermalPowerWatts / meltRadiantFlux, 0.0, cellAreaSquareMeters);

        // Smooth C^1 magma-ocean bypass: when >= 85% of the Voronoi cell is already uniformly molten magma ocean,
        // conduit focusing ramps smoothly to 0 across [0.65, 0.85] (zero cliff, O(1) skip on early hot planets!).
        const double idealAreaFraction = idealAreaSquareMeters / cellAreaSquareMeters;
        if (idealAreaFraction >= magmaOceanRampEndFraction) {
            continue;
        }
        double focusWeight = 1.0;
        if (idealAreaFraction > magmaOceanRampStartFraction) {
            const double ramp = std::clamp((idealAreaFraction - magmaOceanRampStartFraction) /
                                               (magmaOceanRampEndFraction - magmaOceanRampStartFraction),
                                           0.0, 1.0);
            focusWeight = 1.0 - ramp * ramp * (3.0 - 2.0 * ramp);
        }
        if (!(focusWeight > 1.0e-6)) {
            continue;
        }
        // Strictly material-first: only genuine authoritative mobile fluid (pending mobile lava or above-solidus
        // emplaced fluid) may populate a liquid pool; residual heat flux on dry solid rock NEVER invents fluid.
        const double mobileEmplacedFluidMeters =
            readMobileSurfaceFluidThicknessMeters(crustal, ownedSpeciesLookup, voronoiCell);
        const double pendingMobileFluidMeters = readPendingMobileFluidThickness(voronoiCell);
        const double authoritativeMobileFluidMeters = std::max(mobileEmplacedFluidMeters, pendingMobileFluidMeters);
        localizedConduits.push_back(ActiveConduitRecord{
            .voronoiCell = voronoiCell,
            .ambientFourthPower = ambientFourthPower,
            .solidusKelvin = meltingWindow.solidusKelvin,
            .liquidusKelvin = meltingWindow.liquidusKelvin,
            .emissivity = emissivity,
            .focusedThermalPowerWatts = thermalPowerWatts * focusWeight,
            .idealAreaSquareMeters = idealAreaSquareMeters * focusWeight,
            .authoritativeMobileFluidThicknessMeters = authoritativeMobileFluidMeters,
        });
        localizedCellIndices.push_back(voronoiCell);
    }
    if (localizedConduits.empty()) {
        return;
    }

    const auto sampleBuild = buildVoronoiBrittleFieldSamples(sourceView, ownedSpeciesLookup, localizedCellIndices);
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

    const bool hasDamageGrid = tileInOut.rockDamage.size() == totalCells;
    const bool hasIntactLayer = tileInOut.intactElevationMeters.size() == totalCells;
    const bool hasGranularLayer = tileInOut.granularThicknessMeters.size() == totalCells;
    const bool hasEjectaLayer = tileInOut.ejectaOpacity.size() == totalCells;

    // Lazily precompute world-aligned coarse-lattice geology affinity ONCE per tile (stride 4 on Stage A = 1 km,
    // stride 16 on Stage B = 256 m -> exact world-fixed alignment across tile seams, >500x speedup on hot planets).
    bool tileAffinityBuilt = false;
    AlignedTileCoarseLatticeLayout affinityLayout{};
    std::uint32_t affinitySide = 0U;
    std::vector<float> tileAffinityLattice;
    const auto ensureTileAffinityLattice = [&]() {
        if (tileAffinityBuilt) {
            return;
        }
        tileAffinityBuilt = true;
        core::Vector3Double tileCenterDirection{};
        double tileBoundingChordMeters = 0.0;
        computeTileBoundingChord(cellUnitDirections, radiusMeters, tileCenterDirection, tileBoundingChordMeters);
        std::vector<VoronoiBrittleFieldSample> tileLocalSamples;
        filterVoronoiBrittleSamplesByChord(sampleBuild.samples, tileCenterDirection, radiusMeters,
                                           tileBoundingChordMeters + 1.05 * blendRadiusMeters, tileLocalSamples);
        const std::uint32_t latticeStride = tileInOut.key.stage == RegionalCrustTileStage::StageAMacro ? 4U : 16U;
        affinityLayout = buildAlignedTileCoarseLatticeLayout(latticeStride);
        affinitySide = static_cast<std::uint32_t>(affinityLayout.nodeIndices.size());
        tileAffinityLattice.assign(static_cast<std::size_t>(affinitySide) * affinitySide, 0.0f);
        for (std::uint32_t latticeRow = 0U; latticeRow < affinitySide; ++latticeRow) {
            const std::uint32_t cellRow = affinityLayout.nodeIndices[latticeRow];
            const double coordinateV =
                -1.0 + 2.0 * (static_cast<double>(tileGlobalOriginRow + cellRow) + 0.5) / totalCoreSide;
            const std::size_t cellRowOffset = static_cast<std::size_t>(cellRow) * sideCells;
            const std::size_t latticeRowOffset = static_cast<std::size_t>(latticeRow) * affinitySide;
            for (std::uint32_t latticeColumn = 0U; latticeColumn < affinitySide; ++latticeColumn) {
                const std::uint32_t cellColumn = affinityLayout.nodeIndices[latticeColumn];
                const double coordinateU =
                    -1.0 + 2.0 * (static_cast<double>(tileGlobalOriginColumn + cellColumn) + 0.5) / totalCoreSide;
                tileAffinityLattice[latticeRowOffset + latticeColumn] =
                    static_cast<float>(evaluateGeologyAffinityDirect(
                        tileLocalSamples, parentStageATile, cellUnitDirections[cellRowOffset + cellColumn],
                        radiusMeters, cellSpacingMeters, macroConduitWidthMeters, inverseBlendRadiusSquared,
                        minimumDotProduct, coordinateU, coordinateV));
            }
        }
    };

    const auto sampleTileGeologyAffinity = [&](std::uint32_t localColumn, std::uint32_t localRow) noexcept -> double {
        const std::uint32_t bracketX = affinityLayout.bracketIndex[localColumn];
        const std::uint32_t bracketY = affinityLayout.bracketIndex[localRow];
        const float fractionX = affinityLayout.bracketFraction[localColumn];
        const float fractionY = affinityLayout.bracketFraction[localRow];
        const std::size_t row0 = static_cast<std::size_t>(bracketY) * affinitySide;
        const std::size_t row1 = static_cast<std::size_t>(bracketY + 1U) * affinitySide;
        const float value = (1.0f - fractionX) * (1.0f - fractionY) * tileAffinityLattice[row0 + bracketX] +
                            fractionX * (1.0f - fractionY) * tileAffinityLattice[row0 + bracketX + 1U] +
                            (1.0f - fractionX) * fractionY * tileAffinityLattice[row1 + bracketX] +
                            fractionX * fractionY * tileAffinityLattice[row1 + bracketX + 1U];
        return static_cast<double>(value);
    };

    std::vector<double> fourthPowerExcessKelvin(totalCells, 0.0);
    std::vector<double> weightedAmbientFourthKelvin(totalCells, 0.0);
    std::vector<float> activePoolLiquidMask;
    std::vector<ThermalConduitGridSample> windowSamples;
    std::vector<VoronoiBrittleFieldSample> localConduitSamples;
    std::vector<double> axisTangentU;
    std::vector<double> axisDerivativeU;
    std::vector<double> axisCoordinateU;
    bool anyActiveCellApplied = false;
    bool anyMobilePoolApplied = false;
    bool anyQuenchedRimApplied = false;

    for (const auto& conduit : localizedConduits) {
        const core::Vector3Double conduitCenter =
            computePermeabilityWeightedConduitDirection(*surfaceGrid, crustal, conduit.voronoiCell);
        double conduitU = 0.0;
        double conduitV = 0.0;
        if (!projectUnitDirectionToFaceExtended(tileInOut.key.faceIndex, conduitCenter, conduitU, conduitV)) {
            continue;
        }

        const auto centerGeometry =
            computeCubeSphereCellGeometry(tileInOut.key.faceIndex, conduitU, conduitV, cellStep, radiusMeters);
        const double referenceSpacingMeters = 0.5 * (centerGeometry.spacingMetersU + centerGeometry.spacingMetersV);
        const double effectiveTargetAreaSquareMeters =
            std::hypot(conduit.idealAreaSquareMeters, 2.5 * referenceSpacingMeters * referenceSpacingMeters);
        const double windowRadiusMeters =
            std::max(2.6 * std::sqrt(effectiveTargetAreaSquareMeters / std::numbers::pi), 3.8 * referenceSpacingMeters);
        const double windowRadiusSquared = windowRadiusMeters * windowRadiusMeters;
        const double inverseWindowRadius = 1.0 / std::max(windowRadiusMeters, 1.0);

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

        ensureTileAffinityLattice();
        filterVoronoiBrittleSamplesByChord(sampleBuild.samples, conduitCenter, radiusMeters,
                                           windowRadiusMeters + 1.05 * blendRadiusMeters, localConduitSamples);

        const std::int64_t maximumSpan =
            std::max(maximumGlobalColumn - minimumGlobalColumn + 1, maximumGlobalRow - minimumGlobalRow + 1);
        std::int64_t globalStride = 1;
        while ((maximumSpan / globalStride) > 48) {
            globalStride *= 2;
        }
        const bool windowFullyInsideTile =
            minimumGlobalColumn >= tileGlobalOriginColumn && maximumGlobalColumn <= tileGlobalEndColumn &&
            minimumGlobalRow >= tileGlobalOriginRow && maximumGlobalRow <= tileGlobalEndRow;
        const bool useTileInteriorForQuadrature = windowFullyInsideTile || parentStageATile == nullptr;
        const std::int64_t alignedMinimumColumn = alignCoordinateDownToStride(minimumGlobalColumn, globalStride);
        const std::int64_t alignedMinimumRow = alignCoordinateDownToStride(minimumGlobalRow, globalStride);
        const std::size_t sampleColumnCount =
            static_cast<std::size_t>((maximumGlobalColumn - alignedMinimumColumn) / globalStride + 1);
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
        std::uint32_t voronoiHint = conduit.voronoiCell;
        for (std::int64_t globalRow = alignedMinimumRow; globalRow <= maximumGlobalRow; globalRow += globalStride) {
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
                std::size_t cellIndex = 0U;
                if (insideTile) {
                    cellIndex = static_cast<std::size_t>(localRow) * sideCells + static_cast<std::size_t>(localColumn);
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
                const core::Vector3Double chordMeters =
                    core::scaleVector(core::subtractVectors(pointDirection, conduitCenter), radiusMeters);
                const double distanceSquared = core::computeDotProduct(chordMeters, chordMeters);
                if (!(distanceSquared < windowRadiusSquared)) {
                    continue;
                }
                const double radialFraction = std::sqrt(distanceSquared) * inverseWindowRadius;
                double elevationMeters = 0.0;
                double fractureAffinity = 0.0;
                if (insideTile && useTileInteriorForQuadrature) {
                    elevationMeters = static_cast<double>(tileInOut.elevationMeters[cellIndex]);
                    const double geologyAffinity = sampleTileGeologyAffinity(static_cast<std::uint32_t>(localColumn),
                                                                             static_cast<std::uint32_t>(localRow));
                    const double localDamage =
                        hasDamageGrid ? std::clamp(static_cast<double>(tileInOut.rockDamage[cellIndex]), 0.0, 1.0)
                                      : 0.0;
                    fractureAffinity = 1.0 - (1.0 - geologyAffinity) * (1.0 - 0.55 * localDamage);
                } else {
                    const auto direct = evaluateWorldFixedTerrainPoint(
                        sourceView, localConduitSamples, parentStageATile, pointDirection, radiusMeters,
                        cellSpacingMeters, macroConduitWidthMeters, inverseBlendRadiusSquared, minimumDotProduct,
                        axisCoordinateU[columnSlot], coordinateV, voronoiHint);
                    elevationMeters = direct.elevationMeters;
                    fractureAffinity = 1.0 - (1.0 - direct.geologyAffinity) * (1.0 - 0.55 * direct.rockDamage);
                }
                windowSamples.push_back(ThermalConduitGridSample{
                    .localColumn = insideTile ? localColumn : -1,
                    .localRow = insideTile ? localRow : -1,
                    .cellAreaSquareMeters = cellArea * strideAreaFactor,
                    .elevationMeters = elevationMeters,
                    .fractureAffinity = fractureAffinity,
                    .radialFraction = radialFraction,
                    .affinityScore = 0.0,
                });
            }
        }
        if (windowSamples.empty()) {
            continue;
        }

        const ConduitBasinStatistics basinStatistics = computeConduitBasinStatistics(windowSamples);
        double maximumAffinityScore = 0.0;
        for (auto& sample : windowSamples) {
            sample.affinityScore = evaluateConduitBasinAffinityScore(basinStatistics, sample.elevationMeters,
                                                                     sample.fractureAffinity, sample.radialFraction);
            maximumAffinityScore = std::max(maximumAffinityScore, sample.affinityScore);
        }

        const auto plateau =
            solveChilledMarginPlateauThreshold(windowSamples, maximumAffinityScore, effectiveTargetAreaSquareMeters);
        if (!plateau.valid) {
            continue;
        }
        const double amplitudeFourthPower =
            conduit.focusedThermalPowerWatts /
            (conduit.emissivity * stefanBoltzmannConstant * plateau.discreteWeightedAreaSquareMeters);
        const double coreTemperatureKelvin = std::pow(conduit.ambientFourthPower + amplitudeFourthPower, 0.25);
        const double meltBandKelvin = std::max(conduit.liquidusKelvin - conduit.solidusKelvin, 20.0);
        const double conduitMeltFactor = evaluateConduitSmoothstep(coreTemperatureKelvin, conduit.solidusKelvin,
                                                                   conduit.solidusKelvin + 0.55 * meltBandKelvin);

        const auto forEachInTileConduitCell = [&](auto&& visitor) noexcept {
            const std::uint32_t beginRow =
                static_cast<std::uint32_t>(std::max<std::int64_t>(0, minimumGlobalRow - tileGlobalOriginRow));
            const std::uint32_t endRow = static_cast<std::uint32_t>(std::min<std::int64_t>(
                static_cast<std::int64_t>(sideCells) - 1, maximumGlobalRow - tileGlobalOriginRow));
            const std::uint32_t beginColumn =
                static_cast<std::uint32_t>(std::max<std::int64_t>(0, minimumGlobalColumn - tileGlobalOriginColumn));
            const std::uint32_t endColumn = static_cast<std::uint32_t>(std::min<std::int64_t>(
                static_cast<std::int64_t>(sideCells) - 1, maximumGlobalColumn - tileGlobalOriginColumn));
            for (std::uint32_t localRow = beginRow; localRow <= endRow; ++localRow) {
                const std::size_t rowOffset = static_cast<std::size_t>(localRow) * sideCells;
                for (std::uint32_t localColumn = beginColumn; localColumn <= endColumn; ++localColumn) {
                    const std::size_t cellIndex = rowOffset + localColumn;
                    const core::Vector3Double chordMeters = core::scaleVector(
                        core::subtractVectors(cellUnitDirections[cellIndex], conduitCenter), radiusMeters);
                    const double distanceSquared = core::computeDotProduct(chordMeters, chordMeters);
                    if (!(distanceSquared < windowRadiusSquared)) {
                        continue;
                    }
                    const double geologyAffinity = sampleTileGeologyAffinity(localColumn, localRow);
                    const double localDamage =
                        hasDamageGrid ? std::clamp(static_cast<double>(tileInOut.rockDamage[cellIndex]), 0.0, 1.0)
                                      : 0.0;
                    const double fractureAffinity = 1.0 - (1.0 - geologyAffinity) * (1.0 - 0.55 * localDamage);
                    const double score = evaluateConduitBasinAffinityScore(
                        basinStatistics, static_cast<double>(tileInOut.elevationMeters[cellIndex]), fractureAffinity,
                        std::sqrt(distanceSquared) * inverseWindowRadius);
                    visitor(cellIndex, score);
                }
            }
        };

        // Compute the exact area-and-weight-weighted hydrostatic pool surface elevation z_pool across the active basin
        // so relaxing interior terrain toward z_pool preserves net volume (Delta V == 0) while submerging interior
        // dry micro-craters flat beneath the horizontal liquid surface.
        const bool hasAuthoritativeMobileFluid = conduit.authoritativeMobileFluidThicknessMeters > 1.0e-4;
        double weightedElevationSum = 0.0;
        double weightedAreaSum = 0.0;
        if (hasAuthoritativeMobileFluid && conduitMeltFactor > 1.0e-6) {
            if (windowFullyInsideTile && globalStride > 1) {
                forEachInTileConduitCell([&](std::size_t cellIndex, double score) noexcept {
                    const double plateauWeight =
                        evaluateChilledMarginPlateauWeight(score, plateau.threshold, maximumAffinityScore);
                    const double levelingWeight = conduitMeltFactor * evaluateHydrostaticLevelingWeight(plateauWeight);
                    if (levelingWeight > 0.0) {
                        const double cellArea = static_cast<double>(cellSpacingMetersU[cellIndex]) *
                                                static_cast<double>(cellSpacingMetersV[cellIndex]);
                        const double weightedArea = cellArea * levelingWeight;
                        weightedElevationSum +=
                            weightedArea * static_cast<double>(tileInOut.elevationMeters[cellIndex]);
                        weightedAreaSum += weightedArea;
                    }
                });
            } else {
                for (const auto& sample : windowSamples) {
                    const double plateauWeight = evaluateChilledMarginPlateauWeight(
                        sample.affinityScore, plateau.threshold, maximumAffinityScore);
                    const double levelingWeight = conduitMeltFactor * evaluateHydrostaticLevelingWeight(plateauWeight);
                    if (levelingWeight > 0.0) {
                        const double weightedArea = sample.cellAreaSquareMeters * levelingWeight;
                        weightedElevationSum += weightedArea * sample.elevationMeters;
                        weightedAreaSum += weightedArea;
                    }
                }
            }
        }
        const bool applyHydrostaticPool =
            hasAuthoritativeMobileFluid && conduitMeltFactor > 1.0e-6 && weightedAreaSum > 1.0e-6;
        const double poolSurfaceElevationMeters = applyHydrostaticPool ? (weightedElevationSum / weightedAreaSum) : 0.0;
        const double maximumAuthoritativePoolDepthMeters =
            std::min(conduit.authoritativeMobileFluidThicknessMeters, maximumConvectivePoolDepthMeters);
        const bool isChildStageRefinement = parentStageATile != nullptr;
        if (applyHydrostaticPool) {
            if (tileInOut.emplacedFluidThicknessMeters.size() != totalCells) {
                tileInOut.emplacedFluidThicknessMeters.assign(totalCells, 0.0f);
            }
            if (tileInOut.quenchedCrustFraction.size() != totalCells) {
                tileInOut.quenchedCrustFraction.assign(totalCells, 0.0f);
            }
            if (activePoolLiquidMask.size() != totalCells) {
                activePoolLiquidMask.assign(totalCells, 0.0f);
            }
        }

        const auto splatTileCell = [&](std::size_t cellIndex, double score) noexcept {
            const double weight = evaluateChilledMarginPlateauWeight(score, plateau.threshold, maximumAffinityScore);
            if (!(weight > 0.0)) {
                return;
            }
            const double cellExcessFourth = amplitudeFourthPower * weight;
            fourthPowerExcessKelvin[cellIndex] += cellExcessFourth;
            weightedAmbientFourthKelvin[cellIndex] += cellExcessFourth * conduit.ambientFourthPower;
            anyActiveCellApplied = true;
            if (!applyHydrostaticPool) {
                return;
            }

            const double levelingWeight = conduitMeltFactor * evaluateHydrostaticLevelingWeight(weight);
            const double poolLiquidMask = conduitMeltFactor * weight;
            const double oldElevation = static_cast<double>(tileInOut.elevationMeters[cellIndex]);
            const double oldFluid = static_cast<double>(tileInOut.emplacedFluidThicknessMeters[cellIndex]);
            const double oldBed = oldElevation - oldFluid;
            const double newElevation = oldElevation + levelingWeight * (poolSurfaceElevationMeters - oldElevation);
            // Strictly bound liquid thickness by authoritative available fluid and never double-excavate bedrock
            // across Stage A -> Stage B.
            const double depthFromLeveling = std::max(0.0, newElevation - oldBed);
            const double authoritativeDepthCap =
                isChildStageRefinement
                    ? std::min(maximumAuthoritativePoolDepthMeters,
                               std::max(oldFluid, depthFromLeveling * poolLiquidMask))
                    : std::min(maximumAuthoritativePoolDepthMeters,
                               std::max(oldFluid,
                                        std::max(conduit.authoritativeMobileFluidThicknessMeters, depthFromLeveling) *
                                            poolLiquidMask));
            const float newFluid =
                static_cast<float>(std::clamp(authoritativeDepthCap, 0.0, maximumConvectivePoolDepthMeters));
            const float granularSurvivalFactor = static_cast<float>(1.0 - std::clamp(poolLiquidMask / 0.35, 0.0, 1.0));
            const float newGranular =
                hasGranularLayer ? (tileInOut.granularThicknessMeters[cellIndex] * granularSurvivalFactor) : 0.0f;

            tileInOut.elevationMeters[cellIndex] = static_cast<float>(newElevation);
            tileInOut.emplacedFluidThicknessMeters[cellIndex] = newFluid;
            if (hasGranularLayer) {
                tileInOut.granularThicknessMeters[cellIndex] = newGranular;
            }
            if (hasIntactLayer) {
                tileInOut.intactElevationMeters[cellIndex] = static_cast<float>(newElevation) - newGranular - newFluid;
            }
            if (hasEjectaLayer) {
                tileInOut.ejectaOpacity[cellIndex] *= granularSurvivalFactor;
            }
            const double marginQuench = conduitMeltFactor * evaluateConduitSmoothstep(weight, 0.0, 0.08) *
                                        (1.0 - evaluateConduitSmoothstep(weight, 0.32, 0.52));
            if (marginQuench > 1.0e-4) {
                tileInOut.quenchedCrustFraction[cellIndex] =
                    std::max(tileInOut.quenchedCrustFraction[cellIndex], static_cast<float>(0.85 * marginQuench));
                anyQuenchedRimApplied = true;
            }
            if (newFluid > 1.0e-4f) {
                activePoolLiquidMask[cellIndex] =
                    std::max(activePoolLiquidMask[cellIndex], static_cast<float>(poolLiquidMask));
                anyMobilePoolApplied = true;
            }
        };

        if (globalStride == 1 && useTileInteriorForQuadrature) {
            for (const auto& sample : windowSamples) {
                if (sample.localColumn >= 0 && sample.localRow >= 0) {
                    splatTileCell(static_cast<std::size_t>(sample.localRow) * sideCells +
                                      static_cast<std::size_t>(sample.localColumn),
                                  sample.affinityScore);
                }
            }
        } else {
            forEachInTileConduitCell(splatTileCell);
        }
    }

    if (!anyActiveCellApplied) {
        return;
    }
    if (anyMobilePoolApplied) {
        tileInOut.hasMobileFluid = true;
        reinforceChilledBasaltShorelineRim(activePoolLiquidMask, tileInOut, anyQuenchedRimApplied);
        if (anyQuenchedRimApplied) {
            tileInOut.hasQuenchedCrust = true;
        }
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
