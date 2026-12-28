#include "brittle-discontinuity/constant/BrittleDiscontinuityConstants.hpp"
#include "brittle-discontinuity/fn/EvaluateBrittleDiscontinuityField.hpp"
#include "mesoscale-incision/constant/MesoscaleIncisionConstants.hpp"
#include "mesoscale-incision/fn/BuildPorousPermeabilityField.hpp"
#include "mesoscale-incision/fn/MesoscaleDrainageRouting.hpp"
#include "mesoscale-incision/fn/SolveMesoscaleIncisionTile.hpp"
#include "mesoscale-incision/schema/MesoscaleRoutingGraph.hpp"

#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <cstdio>
#include <glm/geometric.hpp>

namespace derivean::engine::test {

namespace {

using namespace derivean::engine::mesoscaleIncision;
using namespace derivean::engine::brittleDiscontinuity;

[[nodiscard]] StratifiedHorizonDescriptor makeSpeciesHorizon(std::size_t speciesSlot, double thicknessMeters,
                                                             float porosity, float cementation) noexcept {
    const double solidDensity = constituentMaterialPropertyTable[speciesSlot].solidGrainDensityKilogramsPerCubicMeter;
    const double massPerArea = thicknessMeters * (1.0 - static_cast<double>(porosity)) * solidDensity;
    StratifiedHorizonDescriptor horizon{};
    if (speciesSlot == 2U) {
        horizon.coarseClasticMassPerAreaKilogramsPerSquareMeter = massPerArea;
    } else {
        horizon.fineClasticMassPerAreaKilogramsPerSquareMeter = massPerArea;
    }
    horizon.porosityFraction = porosity;
    horizon.cementationFraction = cementation;
    horizon.fabricCoherenceFraction = 0.6f;
    return horizon;
}

// Regression test [P1-1] & [P1-2]: stepped impermeable wall spanning z_base < h < z_surf_neighbor < z_surf_i must
// never inject uphill phantom fluid, sealed catchment outlet discharge must equal incident precipitation without
// double-counting infiltrated recharge, and disabling seepage must clear stale seepage state on tile reuse.
[[nodiscard]] bool verifySignoriniDrainAndCatchmentConservation() {
    MesoscaleIncisionParameters parameters{};
    parameters.coreSideCells = 24U;
    parameters.apronCells = 4U;
    parameters.nodeSpacingMeters = 16.0;
    parameters.evolutionStepCount = 0U;
    parameters.enableShellLatticeDiscontinuities = false;
    parameters.useFixedHeadOuterBoundary = false;

    const glm::dvec3 anchor = glm::normalize(glm::dvec3{0.0, 1.0, 0.0});
    DifferentialIncisionTile tile = createDifferentialIncisionTile(parameters, anchor, {1.0, 0.0, 0.0}, 0.0);

    // Profile 0: tight base (0..60 m) + permeable coarse layer (60..140 m); Profile 1: tight impermeable wall.
    StratifiedHorizonProfile permeableProfile{};
    permeableProfile.horizonCount = 2U;
    permeableProfile.horizons[0U] = makeSpeciesHorizon(3U, 60.0, 0.04f, 0.70f);
    permeableProfile.horizons[1U] = makeSpeciesHorizon(2U, 80.0, 0.28f, 0.25f);
    StratifiedHorizonProfile tightWallProfile{};
    tightWallProfile.horizonCount = 1U;
    tightWallProfile.horizons[0U] = makeSpeciesHorizon(3U, 200.0, 0.04f, 0.85f);
    tile.horizonProfiles = {permeableProfile, tightWallProfile};

    const std::uint32_t gridSide = tile.gridSide;
    tile.nodeProfileIndices.assign(static_cast<std::size_t>(gridSide) * gridSide, 0U);
    const double cellAreaSquareMeters = tile.nodeSpacingMeters * tile.nodeSpacingMeters;
    double totalIncidentPrecipitationCubicMetersPerSecond = 0.0;
    // West columns (< 8): tight wall at z = 95 m (below adjacent permeable top 125 m, above hydraulic head ~65-75 m).
    // East columns (>= gridSide - 6): incised valley at z = 25 m exposing the true outcrop drain at z = 60 m.
    for (std::uint32_t rowIndex = 0U; rowIndex < gridSide; ++rowIndex) {
        for (std::uint32_t columnIndex = 0U; columnIndex < gridSide; ++columnIndex) {
            const std::uint32_t nodeIndex = rowIndex * gridSide + columnIndex;
            tile.precipitationRateMetersPerSecond[nodeIndex] = 2.0e-8;
            totalIncidentPrecipitationCubicMetersPerSecond += 2.0e-8 * cellAreaSquareMeters;
            if (columnIndex < 8U) {
                tile.nodeProfileIndices[nodeIndex] = 1U;
                tile.surfaceElevationMeters[nodeIndex] = 95.0;
            } else if (columnIndex >= gridSide - 6U) {
                tile.surfaceElevationMeters[nodeIndex] = 25.0;
            } else {
                tile.surfaceElevationMeters[nodeIndex] = 125.0 - 0.1 * static_cast<double>(columnIndex - 8U);
            }
        }
    }

    // 1. Sealed outer boundary: Signorini drain mass balance, zero uphill injection, and 100% catchment conservation.
    solveMesoscaleIncisionTile(tile, parameters);
    const SubsurfaceFluidTable sealedTable = tile.subsurfaceFluidTable;
    double maximumHeadNextToSteppedWallMeters = 0.0;
    for (std::uint32_t rowIndex = 2U; rowIndex + 2U < gridSide; ++rowIndex) {
        maximumHeadNextToSteppedWallMeters =
            std::max(maximumHeadNextToSteppedWallMeters, sealedTable.hydraulicHeadMeters[rowIndex * gridSide + 8U]);
    }
    MesoscaleRoutingGraph routingGraph{};
    buildMesoscaleDrainageAndDischarge(tile, routingGraph);
    double summedOutletDischargeCubicMetersPerSecond = 0.0;
    for (std::uint32_t nodeIndex = 0U; nodeIndex < gridSide * gridSide; ++nodeIndex) {
        if (routingGraph.receiverNodeIndices[nodeIndex] == nodeIndex) {
            summedOutletDischargeCubicMetersPerSecond +=
                routingGraph.accumulatedDischargeCubicMetersPerSecond[nodeIndex];
        }
    }
    const double catchmentBalanceError =
        std::abs(summedOutletDischargeCubicMetersPerSecond - totalIncidentPrecipitationCubicMetersPerSecond) /
        totalIncidentPrecipitationCubicMetersPerSecond;

    // 2. Draining outer boundary on the identical stepped impermeable wall.
    parameters.useFixedHeadOuterBoundary = true;
    solveMesoscaleIncisionTile(tile, parameters);
    const double drainingMassBalanceError = tile.subsurfaceFluidTable.relativeMassBalanceError;

    // 3. Tile reuse with seepage disabled must match a fresh tile bit-for-bit.
    parameters.evolutionStepCount = 2U;
    parameters.stepDurationYears = 15'000.0;
    parameters.enableSeepageSappingCoupling = false;
    DifferentialIncisionTile freshTile = tile;
    freshTile.subsurfaceFluidTable = SubsurfaceFluidTable{};
    solveMesoscaleIncisionTile(tile, parameters);
    solveMesoscaleIncisionTile(freshTile, parameters);
    bool staleClearBitExact = true;
    for (std::size_t nodeIndex = 0U; nodeIndex < tile.surfaceElevationMeters.size(); ++nodeIndex) {
        if (std::bit_cast<std::uint64_t>(tile.surfaceElevationMeters[nodeIndex]) !=
            std::bit_cast<std::uint64_t>(freshTile.surfaceElevationMeters[nodeIndex])) {
            staleClearBitExact = false;
            break;
        }
    }

    if (!(sealedTable.relativeMassBalanceError < 1.0e-5 && drainingMassBalanceError < 1.0e-5 &&
          maximumHeadNextToSteppedWallMeters < 90.0 && catchmentBalanceError < 1.0e-5 && staleClearBitExact)) {
        std::printf("[MesoscaleIncision] FAIL: Signorini/catchment sealed=%.3e drain=%.3e wallHead=%.2f catch=%.3e "
                    "staleClear=%d\n",
                    sealedTable.relativeMassBalanceError, drainingMassBalanceError, maximumHeadNextToSteppedWallMeters,
                    catchmentBalanceError, staleClearBitExact ? 1 : 0);
        return false;
    }
    std::printf("[mesoscale-signorini] sealed=%.3e drain=%.3e wallHead=%.2f m catch=%.3e PASS\n",
                sealedTable.relativeMassBalanceError, drainingMassBalanceError, maximumHeadNextToSteppedWallMeters,
                catchmentBalanceError);
    return true;
}

// Regression test [P2-1]: pure horizontal strike-slip laterally offsets tilted strata & permeability contacts,
// solidified cross-cutting intrusions act as hydraulic barriers, and adjacent createDifferentialIncisionTile instances
// share < 1e-9 m shell-lattice continuity.
[[nodiscard]] bool verifyHorizontalSlipDikeBarrierAndTwoTileLatticeSeam() {
    const glm::dvec3 anchor = glm::normalize(glm::dvec3{0.35, 0.88, 0.32});
    MesoscaleIncisionParameters parameters{};
    parameters.coreSideCells = 16U;
    parameters.apronCells = 4U;
    parameters.nodeSpacingMeters = 16.0;
    parameters.evolutionStepCount = 0U;
    parameters.enableShellLatticeDiscontinuities = false;

    DifferentialIncisionTile tile = createDifferentialIncisionTile(parameters, anchor, {1.0, 0.0, 0.0}, 100.0);
    const double steepDipRadians = 82.0 * degreesToRadiansFactor;
    const std::array<ShearDiscontinuityPlane, 1U> planeSpan{ShearDiscontinuityPlane{
        .centerOriginDirection = anchor,
        .strikeUnitDirection = tile.eastUnitDirection,
        .upDipHorizontalUnitDirection = tile.northUnitDirection,
        .radialUpUnitDirection = tile.radialUpUnitDirection,
        .referenceElevationMeters = 100.0,
        .strikeLengthMeters = 40'000.0,
        .downDipWidthMeters = 15'000.0,
        .lowerEdgeDepthMeters = 15'000.0 * std::sin(steepDipRadians),
        .dipAngleRadians = steepDipRadians,
        .strikeSlipMeters = 400.0,
        .dipSlipMeters = 0.0,
        .tensileOpeningMeters = 0.0,
        .poissonRatio = 0.25,
        .crushedZonePeakDamageFraction = 0.0,
    }};
    parameters.explicitDiscontinuityPlanes = planeSpan;

    StratifiedHorizonProfile tiltedProfile{};
    tiltedProfile.beddingDipGradientEast = 0.25;
    tiltedProfile.horizonCount = 2U;
    tiltedProfile.horizons[0U] = makeSpeciesHorizon(3U, 100.0, 0.04f, 0.70f);
    tiltedProfile.horizons[1U] = makeSpeciesHorizon(2U, 120.0, 0.26f, 0.25f);
    tile.horizonProfiles.push_back(tiltedProfile);
    std::fill(tile.surfaceElevationMeters.begin(), tile.surfaceElevationMeters.end(), 100.0);
    solveMesoscaleIncisionTile(tile, parameters);

    const std::uint32_t centerColumn = tile.gridSide / 2U;
    const std::uint32_t southSideNode = (tile.gridSide / 2U - 3U) * tile.gridSide + centerColumn;
    const std::uint32_t northSideNode = (tile.gridSide / 2U + 3U) * tile.gridSide + centerColumn;
    const bool lateralOutcropOffsetObserved = tile.permeabilityField.exposedHorizonIndices[southSideNode] !=
                                                  tile.permeabilityField.exposedHorizonIndices[northSideNode] &&
                                              tile.permeabilityField.activePermeableMask[southSideNode] !=
                                                  tile.permeabilityField.activePermeableMask[northSideNode];

    // Seal whichever side exposed the permeable horizon with a solidified intrusive body and verify hydraulic sealing.
    const std::uint32_t permeableNode =
        tile.permeabilityField.activePermeableMask[southSideNode] != 0U ? southSideNode : northSideNode;
    const bool wasPermeableBeforeIntrusion = tile.permeabilityField.activePermeableMask[permeableNode] != 0U;
    tile.structuralEvaluations[permeableNode].intrusionBody.intrusionOccupancyFraction = 1.0;
    buildPorousPermeabilityField(tile, parameters);
    const bool dikeSealedHydraulicBarrier =
        wasPermeableBeforeIntrusion && tile.permeabilityField.activePermeableMask[permeableNode] == 0U &&
        tile.permeabilityField.effectiveHorizontalConductivityMetersPerSecond[permeableNode] <
            minimumActivePermeableConductivityMetersPerSecond;

    // Adjacent createDifferentialIncisionTile instances must agree to < 1e-9 m on global shell-lattice structures.
    const glm::dvec3 globalStrikePreference{1.0, 0.0, 0.0};
    const glm::dvec3 westCenter =
        glm::normalize(anchor * referencePlanetRadiusMeters - tile.eastUnitDirection * 4'096.0);
    const glm::dvec3 eastCenter =
        glm::normalize(anchor * referencePlanetRadiusMeters + tile.eastUnitDirection * 4'096.0);
    const DifferentialIncisionTile westTile =
        createDifferentialIncisionTile(parameters, westCenter, globalStrikePreference, 100.0);
    const DifferentialIncisionTile eastTile =
        createDifferentialIncisionTile(parameters, eastCenter, globalStrikePreference, 100.0);
    const auto configureSharedRegime = [&](TectonicStrainRegimeInput regime) noexcept {
        regime.crustMaterialOriginDirection = anchor;
        regime.elevationMeters = 100.0;
        regime.strikeCoherenceFraction = 0.85;
        regime.signedHorizontalConvergencePerSecond = 2.0e-15;
        regime.brittleDamageFraction = 0.65;
        return regime;
    };
    const StructuralFieldEvaluation westEvaluation =
        evaluateBrittleDiscontinuityField(configureSharedRegime(westTile.baseRegimeInput));
    const StructuralFieldEvaluation eastEvaluation =
        evaluateBrittleDiscontinuityField(configureSharedRegime(eastTile.baseRegimeInput));
    const double twoTileLatticeDiscrepancyMeters =
        glm::length(westEvaluation.totalMaterialDisplacementMeters - eastEvaluation.totalMaterialDisplacementMeters);

    if (!(lateralOutcropOffsetObserved && dikeSealedHydraulicBarrier && twoTileLatticeDiscrepancyMeters < 1.0e-9)) {
        std::printf("[MesoscaleIncision] FAIL: P2-1 lateral=%d dikeSeal=%d twoTileSeam=%.3e m\n",
                    lateralOutcropOffsetObserved ? 1 : 0, dikeSealedHydraulicBarrier ? 1 : 0,
                    twoTileLatticeDiscrepancyMeters);
        return false;
    }
    std::printf("[mesoscale-3d-coupling] lateralStrikeOffset=1 dikeSeal=1 twoTileLatticeSeam=%.3e m PASS\n",
                twoTileLatticeDiscrepancyMeters);
    return true;
}

} // namespace

bool verifyMesoscaleSignoriniCatchmentAndCoupling() {
    return verifySignoriniDrainAndCatchmentConservation() && verifyHorizontalSlipDikeBarrierAndTwoTileLatticeSeam();
}

} // namespace derivean::engine::test
