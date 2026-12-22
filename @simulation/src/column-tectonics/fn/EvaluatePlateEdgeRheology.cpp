#include "column-tectonics/fn/PlateVelocitySolverStages.hpp"

#include "column-fracture/constant/ColumnFractureConstants.hpp"
#include "column-tectonics/constant/ColumnTectonicsConstants.hpp"
#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "planet-columns/fn/DeterministicColumnChunks.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>

namespace derivean::simulation::columnTectonics::detail {

void evaluateStaticPlateEdgeRheology(const planetColumns::PlanetColumns& columns, double dryYieldStiffeningMultiplier,
                                     std::size_t adaptiveEdgeChunkSize, PlateVelocityWorkspace& workspace,
                                     core::WorkQueue* workQueue) {
    const auto& grid = *columns.grid;
    const std::size_t edgeCount = columns.edgeCount();
    const double gravity = columns.parameters.surfaceGravityMetersPerSecondSquared;

    // 2. Precompute per-edge static visco-plastic rheology properties (intact viscosity, Reuss shear-zone floor,
    //    damaged yield stress including Lenardic craton stiffening and dry-vs-wet hydration stiffening, and L-stable
    //    Kaus, Muhlhaus & May 2010 theta = 1.0 implicit GPE stabilization weights).
    workspace.edgeMeanSolid.resize(edgeCount);
    workspace.edgeMeanLithosphere.resize(edgeCount);
    workspace.edgeMeanBrittle.resize(edgeCount);
    workspace.edgeIntactViscosity.resize(edgeCount);
    workspace.edgeDamagedViscosity.resize(edgeCount);
    workspace.edgeFaultFloorViscosity.resize(edgeCount);
    workspace.edgeLogDamagedViscosity.resize(edgeCount);
    workspace.edgeLogFaultFloorViscosity.resize(edgeCount);
    workspace.edgeYieldStressPascals.resize(edgeCount);
    workspace.edgeSeedDamage.resize(edgeCount);
    workspace.edgeMaximumThickenedCrustWeight.resize(edgeCount);
    workspace.edgeMinimumThickenedCrustWeight.resize(edgeCount);
    workspace.edgeMeanGravitationalPotentialEnergyStiffness.resize(edgeCount);
    workspace.edgeMinimumGravitationalPotentialEnergyStiffness.resize(edgeCount);
    workspace.edgeSubductionTrenchContrast.resize(edgeCount);
    workspace.edgeGeometryFactor.resize(edgeCount);

    planetColumns::dispatchDeterministicChunks(
        edgeCount, adaptiveEdgeChunkSize, workQueue,
        [&](std::size_t, std::size_t beginEdge, std::size_t endEdge) noexcept {
            for (std::size_t edgeIndex = beginEdge; edgeIndex < endEdge; ++edgeIndex) {
                const auto& edge = grid.edges[edgeIndex];
                const std::uint32_t first = edge.firstCellIndex;
                const std::uint32_t second = edge.secondCellIndex;

                const double meanSolid =
                    0.5 * (workspace.cellSolidFraction[first] + workspace.cellSolidFraction[second]);
                const double meanLithosphere =
                    0.5 * (columns.lithosphereThicknessMeters[first] + columns.lithosphereThicknessMeters[second]);
                const double meanBrittle =
                    0.5 * (workspace.cellBrittleThickness[first] + workspace.cellBrittleThickness[second]);
                const double meanKeel =
                    0.5 * (columns.cratonicKeelThicknessMeters[first] + columns.cratonicKeelThicknessMeters[second]);
                const double meanFelsic =
                    0.5 * (columns.felsicThicknessMeters[first] + columns.felsicThicknessMeters[second]);

                const double cratonFactor = computeCratonViscosityFactor(meanKeel, meanFelsic);
                const double edgeFaultRatio = computeEdgeFaultViscosityRatio(edge.centerDistanceMeters);
                const double advectedPairDamage =
                    std::sqrt(std::max(0.0, columns.brittleDamage[first] * columns.brittleDamage[second]));
                const double seedDamage = std::clamp(std::max(columns.edgeDamage[edgeIndex], advectedPairDamage), 0.0,
                                                     columnFracture::maximumDamageValue);
                const double intactFraction = std::clamp(1.0 - seedDamage, 0.0, 1.0);

                const double intactViscosity = intactLithosphereViscosityPascalSeconds * cratonFactor;
                const double faultFloorViscosity = intactLithosphereViscosityPascalSeconds * edgeFaultRatio;
                const double damagedViscosity =
                    intactLithosphereViscosityPascalSeconds *
                    (intactFraction * intactFraction * (cratonFactor - edgeFaultRatio) + edgeFaultRatio);

                // Pressure-limited Byerlee/Tackley yield stress modulated by advected multi-octave fractal
                // lithospheric fabric (Turcotte 1989; Scholz 2002), unified dry-vs-wet planetary hydrothermal
                // stiffening (frozen, arid, or supercritical planets via ColumnHydration.hpp), Lenardic (2003)
                // intact-craton strengthening, and Lavier (2000) plastic strain-weakening damage degradation.
                const double meanOverburdenPascals =
                    0.5 * planetColumns::referenceMantleDensityKilogramsPerCubicMeter * gravity * meanBrittle;
                const double advectedFabric =
                    0.5 * (columns.lithosphereFabric[first] + columns.lithosphereFabric[second]);
                const double fractalStrengthFactor =
                    std::clamp(1.0 + fractalFabricYieldStrengthAmplitude * advectedFabric, 0.55, 1.55);
                const double baseYieldPascals =
                    (tectonicEffectiveYieldCohesionPascals +
                     tectonicEffectiveYieldSaturationPascals *
                         (meanOverburdenPascals /
                          (meanOverburdenPascals + tectonicEffectiveYieldOverburdenScalePascals))) *
                    fractalStrengthFactor * dryYieldStiffeningMultiplier;
                const double interiorKeel =
                    std::min(columns.cratonicKeelThicknessMeters[first], columns.cratonicKeelThicknessMeters[second]);
                const double keelFraction = interiorKeel / (interiorKeel + cratonicSutureKeelScaleMeters);
                const double cratonYieldMultiplier =
                    1.0 + cratonicYieldStiffeningFactor * (keelFraction * keelFraction) * intactFraction;

                const double yieldStressPascals =
                    (baseYieldPascals * cratonYieldMultiplier) * (1.0 - damageYieldWeakeningFraction * seedDamage);

                // Precompute mean and minimum Kaus (2010) crustal GPE stiffnesses and subduction-trench contrast:
                // outward-spreading thickened arcs/orogens receive mean stiffness stabilization while actively
                // converging continent-ocean subduction trenches drop to min stiffness/excess so continental stiffness
                // never leaks onto adjacent oceanic subduction zones.
                const double excessFirst =
                    std::max(0.0, columns.basaltThicknessMeters[first] - equilibriumRidgeBasaltThicknessMeters) +
                    columns.felsicThicknessMeters[first];
                const double excessSecond =
                    std::max(0.0, columns.basaltThicknessMeters[second] - equilibriumRidgeBasaltThicknessMeters) +
                    columns.felsicThicknessMeters[second];
                const double maximumExcessCrustMeters = std::max(excessFirst, excessSecond);
                const double minimumExcessCrustMeters = std::min(excessFirst, excessSecond);
                const double firstSlabLoad = columns.slabPullLoadKilogramsPerSquareMeter[first];
                const double secondSlabLoad = columns.slabPullLoadKilogramsPerSquareMeter[second];
                const double firstSlabWeight = firstSlabLoad > 0.0 ? (firstSlabLoad / (firstSlabLoad + 5.0e5)) : 0.0;
                const double secondSlabWeight =
                    secondSlabLoad > 0.0 ? (secondSlabLoad / (secondSlabLoad + 5.0e5)) : 0.0;
                const double firstExcessWeight =
                    excessFirst / (excessFirst + gpeStabilizationExcessCrustHalfScaleMeters);
                const double secondExcessWeight =
                    excessSecond / (excessSecond + gpeStabilizationExcessCrustHalfScaleMeters);

                workspace.edgeMeanSolid[edgeIndex] = meanSolid;
                workspace.edgeMeanLithosphere[edgeIndex] = meanLithosphere;
                workspace.edgeMeanBrittle[edgeIndex] = meanBrittle;
                workspace.edgeIntactViscosity[edgeIndex] = intactViscosity;
                workspace.edgeDamagedViscosity[edgeIndex] = damagedViscosity;
                workspace.edgeFaultFloorViscosity[edgeIndex] = faultFloorViscosity;
                workspace.edgeLogDamagedViscosity[edgeIndex] = std::log(std::max(damagedViscosity, 1.0));
                workspace.edgeLogFaultFloorViscosity[edgeIndex] = std::log(std::max(faultFloorViscosity, 1.0));
                workspace.edgeYieldStressPascals[edgeIndex] = yieldStressPascals;
                workspace.edgeSeedDamage[edgeIndex] = seedDamage;
                workspace.edgeMaximumThickenedCrustWeight[edgeIndex] =
                    maximumExcessCrustMeters / (maximumExcessCrustMeters + gpeStabilizationExcessCrustHalfScaleMeters);
                workspace.edgeMinimumThickenedCrustWeight[edgeIndex] =
                    minimumExcessCrustMeters / (minimumExcessCrustMeters + gpeStabilizationExcessCrustHalfScaleMeters);
                workspace.edgeMeanGravitationalPotentialEnergyStiffness[edgeIndex] =
                    0.5 * (workspace.columnGravitationalPotentialEnergyStiffness[first] +
                           workspace.columnGravitationalPotentialEnergyStiffness[second]);
                workspace.edgeMinimumGravitationalPotentialEnergyStiffness[edgeIndex] =
                    std::min(workspace.columnGravitationalPotentialEnergyStiffness[first],
                             workspace.columnGravitationalPotentialEnergyStiffness[second]);
                workspace.edgeSubductionTrenchContrast[edgeIndex] =
                    std::max(firstSlabWeight * secondExcessWeight, secondSlabWeight * firstExcessWeight);
                workspace.edgeGeometryFactor[edgeIndex] =
                    edge.edgeLengthMeters / std::max(edge.centerDistanceMeters, 1.0);
            }
        });
}

} // namespace derivean::simulation::columnTectonics::detail
