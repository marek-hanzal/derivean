#include "column-tectonics/fn/PlateVelocitySolverStages.hpp"

#include "column-tectonics/constant/ColumnTectonicsConstants.hpp"
#include "column-tectonics/fn/PlateRheologyMathBatch.hpp"
#include "column-tectonics/fn/PropagateBackArcWeakening.hpp"
#include "math/fn/Smoothstep.hpp"
#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "planet-columns/fn/ColumnEdgeDamage.hpp"
#include "planet-columns/fn/ColumnLithosphereGeometry.hpp"
#include "planet-columns/fn/CompactColumnGridGeometry.hpp"
#include "planet-columns/fn/DeterministicColumnChunks.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>

namespace derivean::simulation::columnTectonics::detail {

void evaluateStaticPlateEdgeRheology(const planetColumns::PlanetColumns& columns, double dryYieldStiffeningMultiplier,
                                     double planetMeanMantleTemperatureKelvin, std::size_t adaptiveEdgeChunkSize,
                                     PlateVelocityWorkspace& workspace, core::WorkQueue* workQueue) {
    const auto& grid = *columns.grid;
    const std::size_t edgeCount = columns.edgeCount();
    const double gravity = columns.parameters.surfaceGravityMetersPerSecondSquared;

    // 2. Precompute per-edge static visco-plastic rheology properties (intact viscosity, Reuss shear-zone floor,
    //    damaged yield stress including Lenardic craton stiffening and dry-vs-wet hydration stiffening, and L-stable
    //    Kaus, Muhlhaus & May 2010 theta = 1.0 implicit GPE stabilization weights) into one packed edge stream.
    workspace.staticEdgeRheology.resize(edgeCount);
    const auto compactGeometry = planetColumns::acquireCompactColumnGridGeometry(grid);
    const bool hasAnyActiveBackArc =
        propagateOverridingBackArcWeakening(columns, *compactGeometry, workspace, workQueue);
    const double* cellBackArcWeakeningPointer = hasAnyActiveBackArc ? workspace.cellBackArcWeakening.data() : nullptr;
    const auto* edgeMetricsPointer = compactGeometry->edgeMetrics.data();
    auto* staticEdgePointer = workspace.staticEdgeRheology.data();
    const double* solidFractionPointer = workspace.cellSolidFraction.data();
    const double* brittleThicknessPointer = workspace.cellBrittleThickness.data();
    const std::uint32_t cellCount = columns.columnCount();
    const double* columnGravitationalPotentialEnergyStiffnessPointer =
        workspace.columnGravitationalPotentialEnergyStiffness.data();
    const bool hasCrustalPotentialData = workspace.columnCrustAndLidGravitationalPotentialEnergy.size() == cellCount &&
                                         workspace.columnContinentalSupport.size() == cellCount;
    const double* crustAndLidPotentialPointer =
        hasCrustalPotentialData ? workspace.columnCrustAndLidGravitationalPotentialEnergy.data() : nullptr;
    const double* continentalSupportPointer =
        hasCrustalPotentialData ? workspace.columnContinentalSupport.data() : nullptr;

    planetColumns::dispatchDeterministicChunks(
        edgeCount, adaptiveEdgeChunkSize, workQueue,
        [&](std::size_t, std::size_t beginEdge, std::size_t endEdge) noexcept {
            constexpr std::size_t tileCapacity = 64U;
            std::array<double, tileCapacity> damagedViscosityBatch{};
            std::array<double, tileCapacity> faultFloorViscosityBatch{};
            std::array<double, tileCapacity> logDamagedBatch{};
            std::array<double, tileCapacity> logFaultFloorBatch{};

            for (std::size_t tileBegin = beginEdge; tileBegin < endEdge; tileBegin += tileCapacity) {
                const std::size_t tileEnd = std::min(tileBegin + tileCapacity, endEdge);
                const std::size_t tileCount = tileEnd - tileBegin;
                for (std::size_t localIndex = 0U; localIndex < tileCount; ++localIndex) {
                    const std::size_t edgeIndex = tileBegin + localIndex;
                    const auto& edgeMetrics = edgeMetricsPointer[edgeIndex];
                    const std::uint32_t first = edgeMetrics.firstCellIndex;
                    const std::uint32_t second = edgeMetrics.secondCellIndex;

                    const auto firstGeometry = planetColumns::computeColumnLithosphereGeometry(columns, first);
                    const auto secondGeometry = planetColumns::computeColumnLithosphereGeometry(columns, second);
                    const double meanSolid = 0.5 * (solidFractionPointer[first] + solidFractionPointer[second]);
                    const double meanLithosphere = 0.5 * (firstGeometry.thermalLithosphereThicknessMeters +
                                                          secondGeometry.thermalLithosphereThicknessMeters);
                    const double meanBrittle = 0.5 * (brittleThicknessPointer[first] + brittleThicknessPointer[second]);
                    const double meanKeel = 0.5 * (firstGeometry.effectiveSubMohoKeelThicknessMeters +
                                                   secondGeometry.effectiveSubMohoKeelThicknessMeters);
                    const double meanFelsic =
                        0.5 * (columns.felsicThicknessMeters[first] + columns.felsicThicknessMeters[second]);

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
                    const double firstSlabWeight =
                        firstSlabLoad > 0.0 ? (firstSlabLoad / (firstSlabLoad + 5.0e5)) : 0.0;
                    const double secondSlabWeight =
                        secondSlabLoad > 0.0 ? (secondSlabLoad / (secondSlabLoad + 5.0e5)) : 0.0;
                    const double firstExcessWeight =
                        excessFirst / (excessFirst + gpeStabilizationExcessCrustHalfScaleMeters);
                    const double secondExcessWeight =
                        excessSecond / (excessSecond + gpeStabilizationExcessCrustHalfScaleMeters);
                    const double subductionTrenchContrast =
                        std::max(firstSlabWeight * secondExcessWeight, secondSlabWeight * firstExcessWeight);

                    // Thermal/magma-assisted plume weakening (Buck 2004, 2006; Buiter & Torsvik 2014; Coltice et al.
                    // 2007) and overriding subduction back-arc softening: cold craton interiors retain full rigid
                    // stiffening while warmed sub-continental mantle anomalies (+45..+135 K) and active continental arc
                    // back-arcs soften cleanly.
                    const double meanMantleTemperatureKelvin =
                        0.5 * (columns.mantleTemperatureKelvin[first] + columns.mantleTemperatureKelvin[second]);
                    const double mantleExcessKelvin =
                        std::max(0.0, meanMantleTemperatureKelvin - planetMeanMantleTemperatureKelvin);
                    const double thermalWeakeningFraction =
                        math::evaluateSmoothStep(plumeThermalWeakeningStartExcessKelvin,
                                                 plumeThermalWeakeningFullExcessKelvin, mantleExcessKelvin);
                    const double thermalCratonRetention =
                        1.0 - plumeCratonStiffeningWeakeningFraction * thermalWeakeningFraction;
                    const double overridingEdgeBackArcWeakening =
                        (cellBackArcWeakeningPointer != nullptr)
                            ? (0.5 * (cellBackArcWeakeningPointer[first] + cellBackArcWeakeningPointer[second]))
                            : 0.0;
                    const double effectiveBackArcWeakening =
                        std::max(subductionTrenchContrast, overridingEdgeBackArcWeakening);
                    const double backArcCratonRetention =
                        1.0 - backArcCratonStiffeningWeakeningFraction * effectiveBackArcWeakening;
                    const double cratonStiffeningRetention = thermalCratonRetention * backArcCratonRetention;
                    const double magmaAssistedYieldFactor =
                        (1.0 - plumeMagmaAssistedYieldReductionFraction * thermalWeakeningFraction) *
                        (1.0 - backArcHydrousYieldReductionFraction * overridingEdgeBackArcWeakening);

                    const double rawCratonFactor = computeCratonViscosityFactor(meanKeel, meanFelsic);
                    const double cratonFactor = 1.0 + cratonStiffeningRetention * (rawCratonFactor - 1.0);
                    const double interiorKeel = std::min(firstGeometry.effectiveSubMohoKeelThicknessMeters,
                                                         secondGeometry.effectiveSubMohoKeelThicknessMeters);
                    const double edgeFaultRatio = computeEdgeFaultViscosityRatio(edgeMetrics.centerDistanceMeters);
                    const double seedDamage = planetColumns::evaluatePairEdgeDamage(columns.brittleDamage[first],
                                                                                    columns.brittleDamage[second]);
                    const double intactFraction = std::clamp(1.0 - seedDamage, 0.0, 1.0);

                    const double intactViscosity = intactLithosphereViscosityPascalSeconds * cratonFactor;
                    const double faultFloorViscosity = intactLithosphereViscosityPascalSeconds * edgeFaultRatio;
                    const double damagedViscosity =
                        intactLithosphereViscosityPascalSeconds *
                        (intactFraction * intactFraction * (cratonFactor - edgeFaultRatio) + edgeFaultRatio);
                    damagedViscosityBatch[localIndex] = std::max(damagedViscosity, 1.0);
                    faultFloorViscosityBatch[localIndex] = std::max(faultFloorViscosity, 1.0);

                    // Pressure-limited Byerlee/Tackley yield stress modulated by advected multi-octave fractal
                    // lithospheric fabric (Turcotte 1989; Scholz 2002), unified dry-vs-wet planetary hydrothermal
                    // stiffening, thermally/back-arc-modulated Lenardic (2003) craton strengthening, Buck (2004, 2006)
                    // magma-assisted yield reduction, and Lavier (2000) damage weakening.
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
                    // Preserve full craton-interior stiffening while lending partial dry-keel yield protection to
                    // craton margins (Lenardic, Moresi & Muhlhaus 2003); active plumes and back-arcs still weaken via
                    // cratonStiffeningRetention so continental rifting and marginal trenches initiate cleanly.
                    const double effectiveYieldKeel = 0.75 * interiorKeel + 0.25 * meanKeel;
                    const double keelFraction =
                        effectiveYieldKeel / (effectiveYieldKeel + cratonicSutureKeelScaleMeters);
                    const double cratonYieldMultiplier = 1.0 + cratonStiffeningRetention *
                                                                   cratonicYieldStiffeningFactor *
                                                                   (keelFraction * keelFraction) * intactFraction;
                    const double yieldStressPascals = (baseYieldPascals * cratonYieldMultiplier) *
                                                      magmaAssistedYieldFactor *
                                                      (1.0 - damageYieldWeakeningFraction * seedDamage);

                    const double maximumThickenedCrustWeight =
                        maximumExcessCrustMeters /
                        (maximumExcessCrustMeters + gpeStabilizationExcessCrustHalfScaleMeters);
                    const double minimumThickenedCrustWeight =
                        minimumExcessCrustMeters /
                        (minimumExcessCrustMeters + gpeStabilizationExcessCrustHalfScaleMeters);
                    const double meanGravitationalPotentialEnergyStiffness =
                        0.5 * (columnGravitationalPotentialEnergyStiffnessPointer[first] +
                               columnGravitationalPotentialEnergyStiffnessPointer[second]);
                    const double minimumGravitationalPotentialEnergyStiffness =
                        std::min(columnGravitationalPotentialEnergyStiffnessPointer[first],
                                 columnGravitationalPotentialEnergyStiffnessPointer[second]);
                    const double effectiveCrustAndLidDelta =
                        hasCrustalPotentialData
                            ? computeEffectiveCrustAndLidPotentialDeltaNewtonsPerMeter(
                                  crustAndLidPotentialPointer[first], crustAndLidPotentialPointer[second],
                                  continentalSupportPointer[first], continentalSupportPointer[second])
                            : 0.0;
                    const double unsupportedGravitationalPotentialEnergyContrastRatio =
                        meanGravitationalPotentialEnergyStiffness > 1.0
                            ? (std::abs(effectiveCrustAndLidDelta) / meanGravitationalPotentialEnergyStiffness)
                            : 0.0;
                    const double unsupportedGravitationalPotentialEnergyCollapseWeight =
                        math::evaluateSmoothStep(unsupportedGravitationalPotentialEnergyCollapseStartRatio,
                                                 unsupportedGravitationalPotentialEnergyCollapseFullRatio,
                                                 unsupportedGravitationalPotentialEnergyContrastRatio);

                    staticEdgePointer[edgeIndex] = StaticPlateEdgeRheology{
                        .meanSolid = meanSolid,
                        .twoMeanSolid = 2.0 * meanSolid,
                        .fourMeanSolidLithosphere = 4.0 * meanSolid * meanLithosphere,
                        .solidYieldGate = computeSolidYieldGate(meanSolid),
                        .meanBrittleThicknessMeters = meanBrittle,
                        .inverseIntactViscosity = 1.0 / std::max(intactViscosity, 1.0),
                        .inverseDamagedViscosity = 1.0 / std::max(damagedViscosity, 1.0),
                        .damagedViscosityPascalSeconds = damagedViscosity,
                        .faultFloorViscosityPascalSeconds = faultFloorViscosity,
                        .logDamagedViscosity = 0.0,
                        .logFaultFloorViscosity = 0.0,
                        .yieldStressPascals = yieldStressPascals,
                        .seedDamage = seedDamage,
                        .maximumStabilizationViscosityMeters = 2.0 * intactViscosity * meanSolid * meanLithosphere,
                        .maximumThickenedCrustWeight = maximumThickenedCrustWeight,
                        .deltaThickenedCrustWeight = minimumThickenedCrustWeight - maximumThickenedCrustWeight,
                        .meanGravitationalPotentialEnergyStiffness = meanGravitationalPotentialEnergyStiffness,
                        .deltaGravitationalPotentialEnergyStiffness =
                            minimumGravitationalPotentialEnergyStiffness - meanGravitationalPotentialEnergyStiffness,
                        .unsupportedGravitationalPotentialEnergyCollapseWeight =
                            unsupportedGravitationalPotentialEnergyCollapseWeight,
                        .subductionTrenchContrast = subductionTrenchContrast,
                        .geometryFactor = edgeMetrics.edgeLengthOverCenterDistance,
                    };
                }

                evaluateNaturalLogBatchHighway(damagedViscosityBatch.data(), logDamagedBatch.data(), tileCount);
                evaluateNaturalLogBatchHighway(faultFloorViscosityBatch.data(), logFaultFloorBatch.data(), tileCount);
                for (std::size_t localIndex = 0U; localIndex < tileCount; ++localIndex) {
                    staticEdgePointer[tileBegin + localIndex].logDamagedViscosity = logDamagedBatch[localIndex];
                    staticEdgePointer[tileBegin + localIndex].logFaultFloorViscosity = logFaultFloorBatch[localIndex];
                }
            }
        });
}

} // namespace derivean::simulation::columnTectonics::detail
