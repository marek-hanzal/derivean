// Cohesive continuous asymmetric subduction & offset arc magmatism kernel (~1500 lines): evaluates pre-eclogite EOS
// column buoyancy (Cloos 1993), frame-invariant symmetric tangent strain-rate obliquity, mesh-independent physical
// trench-width convergence localization, dt-invariant 1x physical convergent flux separated from diagnostic counters,
// explicit separation of dense-species / total-volume / exposed-surface-area subduction fractions, grid-resolved
// coherence-gated offset arc magmatism (Stern 2002; Clift & Vannucchi 2004; Tatsumi 2005), conservative Sinkhorn 3D
// mantle subduction recycling, H_lith-based igneous damage annealing (Bercovici & Ricard 2014), always-overwritten
// cancellation-safe trench slab-pull memory (Forsyth & Uyeda 1975), and flux-tied physical flexural trench deflection
// smoothed over L_flex ~ 100 km with exact 1T == NT bitwise determinism.
#include "crustal-surface/fn/ApplyConvergentSubductionAndArcs.hpp"

#include "chronology/constant/JulianTime.hpp"
#include "crustal-surface/constant/CratonicKeelConstants.hpp"
#include "crustal-surface/fn/ColumnRecycledCrustAggregation.hpp"
#include "crustal-surface/fn/ComputeCellSymmetricStrainRateTensors.hpp"
#include "crustal-surface/fn/SmoothVoronoiScalarField.hpp"
#include "crustal-surface/fn/StratigraphyMultiSpeciesInventory.hpp"
#include "crustal-surface/fn/TransportCrustalProvenance.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "thermodynamics/constant/ComponentKeys.hpp"
#include "thermodynamics/fn/HydrousSolidusDepression.hpp"
#include "thermodynamics/fn/MaterialEvaluation.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"
#include "voronoi-sphere/location/fn/LocateDelaunayCell.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <vector>

namespace derivean::simulation::crustalSurface {
namespace {

constexpr std::size_t subductionChunkSize = 2048U;
// Cloos (1993) pre-eclogite lithospheric buoyancy transition scale [kg/m^2] and asymmetric polarity transition width.
constexpr double subductabilityBuoyancyScaleKilogramsPerSquareMeter = 1.5e6;
constexpr double polarityBuoyancyScaleKilogramsPerSquareMeter = 0.8e6;
// Stern (2002): mesh-independent physical subduction trench localization reference convergence velocity (~1.5 mm/yr)
// across the physical trench flexural boundary width L_flex = 100 km (independent of Voronoi cell spacing dx).
constexpr double minimumRuptureClosingSpeedMetersPerSecond = 4.75e-11;
constexpr double physicalTrenchBoundaryWidthMeters = 100000.0;
constexpr double referenceSubductionStrainRatePerSecond =
    minimumRuptureClosingSpeedMetersPerSecond / physicalTrenchBoundaryWidthMeters;
constexpr double baselineOceanicCrustFloorMeters = 1200.0;
// Stern (2002), Clift & Vannucchi (2004), & Tatsumi (2005): active oceanic subduction returns ~22% of subducted crust
// mass via mantle-wedge flux melting into nascent island arcs, tapering smoothly to ~10% on mature 36-62 km
// continental margins due to mantle-wedge pinching and forearc subduction erosion; felsic differentiation follows EOS
// metadata cleanly while the remaining (1 - effectiveArcMagmatismFraction) returns conservatively to the 3D mantle.
constexpr double nascentArcMagmatismMassFraction = 0.22;
constexpr double matureContinentalArcMagmatismMassFraction = 0.10;
constexpr double maximumHydrousArcMagmatismMassFraction = 0.45;
// Schmidt & Poli (1998, EPSL 163, 361-379): subarc slab dehydration (1-4 GPa) releases ~65% of subducted bound
// H2O into the overlying mantle wedge while ~35% remains in deep high-pressure hydrous phases recycled to K-2.
constexpr double slabSubarcDehydrationReleaseFraction = 0.65;
constexpr double referenceMantleWedgeFluxPressurePascals = 2.0e9;
constexpr double mantleWedgePinchOnsetBuoyantThicknessMeters = 36000.0;
constexpr double mantleWedgePinchMatureBuoyantThicknessMeters = 62000.0;
constexpr double arcTrenchGapMeters = 180000.0;
constexpr double minimumArcBeltGaussianSigmaMeters = 75000.0;
constexpr double arcCoherenceSaturationThreshold = 0.35;
constexpr std::size_t maximumArcFootprintCells = 32U;
// Turcotte & Schubert (2014, §3.16) / Stern (2002): flux-tied flexural slab-bending trench deflection amplitude [m],
// resolution-invariant subducted mass-flux scale [kg/(m*s)], and physical flexural length scale L_flex = 100 km.
constexpr double maximumTrenchFlexuralDrawdownMeters = 5000.0;
constexpr double referenceSubductedMassFluxPerUnitTrenchLength = 8.0e-3;
constexpr double referenceSlabNegativeBuoyancyKilogramsPerSquareMeter = 2.0e6;
constexpr double trenchFlexuralLengthScaleMeters = 100000.0;
// Forsyth & Uyeda (1975) / Turcotte & Schubert (2014 Ch. 6): upper-mantle slab recycling timescale (~20 Myr) and
// transition-zone maximum hanging slab length (660 km).
constexpr double slabRecyclingTimescaleSeconds = 20.0e6 * chronology::secondsPerJulianYear;
constexpr double maximumHangingSlabLengthMeters = 660000.0;
constexpr double referenceHangingSlabNegativeBuoyancyKilogramsPerSquareMeter = 5.0e6;
// Physical convergent-boundary localization gates (timestep-invariant rates): suppress sub-millimeter-per-year
// solver residual noise from smearing trenches, volcanic arcs, and trace slab pull across rigid plate interiors.
constexpr double minimumActiveSubductionThicknessRateMetersPerSecond = 1.0 / (1.0e6 * chronology::secondsPerJulianYear);
constexpr double minimumActiveArcEmplacementRateMetersPerSecond = 0.1 / (1.0e6 * chronology::secondsPerJulianYear);
// Pure numerical float32 underflow floor [kg/m^2] for slab negative buoyancy memory; small positive pulses (e.g.
// 600 + 600 kg/m^2 across split substeps) accumulate additively without premature zeroing while opposite-sign
// cancellations also enforce a relative 1e-5 float32 noise floor (Astra S1).
constexpr double minimumActiveSlabNegativeBuoyancyKilogramsPerSquareMeter = 1.0e-3;
constexpr double slabCancellationRelativeFloor = 1.0e-5;

struct PendingArcDeposit {
    std::uint32_t targetCellIndex = 0U;
    std::uint8_t targetLayerSlot = 0U;
    std::uint8_t speciesKey = 0U;
    double volumeCubicMeters = 0.0;
};

struct PendingArcWaterDeposit {
    std::uint32_t targetCellIndex = 0U;
    double waterMassKilograms = 0.0;
};

struct CompactArcSpeciesDeposit {
    std::uint8_t speciesKey = 0U;
    double volumeCubicMeters = 0.0;
};

struct CellArcMassRecord {
    std::uint32_t cellIndex = 0U;
    double massKilograms = 0.0;
};

template <typename Callback>
void dispatchSubductionChunks(std::size_t count, core::WorkQueue* workQueue, Callback&& callback) {
    const std::size_t chunkCount = std::max<std::size_t>(1U, (count + subductionChunkSize - 1U) / subductionChunkSize);
    if (workQueue != nullptr && chunkCount >= 2U) {
        workQueue->runBatch(chunkCount, [&](std::size_t chunkIndex) {
            const std::size_t begin = chunkIndex * subductionChunkSize;
            const std::size_t end = std::min(begin + subductionChunkSize, count);
            callback(chunkIndex, begin, end);
        });
    } else {
        for (std::size_t chunkIndex = 0U; chunkIndex < chunkCount; ++chunkIndex) {
            const std::size_t begin = chunkIndex * subductionChunkSize;
            const std::size_t end = std::min(begin + subductionChunkSize, count);
            callback(chunkIndex, begin, end);
        }
    }
}

// Builds a normalized grid-resolved isotropic Gaussian arc-belt footprint (sigma = max(75 km, 1.0 * dx)) around the
// continuous coherence-gated overriding-plate arc point so arcs are 100-200 km wide with zero polka-dot beading and
// exact volume/mass conservation (sum of weights == 1.0).
std::size_t buildArcBeltFootprint(const world::voronoiSphere::VoronoiSphereGrid& surfaceGrid, double planetRadiusMeters,
                                  double arcGaussianSigmaMeters, const core::Vector3Double& trenchDirection,
                                  const core::Vector3Double& unitSlabDirection, double offsetDistanceMeters,
                                  double coherenceScale, const core::Vector3Double& arcPointDirection,
                                  const std::array<std::uint32_t, 3>& targetVertices,
                                  std::array<std::uint32_t, maximumArcFootprintCells>& footprintCellsOut,
                                  std::array<double, maximumArcFootprintCells>& footprintWeightsOut) noexcept {
    const double inverseTwoSigmaSquared = 0.5 / std::max(arcGaussianSigmaMeters * arcGaussianSigmaMeters, 1.0);
    std::size_t footprintCount = 0U;
    const auto addCandidateCell = [&](std::uint32_t cellIndex) noexcept {
        for (std::size_t slot = 0U; slot < footprintCount; ++slot) {
            if (footprintCellsOut[slot] == cellIndex) {
                return;
            }
        }
        if (footprintCount < maximumArcFootprintCells) {
            footprintCellsOut[footprintCount++] = cellIndex;
        }
    };

    for (std::size_t corner = 0U; corner < 3U; ++corner) {
        const std::uint32_t vertexCell = targetVertices[corner];
        addCandidateCell(vertexCell);
        const std::uint8_t neighborCount = surfaceGrid.cellPolygonVertexCounts[vertexCell];
        for (std::uint8_t neighborSlot = 0U; neighborSlot < neighborCount; ++neighborSlot) {
            addCandidateCell(surfaceGrid.cellNeighborIndices[vertexCell][neighborSlot]);
        }
    }

    const bool applyOverridingHalfSpace = coherenceScale > 0.0 && offsetDistanceMeters > 1.0;
    const double halfGapRampMeters = std::max(0.5 * offsetDistanceMeters, 1.0);
    std::array<double, maximumArcFootprintCells> isotropicWeights{};
    world::CompensatedSum weightedSum{};
    world::CompensatedSum isotropicSum{};

    for (std::size_t slot = 0U; slot < footprintCount; ++slot) {
        const std::uint32_t cellIndex = footprintCellsOut[slot];
        const auto& cellDirection = surfaceGrid.cellDirections[cellIndex];
        const double cellSolidAngle = surfaceGrid.cellSolidAnglesSteradians[cellIndex];
        const core::Vector3Double chord = core::subtractVectors(cellDirection, arcPointDirection);
        const double chordDistanceMeters = planetRadiusMeters * core::computeVectorLength(chord);
        const double exponent = -(chordDistanceMeters * chordDistanceMeters) * inverseTwoSigmaSquared;
        const double gaussianKernel = (exponent > -30.0) ? std::exp(exponent) : 0.0;
        const double baseWeight = cellSolidAngle * gaussianKernel;
        isotropicWeights[slot] = baseWeight;
        world::accumulate(isotropicSum, baseWeight);

        double directionalWeight = 1.0;
        if (applyOverridingHalfSpace) {
            const core::Vector3Double fromTrench = core::subtractVectors(cellDirection, trenchDirection);
            const double inlandDistanceMeters =
                planetRadiusMeters * core::computeDotProduct(fromTrench, unitSlabDirection);
            const double overridingFactor = std::clamp(inlandDistanceMeters / halfGapRampMeters, 0.0, 1.0);
            directionalWeight = 1.0 + coherenceScale * (overridingFactor - 1.0);
        }
        const double finalWeight = baseWeight * directionalWeight;
        footprintWeightsOut[slot] = finalWeight;
        world::accumulate(weightedSum, finalWeight);
    }

    double totalWeight = world::combined(weightedSum);
    if (!(totalWeight > 0.0)) {
        totalWeight = world::combined(isotropicSum);
        for (std::size_t slot = 0U; slot < footprintCount; ++slot) {
            footprintWeightsOut[slot] = isotropicWeights[slot];
        }
    }
    if (totalWeight > 0.0) {
        const double inverseTotalWeight = 1.0 / totalWeight;
        for (std::size_t slot = 0U; slot < footprintCount; ++slot) {
            footprintWeightsOut[slot] *= inverseTotalWeight;
        }
    }
    return footprintCount;
}

// Resolves EOS-driven arc partial-melt differentiation products conserving exact species mass (upperMass + lowerMass ==
// arcMassKilograms). Zero species-name checks or magic boost factors: follows
// equation.partialMeltDifferentiationFraction.
void emitConservedArcProducts(const SpeciesPropertyLookup& lookup, std::uint8_t parentSpeciesKey,
                              double arcMassKilograms, double ambientMantleDensity,
                              std::span<const std::uint32_t> targetCells, std::span<const double> targetWeights,
                              std::vector<PendingArcDeposit>& depositsOut, world::CompensatedSum& arcVolumeOut,
                              world::CompensatedSum& arcMassOut, double* lowerArcMassOut = nullptr,
                              double* upperArcMassOut = nullptr) {
    if (!(arcMassKilograms > 0.0) || parentSpeciesKey == 0U || parentSpeciesKey >= maximumIndexedSpeciesKey) {
        return;
    }
    const auto* parentEquation = lookup.equations[parentSpeciesKey];
    std::uint8_t upperProductKey = 0U;
    double upperProductMass = 0.0;
    std::uint8_t lowerProductKey = parentSpeciesKey;
    double lowerProductMass = arcMassKilograms;

    if (parentEquation != nullptr && parentEquation->partialMeltProductComponent > 0U &&
        parentEquation->partialMeltProductComponent < maximumIndexedSpeciesKey &&
        lookup.equations[parentEquation->partialMeltProductComponent] != nullptr) {
        const auto firstProductKey = static_cast<std::uint8_t>(parentEquation->partialMeltProductComponent);
        const double firstFraction = std::clamp(parentEquation->partialMeltDifferentiationFraction, 0.0, 0.85);
        if (isSpeciesBuoyantEndmember(lookup, firstProductKey, ambientMantleDensity)) {
            upperProductKey = firstProductKey;
            upperProductMass = firstFraction * arcMassKilograms;
            lowerProductKey = parentSpeciesKey;
            lowerProductMass = (1.0 - firstFraction) * arcMassKilograms;
        } else {
            lowerProductKey = firstProductKey;
            lowerProductMass = arcMassKilograms;
            const auto* firstProductEquation = lookup.equations[firstProductKey];
            if (firstProductEquation != nullptr && firstProductEquation->partialMeltProductComponent > 0U &&
                firstProductEquation->partialMeltProductComponent < maximumIndexedSpeciesKey &&
                lookup.equations[firstProductEquation->partialMeltProductComponent] != nullptr) {
                const auto secondProductKey =
                    static_cast<std::uint8_t>(firstProductEquation->partialMeltProductComponent);
                if (isSpeciesBuoyantEndmember(lookup, secondProductKey, ambientMantleDensity)) {
                    const double secondFraction =
                        std::clamp(firstFraction * firstProductEquation->partialMeltDifferentiationFraction, 0.0, 0.85);
                    upperProductKey = secondProductKey;
                    upperProductMass = secondFraction * arcMassKilograms;
                    lowerProductMass = (1.0 - secondFraction) * arcMassKilograms;
                }
            }
        }
    }

    if (lowerArcMassOut != nullptr && lowerProductKey != 0U && lowerProductMass > 0.0) {
        *lowerArcMassOut += lowerProductMass;
    }
    if (upperArcMassOut != nullptr && upperProductKey != 0U && upperProductMass > 0.0) {
        *upperArcMassOut += upperProductMass;
    }

    const auto emitLayerDeposit = [&](std::uint32_t targetLayer, std::uint8_t speciesKey, double massKilograms) {
        if (!(massKilograms > 0.0) || speciesKey == 0U) {
            return;
        }
        const double density = std::max(speciesReferenceDensity(lookup, speciesKey), 1.0);
        const double totalVolume = massKilograms / density;
        const std::uint8_t targetLayerSlot = (targetLayer == upperCrustLayerIndex) ? 1U : 0U;
        world::accumulate(arcVolumeOut, totalVolume);
        world::accumulate(arcMassOut, massKilograms);
        for (std::size_t slot = 0U; slot < targetCells.size(); ++slot) {
            const double weight = targetWeights[slot];
            if (weight > 0.0) {
                depositsOut.push_back(PendingArcDeposit{
                    .targetCellIndex = targetCells[slot],
                    .targetLayerSlot = targetLayerSlot,
                    .speciesKey = speciesKey,
                    .volumeCubicMeters = weight * totalVolume,
                });
            }
        }
    };

    emitLayerDeposit(upperCrustLayerIndex, upperProductKey, upperProductMass);
    emitLayerDeposit(lowerCrustLayerIndex, lowerProductKey, lowerProductMass);
}

void computeArcFluxAreaFractions(const world::voronoiSphere::VoronoiSphereGrid& surfaceGrid,
                                 std::vector<CellArcMassRecord>& arcCellMassRecords, double totalArcMassKilograms,
                                 double& fiftyPercentAreaFractionOut, double& ninetyPercentAreaFractionOut) {
    fiftyPercentAreaFractionOut = 0.0;
    ninetyPercentAreaFractionOut = 0.0;
    if (arcCellMassRecords.empty() || !(totalArcMassKilograms > 0.0)) {
        return;
    }
    world::CompensatedSum totalSolidAngleSum{};
    for (double solidAngle : surfaceGrid.cellSolidAnglesSteradians) {
        world::accumulate(totalSolidAngleSum, solidAngle);
    }
    const double totalSolidAngle = world::combined(totalSolidAngleSum);
    if (!(totalSolidAngle > 0.0)) {
        return;
    }

    std::ranges::sort(arcCellMassRecords, [&](const CellArcMassRecord& left, const CellArcMassRecord& right) noexcept {
        const double leftDensity =
            left.massKilograms / std::max(surfaceGrid.cellSolidAnglesSteradians[left.cellIndex], 1.0e-30);
        const double rightDensity =
            right.massKilograms / std::max(surfaceGrid.cellSolidAnglesSteradians[right.cellIndex], 1.0e-30);
        if (leftDensity != rightDensity) {
            return leftDensity > rightDensity;
        }
        return left.cellIndex < right.cellIndex;
    });

    const double targetFifty = 0.50 * totalArcMassKilograms;
    const double targetNinety = 0.90 * totalArcMassKilograms;
    double cumulativeMass = 0.0;
    double cumulativeSolidAngle = 0.0;
    bool recordedFifty = false;
    bool recordedNinety = false;
    for (const auto& record : arcCellMassRecords) {
        const double solidAngle = surfaceGrid.cellSolidAnglesSteradians[record.cellIndex];
        const double nextMass = cumulativeMass + record.massKilograms;
        if (!recordedFifty && nextMass >= targetFifty && record.massKilograms > 0.0) {
            const double fraction = std::clamp((targetFifty - cumulativeMass) / record.massKilograms, 0.0, 1.0);
            fiftyPercentAreaFractionOut =
                std::clamp((cumulativeSolidAngle + fraction * solidAngle) / totalSolidAngle, 0.0, 1.0);
            recordedFifty = true;
        }
        if (!recordedNinety && nextMass >= targetNinety && record.massKilograms > 0.0) {
            const double fraction = std::clamp((targetNinety - cumulativeMass) / record.massKilograms, 0.0, 1.0);
            ninetyPercentAreaFractionOut =
                std::clamp((cumulativeSolidAngle + fraction * solidAngle) / totalSolidAngle, 0.0, 1.0);
            recordedNinety = true;
            break;
        }
        cumulativeMass = nextMass;
        cumulativeSolidAngle += solidAngle;
    }
    if (!recordedFifty) {
        fiftyPercentAreaFractionOut = std::clamp(cumulativeSolidAngle / totalSolidAngle, 0.0, 1.0);
    }
    if (!recordedNinety) {
        ninetyPercentAreaFractionOut = std::clamp(cumulativeSolidAngle / totalSolidAngle, 0.0, 1.0);
    }
}

} // namespace

ConvergentSubductionSummary applyConvergentSubductionAndArcMagmatism(
    const world::voronoiSphere::VoronoiSphereGrid& surfaceGrid, const SpeciesPropertyLookup& lookup,
    const StratigraphyEvolutionInputs& inputs, double durationSeconds, CrustalSurfaceState& stateInOut,
    std::vector<double>* trenchFlexuralDrawdownMetersOut, core::WorkQueue* workQueue,
    std::vector<double>* cellRecycledSlabThermalDeficitJoulesOut,
    const sphericalMultigrid::MantleToSurfaceGridMapping* mapping, std::vector<float>* cellSubductedCrustFractionOut,
    SubductionCellFractionDiagnostics* cellFractionDiagnosticsOut) {
    ConvergentSubductionSummary summary{};
    const std::uint32_t cellCount = surfaceGrid.totalCellCount;
    if (trenchFlexuralDrawdownMetersOut != nullptr) {
        trenchFlexuralDrawdownMetersOut->assign(cellCount, 0.0);
    }
    if (cellRecycledSlabThermalDeficitJoulesOut != nullptr) {
        cellRecycledSlabThermalDeficitJoulesOut->assign(cellCount, 0.0);
    }
    if (cellSubductedCrustFractionOut != nullptr) {
        cellSubductedCrustFractionOut->assign(cellCount, 0.0F);
    }
    if (cellFractionDiagnosticsOut != nullptr) {
        cellFractionDiagnosticsOut->denseSubductedFraction.assign(cellCount, 0.0F);
        cellFractionDiagnosticsOut->volumeSubductedFraction.assign(cellCount, 0.0F);
        cellFractionDiagnosticsOut->surfaceAreaConsumedFraction.assign(cellCount, 0.0F);
    }
    const bool hasDoubleVelocityOverride = inputs.plateVelocityEastMetersPerSecondOverride.size() == cellCount &&
                                           inputs.plateVelocityNorthMetersPerSecondOverride.size() == cellCount;
    if (!(durationSeconds > 0.0) || cellCount <= 1U ||
        inputs.upperMantleDensityKilogramsPerCubicMeter.size() != cellCount ||
        (!hasDoubleVelocityOverride && (stateInOut.plateVelocityEastMetersPerSecond.size() != cellCount ||
                                        stateInOut.plateVelocityNorthMetersPerSecond.size() != cellCount))) {
        return summary;
    }

    const double planetRadiusMeters = std::max(stateInOut.planetRadiusMeters, 1.0);
    const double radiusSquared = planetRadiusMeters * planetRadiusMeters;
    const double meanCellSpacingMeters =
        planetRadiusMeters * std::sqrt((4.0 * 3.14159265358979323846) / static_cast<double>(cellCount));
    const double effectiveArcGapMeters = std::max(arcTrenchGapMeters, 1.05 * meanCellSpacingMeters);
    const double arcGaussianSigmaMeters = std::max(minimumArcBeltGaussianSigmaMeters, 1.0 * meanCellSpacingMeters);
    const double slabDecayFactor = std::exp(-std::min(durationSeconds / slabRecyclingTimescaleSeconds, 60.0));
    const double maximumSlabNegativeBuoyancyPerArea =
        (maximumHangingSlabLengthMeters / std::max(meanCellSpacingMeters, 1.0)) *
        referenceHangingSlabNegativeBuoyancyKilogramsPerSquareMeter;

    const bool hasThermalNegativeBuoyancy = inputs.thermalNegativeBuoyancyMassPerSquareMeter.size() == cellCount;
    const bool hasFluidMobility = inputs.fluidMobilityFactors.size() == cellCount;
    const bool hasSlabPullState = stateInOut.subductedSlabNegativeBuoyancyKilogramsPerSquareMeter.size() == cellCount &&
                                  stateInOut.subductedSlabPullDirectionEast.size() == cellCount &&
                                  stateInOut.subductedSlabPullDirectionNorth.size() == cellCount;
    const auto* basementEquation = (lookup.defaultMantleSpeciesKey < maximumIndexedSpeciesKey)
                                       ? lookup.equations[lookup.defaultMantleSpeciesKey]
                                       : nullptr;
    const double mantleThermalExpansion =
        (basementEquation != nullptr && basementEquation->thermalExpansionCoefficientPerKelvin > 0.0)
            ? basementEquation->thermalExpansionCoefficientPerKelvin
            : 3.0e-5;
    const double mantleSpecificHeatCapacity =
        (basementEquation != nullptr && basementEquation->specificHeatCapacityJoulesPerKilogramKelvin > 0.0)
            ? basementEquation->specificHeatCapacityJoulesPerKilogramKelvin
            : 1200.0;
    const double mantleWedgeMeltingSpanKelvin =
        (basementEquation != nullptr)
            ? std::max(thermodynamics::liquidusTemperatureKelvin(*basementEquation,
                                                                 referenceMantleWedgeFluxPressurePascals) -
                           thermodynamics::solidusTemperatureKelvin(*basementEquation,
                                                                    referenceMantleWedgeFluxPressurePascals),
                       150.0)
            : 540.0;
    const auto* waterEquation = (thermodynamics::waterComponent < maximumIndexedSpeciesKey)
                                    ? lookup.equations[thermodynamics::waterComponent]
                                    : nullptr;
    const double waterVolcanicExsolutionFraction =
        (waterEquation != nullptr && waterEquation->volcanicExsolutionPartitionFactor > 0.0)
            ? std::clamp(waterEquation->volcanicExsolutionPartitionFactor, 0.0, 1.0)
            : 0.25;
    const bool hasBoundWaterState =
        stateInOut.layerBoundWaterMassPerSquareMeter[lowerCrustLayerIndex].size() == cellCount &&
        stateInOut.layerBoundWaterMassPerSquareMeter[upperCrustLayerIndex].size() == cellCount &&
        stateInOut.layerBoundWaterMassPerSquareMeter[surfaceCapLayerIndex].size() == cellCount;

    std::vector<double> velocityEastDouble(cellCount, 0.0);
    std::vector<double> velocityNorthDouble(cellCount, 0.0);
    std::vector<double> cellAreas(cellCount, 0.0);
    std::vector<double> slabNetBuoyancyMass(cellCount, 0.0);
    std::vector<double> subductabilityFactors(cellCount, 0.0);
    std::vector<core::Vector3Double> tangentVelocities(cellCount);

    const auto& lowerCells = stateInOut.layerMultiSpeciesInventories[lowerCrustLayerIndex].cellIndices;
    const auto& upperCells = stateInOut.layerMultiSpeciesInventories[upperCrustLayerIndex].cellIndices;
    const auto& capCells = stateInOut.layerMultiSpeciesInventories[surfaceCapLayerIndex].cellIndices;

    // Pass 1: Evaluate pre-eclogite Cloos (1993) surface-density column buoyancy and 3D tangent velocity per cell.
    dispatchSubductionChunks(
        cellCount, workQueue, [&](std::size_t /*chunkIndex*/, std::size_t begin, std::size_t end) noexcept {
            std::size_t lowerCursor =
                findStratigraphyInventoryCursorStart(lowerCells, static_cast<std::uint32_t>(begin));
            std::size_t upperCursor =
                findStratigraphyInventoryCursorStart(upperCells, static_cast<std::uint32_t>(begin));
            std::size_t capCursor = findStratigraphyInventoryCursorStart(capCells, static_cast<std::uint32_t>(begin));
            std::array<SpeciesThicknessContribution, maximumIndexedSpeciesKey> entries{};

            for (std::size_t index = begin; index < end; ++index) {
                const auto currentCell = static_cast<std::uint32_t>(index);
                cellAreas[currentCell] = radiusSquared * surfaceGrid.cellSolidAnglesSteradians[currentCell];
                const double velocityEast =
                    hasDoubleVelocityOverride
                        ? inputs.plateVelocityEastMetersPerSecondOverride[currentCell]
                        : static_cast<double>(stateInOut.plateVelocityEastMetersPerSecond[currentCell]);
                const double velocityNorth =
                    hasDoubleVelocityOverride
                        ? inputs.plateVelocityNorthMetersPerSecondOverride[currentCell]
                        : static_cast<double>(stateInOut.plateVelocityNorthMetersPerSecond[currentCell]);
                velocityEastDouble[currentCell] = velocityEast;
                velocityNorthDouble[currentCell] = velocityNorth;
                tangentVelocities[currentCell] =
                    core::addVectors(core::scaleVector(surfaceGrid.cellEastTangents[currentCell], velocityEast),
                                     core::scaleVector(surfaceGrid.cellNorthTangents[currentCell], velocityNorth));

                const double mantleDensity =
                    std::max(inputs.upperMantleDensityKilogramsPerCubicMeter[currentCell], 1.0);
                // Compare 0-1 GPa crustal reference densities against shallow asthenosphere density (~1.0 GPa, Cloos
                // 1993) rather than ~220 km depth-compressed coarse top-shell density (~7 GPa).
                const double shallowAsthenosphereDensity =
                    (basementEquation != nullptr && inputs.upperMantleTemperatureKelvin.size() == cellCount)
                        ? std::min(mantleDensity,
                                   thermodynamics::densityKilogramsPerCubicMeter(
                                       *basementEquation, 1.0e9,
                                       std::max(inputs.upperMantleTemperatureKelvin[currentCell], 300.0), 0.0))
                        : mantleDensity;
                double crustalColumnBuoyancy = 0.0;
                const std::array<std::uint32_t, 3> layerSlots{
                    advanceStratigraphyInventoryCursor(lowerCells, lowerCursor, currentCell),
                    advanceStratigraphyInventoryCursor(upperCells, upperCursor, currentCell),
                    advanceStratigraphyInventoryCursor(capCells, capCursor, currentCell),
                };
                for (std::uint32_t layerOffset = 0U; layerOffset < 3U; ++layerOffset) {
                    const std::uint32_t layerIndex = lowerCrustLayerIndex + layerOffset;
                    if (!(stateInOut.layerThicknessMeters[layerIndex][currentCell] > 0.0F)) {
                        continue;
                    }
                    const std::uint32_t entryCount = readLayerSpeciesThicknesses(
                        stateInOut, layerIndex, currentCell, entries, layerSlots[layerOffset], true);
                    for (std::uint32_t slot = 0U; slot < entryCount; ++slot) {
                        const std::uint8_t key = entries[slot].speciesKey;
                        const double thickness = entries[slot].thicknessMeters;
                        if (key == 0U || !(thickness > 0.0)) {
                            continue;
                        }
                        // Pre-eclogite initiation buoyancy uses actual surface EOS reference density (Cloos 1993),
                        // ensuring hot young basalt over plumes stays positively buoyant and never initiates
                        // subduction.
                        const double referenceDensity = speciesReferenceDensity(lookup, key);
                        crustalColumnBuoyancy += (shallowAsthenosphereDensity - referenceDensity) * thickness;
                    }
                }

                double thermalNegativeBuoyancy = 0.0;
                if (hasThermalNegativeBuoyancy) {
                    thermalNegativeBuoyancy =
                        std::max(inputs.thermalNegativeBuoyancyMassPerSquareMeter[currentCell], 0.0);
                } else if (inputs.lithosphereThicknessMeters.size() == cellCount &&
                           inputs.upperMantleTemperatureKelvin.size() == cellCount) {
                    const double skinTemperature =
                        std::max(static_cast<double>(stateInOut.surfaceSkinTemperatureKelvin[currentCell]), 100.0);
                    const double temperatureDeficit =
                        std::max(0.0, inputs.upperMantleTemperatureKelvin[currentCell] - skinTemperature);
                    thermalNegativeBuoyancy = mantleDensity * mantleThermalExpansion * (0.5 * temperatureDeficit) *
                                              std::max(inputs.lithosphereThicknessMeters[currentCell], 0.0);
                }

                const double netSlabBuoyancy = crustalColumnBuoyancy - thermalNegativeBuoyancy;
                slabNetBuoyancyMass[currentCell] = netSlabBuoyancy;
                const double solidCoherence =
                    hasFluidMobility ? std::clamp(1.0 - inputs.fluidMobilityFactors[currentCell], 0.0, 1.0) : 1.0;
                // Strictly zero subductability for all positively buoyant columns (netSlabBuoyancy >= 0).
                const double rawSubductability =
                    (netSlabBuoyancy < 0.0)
                        ? std::tanh((-netSlabBuoyancy) / subductabilityBuoyancyScaleKilogramsPerSquareMeter)
                        : 0.0;
                subductabilityFactors[currentCell] = solidCoherence * rawSubductability;
            }
        });

    // Compute exact frame-invariant symmetric tangent strain-rate tensors per cell (invariant to Omega x r).
    std::vector<CellSymmetricStrainRateTensor> cellStrainTensors;
    computeCellSymmetricStrainRateTensors(surfaceGrid, planetRadiusMeters, velocityEastDouble, velocityNorthDouble,
                                          cellStrainTensors, workQueue);

    const std::size_t chunkCount = std::max<std::size_t>(
        1U, (static_cast<std::size_t>(cellCount) + subductionChunkSize - 1U) / subductionChunkSize);
    std::vector<std::vector<StratigraphyCellSpeciesUpdate>> chunkLowerUpdates(chunkCount);
    std::vector<std::vector<StratigraphyCellSpeciesUpdate>> chunkCapUpdates(chunkCount);
    std::vector<std::vector<PendingArcDeposit>> chunkArcDeposits(chunkCount);
    std::vector<std::vector<PendingArcWaterDeposit>> chunkArcWaterDeposits(chunkCount);
    std::vector<std::vector<ColumnRecycledCrustMass>> chunkSubductionRecycled(chunkCount);
    const bool trackProvenance = isCrustalProvenanceActive(stateInOut.provenanceState, cellCount);
    std::vector<std::vector<ProvenanceSubductionArcTransfer>> chunkProvenanceTransfers(trackProvenance ? chunkCount
                                                                                                       : 0U);
    std::vector<ConvergentSubductionSummary> chunkSummaries(chunkCount);
    std::vector<double> rawTrenchDrawdown(cellCount, 0.0);
    const bool hasAreaPreservingWeights = mapping != nullptr && mapping->mantleColumnCount > 0U &&
                                          mapping->barycentricMantleColumns.size() == cellCount &&
                                          mapping->areaPreservingMantleWeights.size() == cellCount;
    const bool hasParentColumnFallback = mapping != nullptr && mapping->mantleColumnCount > 0U &&
                                         mapping->parentMantleColumnBySurfaceCell.size() == cellCount;
    const bool trackColumnSubductionRecycled = hasAreaPreservingWeights || hasParentColumnFallback;

    // Pass 2: Decay slab memory, evaluate frame-invariant asymmetric subduction at physical 1x convergent flux,
    // emit conserved offset arc deposits, accumulate trench slab pull, and stamp flux-tied flexural drawdown.
    dispatchSubductionChunks(cellCount, workQueue, [&](std::size_t chunkIndex, std::size_t begin, std::size_t end) {
        auto& localLowerUpdates = chunkLowerUpdates[chunkIndex];
        auto& localCapUpdates = chunkCapUpdates[chunkIndex];
        auto& localArcDeposits = chunkArcDeposits[chunkIndex];
        auto& localArcWaterDeposits = chunkArcWaterDeposits[chunkIndex];
        auto& localSubductionRecycled = chunkSubductionRecycled[chunkIndex];

        std::size_t lowerCursor = findStratigraphyInventoryCursorStart(lowerCells, static_cast<std::uint32_t>(begin));
        std::size_t capCursor = findStratigraphyInventoryCursorStart(capCells, static_cast<std::uint32_t>(begin));

        world::CompensatedSum localSubductedVolume{};
        world::CompensatedSum localSubductedMass{};
        world::CompensatedSum localRecycledVolume{};
        world::CompensatedSum localRecycledMass{};
        world::CompensatedSum localArcVolume{};
        world::CompensatedSum localArcMass{};
        world::CompensatedSum localSubductedWaterMass{};
        world::CompensatedSum localArcRetainedWaterMass{};
        world::CompensatedSum localDegassedWaterMass{};
        world::CompensatedSum localMantleRecycledWaterMass{};
        std::uint32_t localTrenchCount = 0U;
        double localMaximumDenseSubductedFraction = 0.0;
        double localMaximumVolumeSubductedFraction = 0.0;
        double localMaximumSurfaceAreaConsumedFraction = 0.0;
        std::uint32_t hintTriangle = 0U;
        std::array<SpeciesThicknessContribution, maximumIndexedSpeciesKey> entries{};
        std::array<SpeciesThicknessContribution, maximumIndexedSpeciesKey> retainedEntries{};

        for (std::size_t index = begin; index < end; ++index) {
            const auto currentCell = static_cast<std::uint32_t>(index);
            const std::uint32_t lowerSlot = advanceStratigraphyInventoryCursor(lowerCells, lowerCursor, currentCell);
            const std::uint32_t capSlot = advanceStratigraphyInventoryCursor(capCells, capCursor, currentCell);

            if (hasSlabPullState) {
                const double decayedMagnitude =
                    std::max(static_cast<double>(
                                 stateInOut.subductedSlabNegativeBuoyancyKilogramsPerSquareMeter[currentCell]),
                             0.0) *
                    slabDecayFactor;
                if (decayedMagnitude >= minimumActiveSlabNegativeBuoyancyKilogramsPerSquareMeter) {
                    stateInOut.subductedSlabNegativeBuoyancyKilogramsPerSquareMeter[currentCell] =
                        static_cast<float>(decayedMagnitude);
                } else {
                    stateInOut.subductedSlabNegativeBuoyancyKilogramsPerSquareMeter[currentCell] = 0.0F;
                    stateInOut.subductedSlabPullDirectionEast[currentCell] = 0.0F;
                    stateInOut.subductedSlabPullDirectionNorth[currentCell] = 0.0F;
                }
            }

            const double subductability = subductabilityFactors[currentCell];
            const double cellArea = cellAreas[currentCell];
            if (!(subductability > 1.0e-6) || !(cellArea > 0.0)) {
                continue;
            }

            // Frame-invariant symmetric strain-rate decomposition: convergence C = max(0, -(e_ee + e_nn)) and
            // deviatoric shear rate gamma_dev = sqrt(0.5*(e_ee - e_nn)^2 + 2*e_en^2) are identically invariant under
            // arbitrary 3D rigid solid-body rotations Omega x r.
            const auto& strain = cellStrainTensors[currentCell];
            const double netConvergenceRate =
                std::max(0.0, -(strain.epsilonEastEastPerSecond + strain.epsilonNorthNorthPerSecond));
            if (!(netConvergenceRate > 0.0)) {
                continue;
            }
            const double normalDifference = strain.epsilonEastEastPerSecond - strain.epsilonNorthNorthPerSecond;
            const double deviatoricShearSquared =
                0.5 * normalDifference * normalDifference +
                2.0 * strain.epsilonEastNorthPerSecond * strain.epsilonEastNorthPerSecond;
            const double convergenceSquared = netConvergenceRate * netConvergenceRate;
            const double obliquityConvergenceWeight =
                convergenceSquared / std::max(convergenceSquared + deviatoricShearSquared, 1.0e-40);

            const std::uint8_t neighborCount = surfaceGrid.cellPolygonVertexCounts[currentCell];
            const core::Vector3Double& velocitySelf = tangentVelocities[currentCell];
            const double buoyancySelf = slabNetBuoyancyMass[currentCell];
            double polarityWeightedClosingFlux = 0.0;
            double totalClosingFlux = 0.0;
            core::Vector3Double slabDirectionSum{0.0, 0.0, 0.0};

            for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
                const std::uint32_t edgeIndex = surfaceGrid.cellIncidentEdgeIndices[currentCell][slot];
                const std::int8_t edgeSign = surfaceGrid.cellIncidentEdgeSigns[currentCell][slot];
                const auto& edge = surfaceGrid.edges[edgeIndex];
                const std::uint32_t neighborCell =
                    (edge.firstCellIndex == currentCell) ? edge.secondCellIndex : edge.firstCellIndex;
                const core::Vector3Double& outwardFromSelf =
                    (edgeSign > 0) ? edge.outwardTangentFromFirst : edge.outwardTangentFromSecond;
                const core::Vector3Double& outwardFromNeighbor =
                    (edgeSign > 0) ? edge.outwardTangentFromSecond : edge.outwardTangentFromFirst;

                const double selfTowardNeighbor = core::computeDotProduct(velocitySelf, outwardFromSelf);
                const double neighborTowardSelf =
                    core::computeDotProduct(tangentVelocities[neighborCell], outwardFromNeighbor);
                const double closingSpeed = selfTowardNeighbor + neighborTowardSelf;
                if (!(closingSpeed > 0.0)) {
                    continue;
                }

                const double edgeLength = planetRadiusMeters * edge.edgeArcRadians;
                const double buoyancyDifference = slabNetBuoyancyMass[neighborCell] - buoyancySelf;
                const double polarityWeight =
                    0.5 * (1.0 + std::tanh(buoyancyDifference / polarityBuoyancyScaleKilogramsPerSquareMeter));
                const double edgeClosingFlux = closingSpeed * edgeLength;
                const double edgeSubductionFlux = polarityWeight * edgeClosingFlux;
                totalClosingFlux += edgeClosingFlux;
                polarityWeightedClosingFlux += edgeSubductionFlux;
                if (edgeSubductionFlux > 0.0) {
                    slabDirectionSum =
                        core::addVectors(slabDirectionSum, core::scaleVector(outwardFromSelf, edgeSubductionFlux));
                }
            }

            if (!(totalClosingFlux > 0.0) || !(polarityWeightedClosingFlux > 0.0)) {
                continue;
            }
            const double meanAsymmetricPolarity = std::clamp(polarityWeightedClosingFlux / totalClosingFlux, 0.0, 1.0);
            const double localDamage =
                currentCell < stateInOut.plasticDamage.size()
                    ? std::clamp(static_cast<double>(stateInOut.plasticDamage[currentCell]), 0.0, 1.0)
                    : 0.0;
            const double convergenceActivation =
                netConvergenceRate / (netConvergenceRate + referenceSubductionStrainRatePerSecond);
            const double ruptureLocalization =
                std::clamp(localDamage * localDamage + convergenceActivation * convergenceActivation, 0.0, 1.0);
            const double subductionConvergenceRate = subductability * meanAsymmetricPolarity *
                                                     obliquityConvergenceWeight * ruptureLocalization *
                                                     netConvergenceRate;
            if (!(subductionConvergenceRate > 0.0)) {
                continue;
            }

            // Subduct converging dense mafic crust continuously at physical 1.0x convergent strain rate while
            // preserving a thin baseline oceanic floor (resolution- and dt-invariant integrated trench flux; the
            // diagnostic active-trench counter is gated separately below without dropping real subduction flux).
            const double currentLowerThickness =
                std::max(static_cast<double>(stateInOut.layerThicknessMeters[lowerCrustLayerIndex][currentCell]), 0.0);
            const double currentUpperThickness =
                std::max(static_cast<double>(stateInOut.layerThicknessMeters[upperCrustLayerIndex][currentCell]), 0.0);
            const double currentCapThickness =
                std::max(static_cast<double>(stateInOut.layerThicknessMeters[surfaceCapLayerIndex][currentCell]), 0.0);
            const double totalCrustThicknessBefore =
                currentLowerThickness + currentUpperThickness + currentCapThickness;
            const double totalMaficCandidateThickness = currentLowerThickness + currentCapThickness;
            const double excessThicknessFraction =
                totalMaficCandidateThickness > baselineOceanicCrustFloorMeters
                    ? std::clamp((totalMaficCandidateThickness - baselineOceanicCrustFloorMeters) /
                                     totalMaficCandidateThickness,
                                 0.0, 1.0)
                    : 0.0;
            const double rawSubductionFraction =
                -std::expm1(-std::min(subductionConvergenceRate * durationSeconds, 60.0));
            const double subductionFraction = rawSubductionFraction * excessThicknessFraction;
            if (!(subductionFraction > 1.0e-15)) {
                continue;
            }

            const double mantleDensity = std::max(inputs.upperMantleDensityKilogramsPerCubicMeter[currentCell], 1.0);
            const double shallowAsthenosphereDensity =
                (basementEquation != nullptr && inputs.upperMantleTemperatureKelvin.size() == cellCount)
                    ? std::min(mantleDensity,
                               thermodynamics::densityKilogramsPerCubicMeter(
                                   *basementEquation, 1.0e9,
                                   std::max(inputs.upperMantleTemperatureKelvin[currentCell], 300.0), 0.0))
                    : mantleDensity;
            std::array<double, maximumIndexedSpeciesKey> removedMassBySpecies{};
            std::array<double, maximumIndexedSpeciesKey> removedVolumeBySpecies{};
            std::uint32_t removedSpeciesMask = 0U;
            double cellSubductedMassKilograms = 0.0;
            double cellSubductedLowerMassKilograms = 0.0;
            double cellSubductedSurfaceCapMassKilograms = 0.0;
            double cellSubductedLowerThicknessMeters = 0.0;
            double cellSubductedSurfaceCapThicknessMeters = 0.0;
            double cellSubductedBoundWaterMassKilograms = 0.0;
            double cellSubductedEclogiteExcessPerArea = 0.0;

            const auto subductLayerDenseSpecies = [&](std::uint32_t layerIndex, std::uint32_t knownSlot,
                                                      std::vector<StratigraphyCellSpeciesUpdate>& updatesOut,
                                                      double& layerRemovedMassOut, double& layerRemovedThicknessOut) {
                if (!(stateInOut.layerThicknessMeters[layerIndex][currentCell] > 0.0F)) {
                    return;
                }
                const std::uint32_t entryCount =
                    readLayerSpeciesThicknesses(stateInOut, layerIndex, currentCell, entries, knownSlot, true);
                if (entryCount == 0U) {
                    return;
                }
                bool layerModified = false;
                std::uint32_t retainedCount = 0U;
                double layerTotalMassBeforeKilograms = 0.0;
                double layerRemovedMassKilograms = 0.0;
                double layerRemovedThicknessMeters = 0.0;
                for (std::uint32_t entryIndex = 0U; entryIndex < entryCount; ++entryIndex) {
                    const std::uint8_t key = entries[entryIndex].speciesKey;
                    const double thickness = entries[entryIndex].thicknessMeters;
                    if (key == 0U || key >= maximumIndexedSpeciesKey || !(thickness > 0.0)) {
                        continue;
                    }
                    const double referenceDensity = std::max(speciesReferenceDensity(lookup, key), 1.0);
                    layerTotalMassBeforeKilograms += thickness * cellArea * referenceDensity;
                    // Once subduction initiates from pre-eclogite negative buoyancy, mafic crust descends to depth and
                    // eclogitizes (slabDensity > shallowAsthenosphereDensity), whereas buoyant felsic crust is scraped
                    // off cleanly.
                    const double slabDensity = speciesSubductedSlabDensityKilogramsPerCubicMeter(lookup, key);
                    if (slabDensity > shallowAsthenosphereDensity) {
                        const double removedThickness = subductionFraction * thickness;
                        const double keptThickness = std::max(0.0, thickness - removedThickness);
                        const double removedVolume = removedThickness * cellArea;
                        const double removedMass = removedVolume * referenceDensity;
                        layerRemovedThicknessMeters += removedThickness;
                        layerRemovedMassKilograms += removedMass;
                        cellSubductedMassKilograms += removedMass;
                        cellSubductedEclogiteExcessPerArea += (slabDensity - shallowAsthenosphereDensity) *
                                                              (referenceDensity / slabDensity) * removedThickness;
                        world::accumulate(localSubductedVolume, removedVolume);
                        world::accumulate(localSubductedMass, removedMass);
                        const std::uint32_t bit = std::uint32_t{1U} << key;
                        if ((removedSpeciesMask & bit) == 0U) {
                            removedSpeciesMask |= bit;
                            removedMassBySpecies[key] = removedMass;
                            removedVolumeBySpecies[key] = removedVolume;
                        } else {
                            removedMassBySpecies[key] += removedMass;
                            removedVolumeBySpecies[key] += removedVolume;
                        }
                        layerModified = true;
                        if (keptThickness > 0.0) {
                            retainedEntries[retainedCount++] = SpeciesThicknessContribution{
                                .speciesKey = key,
                                .thicknessMeters = keptThickness,
                            };
                        }
                    } else {
                        retainedEntries[retainedCount++] = entries[entryIndex];
                    }
                }
                layerRemovedMassOut = layerRemovedMassKilograms;
                layerRemovedThicknessOut = layerRemovedThicknessMeters;
                if (layerModified) {
                    commitLayerSpeciesComposition(
                        stateInOut, layerIndex, currentCell,
                        std::span<const SpeciesThicknessContribution>(retainedEntries.data(), retainedCount),
                        updatesOut, knownSlot != invalidStratigraphyInventorySlot);
                    // Withdraw per-layer bound water strictly proportional to the rock mass actually subducted from
                    // this specific layer (never draining upperCrust water during selective mafic subduction).
                    if (hasBoundWaterState && layerTotalMassBeforeKilograms > 0.0 && layerRemovedMassKilograms > 0.0) {
                        const double priorLayerWaterPerArea = std::max(
                            static_cast<double>(stateInOut.layerBoundWaterMassPerSquareMeter[layerIndex][currentCell]),
                            0.0);
                        if (priorLayerWaterPerArea > 0.0) {
                            const double layerSubductedMassFraction =
                                std::clamp(layerRemovedMassKilograms / layerTotalMassBeforeKilograms, 0.0, 1.0);
                            const float retainedLayerWaterFloat = static_cast<float>(
                                std::max(0.0, priorLayerWaterPerArea * (1.0 - layerSubductedMassFraction)));
                            const double actualRemovedLayerWaterPerArea =
                                std::max(0.0, priorLayerWaterPerArea - static_cast<double>(retainedLayerWaterFloat));
                            stateInOut.layerBoundWaterMassPerSquareMeter[layerIndex][currentCell] =
                                retainedLayerWaterFloat;
                            cellSubductedBoundWaterMassKilograms += actualRemovedLayerWaterPerArea * cellArea;
                        }
                    }
                }
            };

            subductLayerDenseSpecies(lowerCrustLayerIndex, lowerSlot, localLowerUpdates,
                                     cellSubductedLowerMassKilograms, cellSubductedLowerThicknessMeters);
            subductLayerDenseSpecies(surfaceCapLayerIndex, capSlot, localCapUpdates,
                                     cellSubductedSurfaceCapMassKilograms, cellSubductedSurfaceCapThicknessMeters);

            if (removedSpeciesMask == 0U || !(cellSubductedMassKilograms > 0.0)) {
                continue;
            }
            // Separate the three physically distinct subduction fractions:
            // 1. denseSubductedFraction: fraction removed from eligible dense mafic species.
            // 2. volumeSubductedFraction: fraction of total crustal column volume/thickness removed.
            // 3. surfaceAreaConsumedFraction: fraction of exposed surface area consumed (0.0 whenever buoyant
            //    non-subducting upperCrust shields the surface during lower-crust subduction/detachment).
            const double denseSubductedFraction = std::clamp(subductionFraction, 0.0, 1.0);
            const double totalSubductedThicknessMeters =
                cellSubductedLowerThicknessMeters + cellSubductedSurfaceCapThicknessMeters;
            const double volumeSubductedFraction =
                totalCrustThicknessBefore > 0.0
                    ? std::clamp(totalSubductedThicknessMeters / totalCrustThicknessBefore, 0.0, 1.0)
                    : 0.0;
            double surfaceAreaConsumedFraction = 0.0;
            if (currentUpperThickness > 0.0) {
                surfaceAreaConsumedFraction = 0.0;
            } else if (currentCapThickness > 0.0) {
                surfaceAreaConsumedFraction = std::clamp(cellSubductedSurfaceCapThicknessMeters / currentCapThickness,
                                                         0.0, volumeSubductedFraction);
            } else if (currentLowerThickness > 0.0) {
                surfaceAreaConsumedFraction =
                    std::clamp(cellSubductedLowerThicknessMeters / currentLowerThickness, 0.0, 1.0);
            }
            localMaximumDenseSubductedFraction = std::max(localMaximumDenseSubductedFraction, denseSubductedFraction);
            localMaximumVolumeSubductedFraction =
                std::max(localMaximumVolumeSubductedFraction, volumeSubductedFraction);
            localMaximumSurfaceAreaConsumedFraction =
                std::max(localMaximumSurfaceAreaConsumedFraction, surfaceAreaConsumedFraction);
            if (cellSubductedCrustFractionOut != nullptr) {
                (*cellSubductedCrustFractionOut)[currentCell] = static_cast<float>(surfaceAreaConsumedFraction);
            }
            if (cellFractionDiagnosticsOut != nullptr) {
                cellFractionDiagnosticsOut->denseSubductedFraction[currentCell] =
                    static_cast<float>(denseSubductedFraction);
                cellFractionDiagnosticsOut->volumeSubductedFraction[currentCell] =
                    static_cast<float>(volumeSubductedFraction);
                cellFractionDiagnosticsOut->surfaceAreaConsumedFraction[currentCell] =
                    static_cast<float>(surfaceAreaConsumedFraction);
            }

            // Compute flux-tied flexural trench drawdown strictly AFTER confirming actual subducted mass > 0, using
            // the mesh-independent physical trench flexural width L_flex rather than cell spacing dx.
            const double slabNegativeBuoyancy = std::max(0.0, -buoyancySelf);
            const double subductedMassFluxPerUnitLength =
                (cellSubductedMassKilograms / (cellArea * durationSeconds)) * physicalTrenchBoundaryWidthMeters;
            const double realizedSubductedThicknessRateMetersPerSecond =
                totalSubductedThicknessMeters / durationSeconds;
            if (slabNegativeBuoyancy > 0.0 && subductedMassFluxPerUnitLength > 0.0) {
                const double fluxFactor =
                    subductedMassFluxPerUnitLength /
                    (subductedMassFluxPerUnitLength + referenceSubductedMassFluxPerUnitTrenchLength);
                const double buoyancyFactor =
                    slabNegativeBuoyancy /
                    (slabNegativeBuoyancy + referenceSlabNegativeBuoyancyKilogramsPerSquareMeter);
                rawTrenchDrawdown[currentCell] = -maximumTrenchFlexuralDrawdownMeters * fluxFactor * buoyancyFactor;
                if (fluxFactor * buoyancyFactor > 0.05 && realizedSubductedThicknessRateMetersPerSecond >=
                                                              minimumActiveSubductionThicknessRateMetersPerSecond) {
                    ++localTrenchCount;
                }
            }

            // Gate arc offset smoothly by directional coherence so symmetric radial convergence never teleports 180 km
            // in an arbitrary noise direction.
            const core::Vector3Double& selfDirection = surfaceGrid.cellDirections[currentCell];
            const core::Vector3Double tangentSlabDirection =
                core::projectOntoTangentPlane(slabDirectionSum, selfDirection);
            const double directionLength = core::computeVectorLength(tangentSlabDirection);
            const double directionalCoherence =
                std::clamp(directionLength / std::max(polarityWeightedClosingFlux, 1.0e-30), 0.0, 1.0);
            const double coherenceScale = std::clamp(directionalCoherence / arcCoherenceSaturationThreshold, 0.0, 1.0);
            const double offsetDistanceMeters = effectiveArcGapMeters * coherenceScale;

            core::Vector3Double unitSlabDirection{0.0, 0.0, 0.0};
            core::Vector3Double arcPointDirection = selfDirection;
            if (directionLength > 1.0e-12 && offsetDistanceMeters > 0.0) {
                unitSlabDirection = core::scaleVector(tangentSlabDirection, 1.0 / directionLength);
                const double offsetRadians = std::clamp(offsetDistanceMeters / planetRadiusMeters, 0.0, 0.25);
                arcPointDirection = core::normalizeVector(
                    core::addVectors(core::scaleVector(selfDirection, std::cos(offsetRadians)),
                                     core::scaleVector(unitSlabDirection, std::sin(offsetRadians))));
            }

            // Accumulate persistent trench-localized negative-buoyancy slab pull along unitSlabDirection.
            if (hasSlabPullState && directionLength > 1.0e-12 && coherenceScale > 0.0) {
                const double priorMagnitude = std::max(
                    static_cast<double>(stateInOut.subductedSlabNegativeBuoyancyKilogramsPerSquareMeter[currentCell]),
                    0.0);
                const double priorEast =
                    priorMagnitude * static_cast<double>(stateInOut.subductedSlabPullDirectionEast[currentCell]);
                const double priorNorth =
                    priorMagnitude * static_cast<double>(stateInOut.subductedSlabPullDirectionNorth[currentCell]);
                const double unitEast =
                    core::computeDotProduct(unitSlabDirection, surfaceGrid.cellEastTangents[currentCell]);
                const double unitNorth =
                    core::computeDotProduct(unitSlabDirection, surfaceGrid.cellNorthTangents[currentCell]);
                const double addedSlabBuoyancyPerArea =
                    (rawSubductionFraction * slabNegativeBuoyancy + cellSubductedEclogiteExcessPerArea) *
                    coherenceScale;
                double updatedEast = priorEast + addedSlabBuoyancyPerArea * unitEast;
                double updatedNorth = priorNorth + addedSlabBuoyancyPerArea * unitNorth;
                double updatedMagnitude = std::hypot(updatedEast, updatedNorth);
                if (updatedMagnitude > maximumSlabNegativeBuoyancyPerArea) {
                    const double clampScale = maximumSlabNegativeBuoyancyPerArea / updatedMagnitude;
                    updatedEast *= clampScale;
                    updatedNorth *= clampScale;
                    updatedMagnitude = maximumSlabNegativeBuoyancyPerArea;
                }
                const double activeFloor =
                    std::max(minimumActiveSlabNegativeBuoyancyKilogramsPerSquareMeter,
                             slabCancellationRelativeFloor * std::max(priorMagnitude, addedSlabBuoyancyPerArea));
                if (updatedMagnitude >= activeFloor) {
                    stateInOut.subductedSlabNegativeBuoyancyKilogramsPerSquareMeter[currentCell] =
                        static_cast<float>(updatedMagnitude);
                    stateInOut.subductedSlabPullDirectionEast[currentCell] =
                        static_cast<float>(updatedEast / updatedMagnitude);
                    stateInOut.subductedSlabPullDirectionNorth[currentCell] =
                        static_cast<float>(updatedNorth / updatedMagnitude);
                } else {
                    // Always overwrite both magnitude and direction components when opposing slab pulls cancel below
                    // the active floor so stale prior pull vectors never survive cancellation (Astra S1).
                    stateInOut.subductedSlabNegativeBuoyancyKilogramsPerSquareMeter[currentCell] = 0.0F;
                    stateInOut.subductedSlabPullDirectionEast[currentCell] = 0.0F;
                    stateInOut.subductedSlabPullDirectionNorth[currentCell] = 0.0F;
                }
            }

            const auto arcLocation =
                world::voronoiSphere::locateDelaunayBarycentricWithHint(surfaceGrid, arcPointDirection, hintTriangle);
            std::array<std::uint32_t, maximumArcFootprintCells> arcFootprintCells{};
            std::array<double, maximumArcFootprintCells> arcFootprintWeights{};
            const std::size_t arcFootprintCount =
                buildArcBeltFootprint(surfaceGrid, planetRadiusMeters, arcGaussianSigmaMeters, selfDirection,
                                      unitSlabDirection, offsetDistanceMeters, coherenceScale, arcPointDirection,
                                      arcLocation.vertexCellIndices, arcFootprintCells, arcFootprintWeights);

            double overridingBuoyantCrustThicknessMeters = 0.0;
            for (std::size_t slot = 0U; slot < arcFootprintCount; ++slot) {
                const std::uint32_t targetCell = arcFootprintCells[slot];
                if (targetCell < cellCount) {
                    overridingBuoyantCrustThicknessMeters +=
                        arcFootprintWeights[slot] *
                        std::max(static_cast<double>(stateInOut.layerThicknessMeters[upperCrustLayerIndex][targetCell]),
                                 0.0);
                }
            }
            const double wedgePinchProgress = std::clamp(
                (overridingBuoyantCrustThicknessMeters - mantleWedgePinchOnsetBuoyantThicknessMeters) /
                    (mantleWedgePinchMatureBuoyantThicknessMeters - mantleWedgePinchOnsetBuoyantThicknessMeters),
                0.0, 1.0);
            const double smoothWedgePinch = wedgePinchProgress * wedgePinchProgress * (3.0 - 2.0 * wedgePinchProgress);
            const double dryArcMagmatismFraction =
                nascentArcMagmatismMassFraction +
                smoothWedgePinch * (matureContinentalArcMagmatismMassFraction - nascentArcMagmatismMassFraction);

            // Closed per-layer bound-water slab dehydration & hydrous flux-melting budget (Schmidt & Poli 1998; Katz,
            // Spiegelman & Langmuir 2003 Eqs. 16-18; Grove et al. 2006). Zero shift identically when boundWater == 0.
            const double subductedBoundWaterMassKilograms = cellSubductedBoundWaterMassKilograms;
            double wedgeReleasedWaterMassKilograms = 0.0;
            double mantleRecycledWaterMassKilograms = 0.0;
            double effectiveArcMagmatismFraction = dryArcMagmatismFraction;
            if (hasBoundWaterState && subductedBoundWaterMassKilograms > 0.0) {
                wedgeReleasedWaterMassKilograms =
                    slabSubarcDehydrationReleaseFraction * subductedBoundWaterMassKilograms;
                mantleRecycledWaterMassKilograms = subductedBoundWaterMassKilograms - wedgeReleasedWaterMassKilograms;
                const double releasedWaterWeightPercent = thermodynamics::computeBulkWaterWeightPercent(
                    wedgeReleasedWaterMassKilograms, cellSubductedMassKilograms);
                const double wedgePressureGigaPascals = referenceMantleWedgeFluxPressurePascals * 1.0e-9;
                const double wedgeSolidusDepressionKelvin =
                    thermodynamics::evaluateBulkRockHydrousSolidusDepressionKelvin(
                        releasedWaterWeightPercent, thermodynamics::referenceHydrousPartialMeltFraction,
                        wedgePressureGigaPascals);
                if (wedgeSolidusDepressionKelvin > 0.0) {
                    const double hydrousFluxMeltIncrement =
                        dryArcMagmatismFraction * (wedgeSolidusDepressionKelvin / mantleWedgeMeltingSpanKelvin);
                    effectiveArcMagmatismFraction =
                        std::clamp(dryArcMagmatismFraction + hydrousFluxMeltIncrement, dryArcMagmatismFraction,
                                   maximumHydrousArcMagmatismMassFraction);
                }
            }

            if (cellRecycledSlabThermalDeficitJoulesOut != nullptr) {
                const double recycledCrustMass = (1.0 - effectiveArcMagmatismFraction) * cellSubductedMassKilograms;
                const double lithosphereThickness = currentCell < inputs.lithosphereThicknessMeters.size()
                                                        ? std::max(inputs.lithosphereThicknessMeters[currentCell], 0.0)
                                                        : 0.0;
                const double subductedLithosphereMass =
                    rawSubductionFraction * cellArea * mantleDensity * lithosphereThickness;
                const double slabMassKilograms = std::max(subductedLithosphereMass, recycledCrustMass);
                const double skinTemperature =
                    std::max(static_cast<double>(stateInOut.surfaceSkinTemperatureKelvin[currentCell]), 100.0);
                const double upperMantleTemperature =
                    currentCell < inputs.upperMantleTemperatureKelvin.size()
                        ? std::max(inputs.upperMantleTemperatureKelvin[currentCell], skinTemperature)
                        : skinTemperature;
                const double meanSlabTemperatureDeficitKelvin =
                    0.5 * std::max(0.0, upperMantleTemperature - skinTemperature);
                (*cellRecycledSlabThermalDeficitJoulesOut)[currentCell] =
                    slabMassKilograms * mantleSpecificHeatCapacity * meanSlabTemperatureDeficitKelvin;
            }

            const auto recordColumnRecycledSpecies = [&](std::uint8_t recycledSpeciesKey,
                                                         double recycledMassKilograms) {
                if (trackColumnSubductionRecycled && mapping != nullptr) {
                    appendSinkhornColumnRecycledMass(*mapping, currentCell, recycledSpeciesKey, recycledMassKilograms,
                                                     hasAreaPreservingWeights, hasParentColumnFallback,
                                                     localSubductionRecycled);
                }
            };

            if (subductedBoundWaterMassKilograms > 0.0) {
                world::accumulate(localSubductedWaterMass, subductedBoundWaterMassKilograms);
                if (mantleRecycledWaterMassKilograms > 0.0) {
                    world::accumulate(localMantleRecycledWaterMass, mantleRecycledWaterMassKilograms);
                    recordColumnRecycledSpecies(static_cast<std::uint8_t>(thermodynamics::waterComponent),
                                                mantleRecycledWaterMassKilograms);
                }
                if (wedgeReleasedWaterMassKilograms > 0.0) {
                    double degassedWaterMassKilograms =
                        waterVolcanicExsolutionFraction * wedgeReleasedWaterMassKilograms;
                    double arcRetainedWaterMassKilograms = wedgeReleasedWaterMassKilograms - degassedWaterMassKilograms;
                    if (arcFootprintCount == 0U) {
                        degassedWaterMassKilograms += arcRetainedWaterMassKilograms;
                        arcRetainedWaterMassKilograms = 0.0;
                    } else if (arcRetainedWaterMassKilograms > 0.0) {
                        for (std::size_t slot = 0U; slot < arcFootprintCount; ++slot) {
                            const double weight = arcFootprintWeights[slot];
                            if (weight > 0.0 && arcFootprintCells[slot] < cellCount) {
                                localArcWaterDeposits.push_back(PendingArcWaterDeposit{
                                    .targetCellIndex = arcFootprintCells[slot],
                                    .waterMassKilograms = weight * arcRetainedWaterMassKilograms,
                                });
                            }
                        }
                    }
                    world::accumulate(localDegassedWaterMass, degassedWaterMassKilograms);
                    world::accumulate(localArcRetainedWaterMass, arcRetainedWaterMassKilograms);
                }
            }

            double cellArcLowerMassKilograms = 0.0;
            double cellArcUpperMassKilograms = 0.0;
            std::uint32_t remainingMask = removedSpeciesMask;
            while (remainingMask != 0U) {
                const auto speciesKey = static_cast<std::uint8_t>(std::countr_zero(remainingMask));
                remainingMask &= remainingMask - 1U;
                const double speciesRemovedMass = removedMassBySpecies[speciesKey];
                const double speciesRemovedVolume = removedVolumeBySpecies[speciesKey];
                const double arcMass = effectiveArcMagmatismFraction * speciesRemovedMass;
                const double recycledMass = (1.0 - effectiveArcMagmatismFraction) * speciesRemovedMass;
                const double recycledVolume = (1.0 - effectiveArcMagmatismFraction) * speciesRemovedVolume;
                world::accumulate(localRecycledMass, recycledMass);
                world::accumulate(localRecycledVolume, recycledVolume);
                recordColumnRecycledSpecies(speciesKey, recycledMass);
                emitConservedArcProducts(lookup, speciesKey, arcMass, mantleDensity,
                                         std::span<const std::uint32_t>(arcFootprintCells.data(), arcFootprintCount),
                                         std::span<const double>(arcFootprintWeights.data(), arcFootprintCount),
                                         localArcDeposits, localArcVolume, localArcMass, &cellArcLowerMassKilograms,
                                         &cellArcUpperMassKilograms);
            }
            if (trackProvenance) {
                ProvenanceSubductionArcTransfer transfer{
                    .sourceCellIndex = currentCell,
                    .sourceLowerMassKilograms = cellSubductedLowerMassKilograms,
                    .sourceSurfaceCapMassKilograms = cellSubductedSurfaceCapMassKilograms,
                    .recycledToMantleMassKilograms = (1.0 - effectiveArcMagmatismFraction) * cellSubductedMassKilograms,
                    .arcTargetCount = static_cast<std::uint8_t>(
                        std::min<std::size_t>(arcFootprintCount, maximumProvenanceArcTargets)),
                };
                for (std::uint8_t slot = 0U; slot < transfer.arcTargetCount; ++slot) {
                    transfer.arcTargetCells[slot] = arcFootprintCells[slot];
                    transfer.arcTargetLowerMassesKilograms[slot] =
                        cellArcLowerMassKilograms * arcFootprintWeights[slot];
                    transfer.arcTargetUpperMassesKilograms[slot] =
                        cellArcUpperMassKilograms * arcFootprintWeights[slot];
                }
                chunkProvenanceTransfers[chunkIndex].push_back(transfer);
            }
        }

        chunkSummaries[chunkIndex] = ConvergentSubductionSummary{
            .subductedCrustVolumeCubicMeters = world::combined(localSubductedVolume),
            .subductedCrustMassKilograms = world::combined(localSubductedMass),
            .mantleRecycledVolumeCubicMeters = world::combined(localRecycledVolume),
            .mantleRecycledMassKilograms = world::combined(localRecycledMass),
            .arcEmplacedVolumeCubicMeters = world::combined(localArcVolume),
            .arcEmplacedMassKilograms = world::combined(localArcMass),
            .subductedBoundWaterMassKilograms = world::combined(localSubductedWaterMass),
            .arcRetainedWaterMassKilograms = world::combined(localArcRetainedWaterMass),
            .degassedWaterMassKilograms = world::combined(localDegassedWaterMass),
            .mantleRecycledWaterMassKilograms = world::combined(localMantleRecycledWaterMass),
            .activeTrenchCellCount = localTrenchCount,
            .activeArcCellCount = 0U,
            .maximumDenseSubductedFraction = localMaximumDenseSubductedFraction,
            .maximumVolumeSubductedFraction = localMaximumVolumeSubductedFraction,
            .maximumSurfaceAreaConsumedFraction = localMaximumSurfaceAreaConsumedFraction,
        };
    });

    applyStratigraphyMultiSpeciesUpdates(stateInOut.layerMultiSpeciesInventories[lowerCrustLayerIndex],
                                         chunkLowerUpdates);
    applyStratigraphyMultiSpeciesUpdates(stateInOut.layerMultiSpeciesInventories[surfaceCapLayerIndex],
                                         chunkCapUpdates);

    if (trackProvenance) {
        std::size_t totalTransfers = 0U;
        for (const auto& chunkTransfers : chunkProvenanceTransfers) {
            totalTransfers += chunkTransfers.size();
        }
        if (totalTransfers > 0U) {
            std::vector<ProvenanceSubductionArcTransfer> mergedTransfers;
            mergedTransfers.reserve(totalTransfers);
            for (const auto& chunkTransfers : chunkProvenanceTransfers) {
                mergedTransfers.insert(mergedTransfers.end(), chunkTransfers.begin(), chunkTransfers.end());
            }
            applyProvenanceSubductionAndArcTransfers(stateInOut.provenanceState, mergedTransfers,
                                                     stateInOut.provenanceState.currentElapsedSeconds);
        }
    }

    // Pass 3: Deterministically bucket-partition and commit conserved offset arc magmatism onto the overriding plate,
    // applying unified igneous damage annealing once per cell across both arc crustal layers (1T == NT bitwise).
    std::vector<CellArcMassRecord> allArcCellMassRecords;
    std::size_t totalArcDeposits = 0U;
    for (const auto& chunkDeposits : chunkArcDeposits) {
        totalArcDeposits += chunkDeposits.size();
    }
    if (totalArcDeposits > 0U) {
        constexpr std::array<std::uint32_t, 2> arcTargetLayers{lowerCrustLayerIndex, upperCrustLayerIndex};
        const std::size_t totalBuckets = 2U * chunkCount;
        std::vector<std::uint32_t> chunkBucketCounts(chunkCount * totalBuckets, 0U);

        const auto countSourceChunkBuckets = [&](std::size_t sourceChunk) noexcept {
            std::uint32_t* localCounts = chunkBucketCounts.data() + sourceChunk * totalBuckets;
            for (const auto& deposit : chunkArcDeposits[sourceChunk]) {
                if (deposit.targetCellIndex < cellCount) {
                    const std::size_t bucketIndex =
                        static_cast<std::size_t>(deposit.targetLayerSlot) * chunkCount +
                        (static_cast<std::size_t>(deposit.targetCellIndex) / subductionChunkSize);
                    ++localCounts[bucketIndex];
                }
            }
        };
        if (workQueue != nullptr && chunkCount >= 2U) {
            workQueue->runBatch(chunkCount, countSourceChunkBuckets);
        } else {
            for (std::size_t sourceChunk = 0U; sourceChunk < chunkCount; ++sourceChunk) {
                countSourceChunkBuckets(sourceChunk);
            }
        }

        std::vector<std::size_t> bucketOffsets(totalBuckets + 1U, 0U);
        std::vector<std::size_t> chunkWriteOffsets(chunkCount * totalBuckets, 0U);
        std::size_t validDepositCount = 0U;
        for (std::size_t bucketIndex = 0U; bucketIndex < totalBuckets; ++bucketIndex) {
            bucketOffsets[bucketIndex] = validDepositCount;
            for (std::size_t sourceChunk = 0U; sourceChunk < chunkCount; ++sourceChunk) {
                chunkWriteOffsets[sourceChunk * totalBuckets + bucketIndex] = validDepositCount;
                validDepositCount += chunkBucketCounts[sourceChunk * totalBuckets + bucketIndex];
            }
        }
        bucketOffsets[totalBuckets] = validDepositCount;

        if (validDepositCount > 0U) {
            std::vector<PendingArcDeposit> partitionedDeposits(validDepositCount);
            const auto scatterSourceChunk = [&](std::size_t sourceChunk) noexcept {
                std::size_t* writeOffsets = chunkWriteOffsets.data() + sourceChunk * totalBuckets;
                for (const auto& deposit : chunkArcDeposits[sourceChunk]) {
                    if (deposit.targetCellIndex < cellCount) {
                        const std::size_t bucketIndex =
                            static_cast<std::size_t>(deposit.targetLayerSlot) * chunkCount +
                            (static_cast<std::size_t>(deposit.targetCellIndex) / subductionChunkSize);
                        partitionedDeposits[writeOffsets[bucketIndex]++] = deposit;
                    }
                }
            };
            if (workQueue != nullptr && chunkCount >= 2U) {
                workQueue->runBatch(chunkCount, scatterSourceChunk);
            } else {
                for (std::size_t sourceChunk = 0U; sourceChunk < chunkCount; ++sourceChunk) {
                    scatterSourceChunk(sourceChunk);
                }
            }

            std::array<std::vector<std::vector<StratigraphyCellSpeciesUpdate>>, 2> arcLayerChunkUpdates{};
            arcLayerChunkUpdates[0].resize(chunkCount);
            arcLayerChunkUpdates[1].resize(chunkCount);
            std::vector<std::uint32_t> chunkActiveArcCellCounts(chunkCount, 0U);
            std::vector<std::vector<CellArcMassRecord>> chunkArcMassRecords(chunkCount);
            const std::array<const std::vector<std::uint32_t>*, 2> targetLayerInventoryCells{
                &stateInOut.layerMultiSpeciesInventories[lowerCrustLayerIndex].cellIndices,
                &stateInOut.layerMultiSpeciesInventories[upperCrustLayerIndex].cellIndices,
            };

            const auto applyTargetBucket = [&](std::size_t targetBucket) {
                const std::uint32_t beginCell = static_cast<std::uint32_t>(targetBucket * subductionChunkSize);
                const std::uint32_t endCell =
                    static_cast<std::uint32_t>(std::min<std::size_t>(beginCell + subductionChunkSize, cellCount));
                const std::uint32_t localCellCount = endCell - beginCell;
                std::array<std::uint8_t, subductionChunkSize> touchedLocalCells{};
                std::array<double, subductionChunkSize> priorCrustalThicknessByLocalCell{};
                std::array<double, subductionChunkSize> addedArcThicknessByLocalCell{};
                std::array<double, subductionChunkSize> addedArcMassByLocalCell{};
                std::array<std::uint32_t, subductionChunkSize + 1U> cellDepositOffsets{};
                std::array<std::uint32_t, subductionChunkSize> cellDepositWriteCursors{};
                std::array<world::CompensatedSum, maximumIndexedSpeciesKey> speciesVolumeSums{};
                std::array<SpeciesThicknessContribution, maximumIndexedSpeciesKey> cellContributions{};
                std::vector<CompactArcSpeciesDeposit> localOrderedDeposits;
                std::uint32_t localActiveArcCount = 0U;

                for (std::uint32_t layerSlot = 0U; layerSlot < 2U; ++layerSlot) {
                    const std::size_t bucketIndex = static_cast<std::size_t>(layerSlot) * chunkCount + targetBucket;
                    const std::size_t bucketBegin = bucketOffsets[bucketIndex];
                    const std::size_t bucketEnd = bucketOffsets[bucketIndex + 1U];
                    if (bucketBegin == bucketEnd) {
                        continue;
                    }

                    std::fill(cellDepositOffsets.begin(), cellDepositOffsets.begin() + localCellCount + 1U, 0U);
                    for (std::size_t depositIndex = bucketBegin; depositIndex < bucketEnd; ++depositIndex) {
                        const std::uint32_t localCell = partitionedDeposits[depositIndex].targetCellIndex - beginCell;
                        ++cellDepositOffsets[localCell + 1U];
                    }
                    for (std::uint32_t localCell = 0U; localCell < localCellCount; ++localCell) {
                        cellDepositOffsets[localCell + 1U] += cellDepositOffsets[localCell];
                        cellDepositWriteCursors[localCell] = cellDepositOffsets[localCell];
                    }

                    localOrderedDeposits.resize(bucketEnd - bucketBegin);
                    for (std::size_t depositIndex = bucketBegin; depositIndex < bucketEnd; ++depositIndex) {
                        const auto& deposit = partitionedDeposits[depositIndex];
                        const std::uint32_t localCell = deposit.targetCellIndex - beginCell;
                        localOrderedDeposits[cellDepositWriteCursors[localCell]++] = CompactArcSpeciesDeposit{
                            .speciesKey = deposit.speciesKey,
                            .volumeCubicMeters = deposit.volumeCubicMeters,
                        };
                    }

                    const std::uint32_t layerIndex = arcTargetLayers[layerSlot];
                    const auto& inventoryCells = *targetLayerInventoryCells[layerSlot];
                    std::size_t inventoryCursor = findStratigraphyInventoryCursorStart(inventoryCells, beginCell);
                    auto& localUpdates = arcLayerChunkUpdates[layerSlot][targetBucket];

                    for (std::uint32_t localCell = 0U; localCell < localCellCount; ++localCell) {
                        const std::uint32_t cellBegin = cellDepositOffsets[localCell];
                        const std::uint32_t cellEnd = cellDepositOffsets[localCell + 1U];
                        if (cellBegin == cellEnd) {
                            continue;
                        }
                        const std::uint32_t targetCell = beginCell + localCell;
                        const double cellArea = cellAreas[targetCell];
                        if (!(cellArea > 0.0)) {
                            continue;
                        }

                        std::uint32_t activeSpeciesMask = 0U;
                        for (std::uint32_t slot = cellBegin; slot < cellEnd; ++slot) {
                            const auto& entry = localOrderedDeposits[slot];
                            if (entry.speciesKey == 0U || entry.speciesKey >= maximumIndexedSpeciesKey) {
                                continue;
                            }
                            const std::uint32_t bit = std::uint32_t{1U} << entry.speciesKey;
                            if ((activeSpeciesMask & bit) == 0U) {
                                activeSpeciesMask |= bit;
                                speciesVolumeSums[entry.speciesKey] = {};
                            }
                            world::accumulate(speciesVolumeSums[entry.speciesKey], entry.volumeCubicMeters);
                        }

                        std::uint32_t contributionCount = 0U;
                        double layerAddedThickness = 0.0;
                        double layerAddedMass = 0.0;
                        std::uint32_t remainingMask = activeSpeciesMask;
                        while (remainingMask != 0U) {
                            const auto speciesKey = static_cast<std::uint8_t>(std::countr_zero(remainingMask));
                            remainingMask &= remainingMask - 1U;
                            const double speciesVolume = world::combined(speciesVolumeSums[speciesKey]);
                            const double thicknessMeters = speciesVolume / cellArea;
                            if (thicknessMeters > 0.0 && contributionCount < maximumIndexedSpeciesKey) {
                                cellContributions[contributionCount++] = SpeciesThicknessContribution{
                                    .speciesKey = speciesKey,
                                    .thicknessMeters = thicknessMeters,
                                };
                                layerAddedThickness += thicknessMeters;
                                layerAddedMass += speciesVolume * speciesReferenceDensity(lookup, speciesKey);
                            }
                        }

                        if (contributionCount > 0U) {
                            if (touchedLocalCells[localCell] == 0U) {
                                touchedLocalCells[localCell] = 1U;
                                priorCrustalThicknessByLocalCell[localCell] =
                                    computeCellTotalCrustalThicknessMeters(stateInOut, targetCell);
                            }
                            addedArcThicknessByLocalCell[localCell] += layerAddedThickness;
                            addedArcMassByLocalCell[localCell] += layerAddedMass;

                            const double existingThickness = std::max(
                                static_cast<double>(stateInOut.layerThicknessMeters[layerIndex][targetCell]), 0.0);
                            const std::uint32_t existingSlot =
                                advanceStratigraphyInventoryCursor(inventoryCells, inventoryCursor, targetCell);
                            mixLayerMultiSpeciesCompositionIntoBuffer(stateInOut, layerIndex, targetCell,
                                                                      existingThickness,
                                                                      std::span<const SpeciesThicknessContribution>(
                                                                          cellContributions.data(), contributionCount),
                                                                      localUpdates, existingSlot, true);
                        }
                    }
                }

                auto& localMassRecords = chunkArcMassRecords[targetBucket];
                for (std::uint32_t localCell = 0U; localCell < localCellCount; ++localCell) {
                    if (touchedLocalCells[localCell] == 0U) {
                        continue;
                    }
                    const std::uint32_t targetCell = beginCell + localCell;
                    const double addedThickness = addedArcThicknessByLocalCell[localCell];
                    if ((addedThickness / durationSeconds) >= minimumActiveArcEmplacementRateMetersPerSecond) {
                        ++localActiveArcCount;
                    }
                    if (addedThickness > 0.0 && targetCell < stateInOut.plasticDamage.size()) {
                        const double mechanicalLithosphereMeters =
                            (targetCell < inputs.lithosphereThicknessMeters.size())
                                ? std::max(inputs.lithosphereThicknessMeters[targetCell],
                                           priorCrustalThicknessByLocalCell[localCell])
                                : priorCrustalThicknessByLocalCell[localCell];
                        const double annealedDamage = annealDamageFromNewIntactCrustalEmplacement(
                            static_cast<double>(stateInOut.plasticDamage[targetCell]), mechanicalLithosphereMeters,
                            addedThickness);
                        stateInOut.plasticDamage[targetCell] = static_cast<float>(annealedDamage);
                    }
                    // Subduction arc emplacement redistributes subducted crustal mass without depleting 3D mantle
                    // peridotite, so depleted harzburgite cratonic keel is never conjured here (F03).
                    if (addedArcMassByLocalCell[localCell] > 0.0) {
                        localMassRecords.push_back(CellArcMassRecord{
                            .cellIndex = targetCell,
                            .massKilograms = addedArcMassByLocalCell[localCell],
                        });
                    }
                }
                chunkActiveArcCellCounts[targetBucket] = localActiveArcCount;
            };

            if (workQueue != nullptr && chunkCount >= 2U) {
                workQueue->runBatch(chunkCount, applyTargetBucket);
            } else {
                for (std::size_t targetBucket = 0U; targetBucket < chunkCount; ++targetBucket) {
                    applyTargetBucket(targetBucket);
                }
            }

            for (std::size_t bucketIndex = 0U; bucketIndex < chunkCount; ++bucketIndex) {
                summary.activeArcCellCount += chunkActiveArcCellCounts[bucketIndex];
                allArcCellMassRecords.insert(allArcCellMassRecords.end(), chunkArcMassRecords[bucketIndex].begin(),
                                             chunkArcMassRecords[bucketIndex].end());
            }
            for (std::uint32_t layerSlot = 0U; layerSlot < 2U; ++layerSlot) {
                applyStratigraphyMultiSpeciesUpdates(
                    stateInOut.layerMultiSpeciesInventories[arcTargetLayers[layerSlot]],
                    arcLayerChunkUpdates[layerSlot]);
            }
        }
    }

    if (hasBoundWaterState) {
        std::size_t totalArcWaterDeposits = 0U;
        for (const auto& chunkWaterDeposits : chunkArcWaterDeposits) {
            totalArcWaterDeposits += chunkWaterDeposits.size();
        }
        if (totalArcWaterDeposits > 0U) {
            std::vector<PendingArcWaterDeposit> mergedWaterDeposits;
            mergedWaterDeposits.reserve(totalArcWaterDeposits);
            for (const auto& chunkWaterDeposits : chunkArcWaterDeposits) {
                mergedWaterDeposits.insert(mergedWaterDeposits.end(), chunkWaterDeposits.begin(),
                                           chunkWaterDeposits.end());
            }
            std::ranges::stable_sort(mergedWaterDeposits, [](const PendingArcWaterDeposit& left,
                                                             const PendingArcWaterDeposit& right) noexcept {
                return left.targetCellIndex < right.targetCellIndex;
            });
            std::size_t cursor = 0U;
            while (cursor < mergedWaterDeposits.size()) {
                const std::uint32_t targetCell = mergedWaterDeposits[cursor].targetCellIndex;
                world::CompensatedSum cellWaterSum{};
                while (cursor < mergedWaterDeposits.size() &&
                       mergedWaterDeposits[cursor].targetCellIndex == targetCell) {
                    world::accumulate(cellWaterSum, mergedWaterDeposits[cursor].waterMassKilograms);
                    ++cursor;
                }
                const double cellArea = targetCell < cellCount ? cellAreas[targetCell] : 0.0;
                const double addedWaterMass = world::combined(cellWaterSum);
                if (cellArea > 0.0 && addedWaterMass > 0.0) {
                    const double priorWaterPerArea =
                        std::max(static_cast<double>(
                                     stateInOut.layerBoundWaterMassPerSquareMeter[upperCrustLayerIndex][targetCell]),
                                 0.0);
                    stateInOut.layerBoundWaterMassPerSquareMeter[upperCrustLayerIndex][targetCell] =
                        static_cast<float>(priorWaterPerArea + (addedWaterMass / cellArea));
                }
            }
        }
    }

    // Smooth flux-tied flexural trench drawdown over physical flexural length scale L_flex = 100 km reusing
    // conservative Voronoi diffusion, then enforce exact spherical area-weighted zero mean.
    if (trenchFlexuralDrawdownMetersOut != nullptr &&
        std::ranges::any_of(rawTrenchDrawdown, [](double drawdown) noexcept {
            return drawdown != 0.0;
        })) {
        std::vector<double> smoothedDrawdown = rawTrenchDrawdown;
        const double totalDiffusionWeight = 0.5 * (trenchFlexuralLengthScaleMeters * trenchFlexuralLengthScaleMeters) /
                                            std::max(meanCellSpacingMeters * meanCellSpacingMeters, 1.0);
        const std::uint32_t flexuralPassCount =
            std::clamp<std::uint32_t>(static_cast<std::uint32_t>(std::ceil(totalDiffusionWeight / 0.70)), 1U, 16U);
        const double flexuralSmoothingStrength =
            std::clamp(totalDiffusionWeight / static_cast<double>(flexuralPassCount), 0.0, 0.75);
        smoothVoronoiScalarFieldConservatively(surfaceGrid, smoothedDrawdown, flexuralPassCount,
                                               flexuralSmoothingStrength, workQueue);

        world::CompensatedSum weightedSum{};
        world::CompensatedSum solidAngleSum{};
        for (std::uint32_t currentCell = 0U; currentCell < cellCount; ++currentCell) {
            const double solidAngle = surfaceGrid.cellSolidAnglesSteradians[currentCell];
            world::accumulate(weightedSum, solidAngle * smoothedDrawdown[currentCell]);
            world::accumulate(solidAngleSum, solidAngle);
        }
        const double totalSolidAngle = world::combined(solidAngleSum);
        const double meanDrawdown = totalSolidAngle > 0.0 ? (world::combined(weightedSum) / totalSolidAngle) : 0.0;
        for (std::uint32_t currentCell = 0U; currentCell < cellCount; ++currentCell) {
            (*trenchFlexuralDrawdownMetersOut)[currentCell] = smoothedDrawdown[currentCell] - meanDrawdown;
        }
    }

    world::CompensatedSum totalSubductedVolume{};
    world::CompensatedSum totalSubductedMass{};
    world::CompensatedSum totalRecycledVolume{};
    world::CompensatedSum totalRecycledMass{};
    world::CompensatedSum totalArcVolume{};
    world::CompensatedSum totalArcMass{};
    world::CompensatedSum totalSubductedWaterMass{};
    world::CompensatedSum totalArcRetainedWaterMass{};
    world::CompensatedSum totalDegassedWaterMass{};
    world::CompensatedSum totalMantleRecycledWaterMass{};
    for (const auto& chunkSummary : chunkSummaries) {
        world::accumulate(totalSubductedVolume, chunkSummary.subductedCrustVolumeCubicMeters);
        world::accumulate(totalSubductedMass, chunkSummary.subductedCrustMassKilograms);
        world::accumulate(totalRecycledVolume, chunkSummary.mantleRecycledVolumeCubicMeters);
        world::accumulate(totalRecycledMass, chunkSummary.mantleRecycledMassKilograms);
        world::accumulate(totalArcVolume, chunkSummary.arcEmplacedVolumeCubicMeters);
        world::accumulate(totalArcMass, chunkSummary.arcEmplacedMassKilograms);
        world::accumulate(totalSubductedWaterMass, chunkSummary.subductedBoundWaterMassKilograms);
        world::accumulate(totalArcRetainedWaterMass, chunkSummary.arcRetainedWaterMassKilograms);
        world::accumulate(totalDegassedWaterMass, chunkSummary.degassedWaterMassKilograms);
        world::accumulate(totalMantleRecycledWaterMass, chunkSummary.mantleRecycledWaterMassKilograms);
        summary.activeTrenchCellCount += chunkSummary.activeTrenchCellCount;
        summary.maximumDenseSubductedFraction =
            std::max(summary.maximumDenseSubductedFraction, chunkSummary.maximumDenseSubductedFraction);
        summary.maximumVolumeSubductedFraction =
            std::max(summary.maximumVolumeSubductedFraction, chunkSummary.maximumVolumeSubductedFraction);
        summary.maximumSurfaceAreaConsumedFraction =
            std::max(summary.maximumSurfaceAreaConsumedFraction, chunkSummary.maximumSurfaceAreaConsumedFraction);
    }
    summary.subductedCrustVolumeCubicMeters = world::combined(totalSubductedVolume);
    summary.subductedCrustMassKilograms = world::combined(totalSubductedMass);
    summary.mantleRecycledVolumeCubicMeters = world::combined(totalRecycledVolume);
    summary.mantleRecycledMassKilograms = world::combined(totalRecycledMass);
    summary.arcEmplacedVolumeCubicMeters = world::combined(totalArcVolume);
    summary.arcEmplacedMassKilograms = world::combined(totalArcMass);
    summary.subductedBoundWaterMassKilograms = world::combined(totalSubductedWaterMass);
    summary.arcRetainedWaterMassKilograms = world::combined(totalArcRetainedWaterMass);
    summary.degassedWaterMassKilograms = world::combined(totalDegassedWaterMass);
    summary.mantleRecycledWaterMassKilograms = world::combined(totalMantleRecycledWaterMass);
    stateInOut.totalDegassedWaterMassKilograms += summary.degassedWaterMassKilograms;
    stateInOut.totalMantleRecycledWaterMassKilograms += summary.mantleRecycledWaterMassKilograms;
    computeArcFluxAreaFractions(surfaceGrid, allArcCellMassRecords, summary.arcEmplacedMassKilograms,
                                summary.arcFluxFiftyPercentAreaFraction, summary.arcFluxNinetyPercentAreaFraction);
    if (trackColumnSubductionRecycled) {
        mergeSortedColumnRecycledCrustMasses(chunkSubductionRecycled, summary.columnSubductionRecycledMasses);
    }
    return summary;
}

} // namespace derivean::simulation::crustalSurface
