// Cohesive mantle-to-surface thin-shell coupling kernel (~800 lines): barycentrically interpolates L_mantle fields,
// integrates the 2D mechanical lithosphere [0, H_lith] brittle-ductile yield envelope with explicit physical
// pore-fluid pressure ratio lambda (independent of 3D K-1 shell thickness and free of cratonic yield double-boost),
// evaluates same-depth conductive+convective temperature at keel reference depth, applies strictly local conserved
// depleted harzburgite cratonic keel rigidity and Jordan (1978) / Pollack (1986) / Schutt & Lesher (2006) / Pearson
// et al. (2021) isopycnic chemical buoyancy, couples advected 2D oceanic thermal boundary-layer lithosphere thickness
// (Parsons & Sclater 1977; Stein & Stein 1992) and persistent one-sided trench slab pull into Turcotte & Schubert Eq.
// 6.382 ridge push and Hager/Hoggard dynamic topography with exact zero mean.
#include "crustal-surface/fn/PopulateThinShellInputs.hpp"

#include "crustal-surface/constant/CratonicKeelConstants.hpp"
#include "crustal-surface/fn/SmoothVoronoiScalarField.hpp"
#include "crustal-surface/fn/StratigraphyMultiSpeciesInventory.hpp"
#include "gravity/constant/NewtonianGravitationalConstant.hpp"
#include "matter/fn/ColumnGeometry.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "rheology/fn/ShearViscosity.hpp"
#include "thermodynamics/fn/MaterialEvaluation.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <array>
#include <cmath>

namespace derivean::simulation::crustalSurface {
namespace {

constexpr double minimumThinShellThicknessMeters = 1000.0;

// Evaluates physical temperature [K] at exact depth targetDepthMeters along the column's continuous
// conductive+convective radial profile anchored to (0, T_skin), (z_{K-1}, T_{K-1}), the resolved conductive thermal
// boundary-layer base (z_BL, T_BL <= T_solidus(z_BL)) when z_BL > z_{K-1}, and (z_{K-2}, T_{K-2}), eliminating the
// K-2 (~270 km) vs 100 km depth mismatch while returning super-liquidus temperatures whenever 100 km is molten.
[[nodiscard]] double evaluateColumnTemperatureAtDepthMeters(
    double targetDepthMeters, double surfaceSkinTemperatureKelvin, double surfaceShellMidDepthMeters,
    double surfaceShellTemperatureKelvin, double mantleShellMidDepthMeters, double mantleShellTemperatureKelvin,
    double conductiveLithosphereThicknessMeters, const thermodynamics::MaterialEquationOfState* basementEquation,
    double mantleDensityKilogramsPerCubicMeter, double gravityMetersPerSecondSquared) noexcept {
    const double safeSurfaceMidDepth = std::max(surfaceShellMidDepthMeters, 1.0);
    const double safeMantleMidDepth = std::max(mantleShellMidDepthMeters, safeSurfaceMidDepth + 1.0);
    const auto interpolateRadialShells = [&](double depthMeters) noexcept {
        const double clampedDepth = std::max(depthMeters, 0.0);
        if (clampedDepth <= safeSurfaceMidDepth) {
            const double fraction = clampedDepth / safeSurfaceMidDepth;
            return surfaceSkinTemperatureKelvin +
                   fraction * (surfaceShellTemperatureKelvin - surfaceSkinTemperatureKelvin);
        }
        if (clampedDepth <= safeMantleMidDepth) {
            const double fraction = (clampedDepth - safeSurfaceMidDepth) / (safeMantleMidDepth - safeSurfaceMidDepth);
            return surfaceShellTemperatureKelvin +
                   fraction * (mantleShellTemperatureKelvin - surfaceShellTemperatureKelvin);
        }
        return mantleShellTemperatureKelvin;
    };

    const double clampedTargetDepth = std::max(targetDepthMeters, 0.0);
    if (basementEquation != nullptr && conductiveLithosphereThicknessMeters > safeSurfaceMidDepth) {
        const double boundaryDepthMeters = std::min(conductiveLithosphereThicknessMeters, safeMantleMidDepth);
        const double boundaryPressurePascals =
            mantleDensityKilogramsPerCubicMeter * gravityMetersPerSecondSquared * boundaryDepthMeters;
        const double boundarySolidusKelvin =
            thermodynamics::solidusTemperatureKelvin(*basementEquation, boundaryPressurePascals);
        const double radialAtBoundaryKelvin = interpolateRadialShells(boundaryDepthMeters);
        const double boundaryTemperatureKelvin =
            std::max(surfaceShellTemperatureKelvin, std::min(radialAtBoundaryKelvin, boundarySolidusKelvin));
        if (clampedTargetDepth <= safeSurfaceMidDepth) {
            return interpolateRadialShells(clampedTargetDepth);
        }
        if (clampedTargetDepth <= boundaryDepthMeters) {
            const double fraction =
                (clampedTargetDepth - safeSurfaceMidDepth) / std::max(boundaryDepthMeters - safeSurfaceMidDepth, 1.0);
            return surfaceShellTemperatureKelvin +
                   fraction * (boundaryTemperatureKelvin - surfaceShellTemperatureKelvin);
        }
        if (clampedTargetDepth <= safeMantleMidDepth) {
            const double fraction =
                (clampedTargetDepth - boundaryDepthMeters) / std::max(safeMantleMidDepth - boundaryDepthMeters, 1.0);
            return boundaryTemperatureKelvin + fraction * (mantleShellTemperatureKelvin - boundaryTemperatureKelvin);
        }
        return mantleShellTemperatureKelvin;
    }
    return interpolateRadialShells(clampedTargetDepth);
}

void smoothAndCenterDynamicTopographyField(const world::voronoiSphere::VoronoiSphereGrid& surfaceGrid,
                                           std::uint32_t coarseToFineSmoothingPasses,
                                           std::vector<double>& dynamicTopographyInOut, core::WorkQueue* workQueue) {
    const std::uint32_t cellCount = surfaceGrid.totalCellCount;
    if (dynamicTopographyInOut.size() != cellCount) {
        return;
    }
    if (coarseToFineSmoothingPasses > 0U) {
        smoothVoronoiScalarFieldConservatively(surfaceGrid, dynamicTopographyInOut, coarseToFineSmoothingPasses, 0.75,
                                               workQueue);
    }
    world::CompensatedSum weightedDynamicSum{};
    world::CompensatedSum solidAngleSum{};
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const double solidAngle = surfaceGrid.cellSolidAnglesSteradians[cellIndex];
        world::accumulate(weightedDynamicSum, solidAngle * dynamicTopographyInOut[cellIndex]);
        world::accumulate(solidAngleSum, solidAngle);
    }
    const double totalSolidAngle = world::combined(solidAngleSum);
    const double meanDynamicTopography =
        totalSolidAngle > 0.0 ? (world::combined(weightedDynamicSum) / totalSolidAngle) : 0.0;
    if (meanDynamicTopography != 0.0) {
        for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
            dynamicTopographyInOut[cellIndex] -= meanDynamicTopography;
        }
    }
}

} // namespace

MechanicalLithosphereYieldProfile evaluateMechanicalLithosphereYieldProfile(
    double lithosphereThicknessMeters, double crustalThicknessMeters, double crustalDensityKilogramsPerCubicMeter,
    double mantleDensityKilogramsPerCubicMeter, double gravityMetersPerSecondSquared,
    double surfaceSkinTemperatureKelvin, double lithosphereBaseTemperatureKelvin, double porePressureRatio,
    const thermodynamics::MaterialEquationOfState* crustEquation,
    const thermodynamics::MaterialEquationOfState* basementEquation, double solidCoherence,
    double dehydratedKeelThicknessMeters, double referenceStrainRatePerSecond) noexcept {
    constexpr int segmentSampleCount = 8;
    constexpr double defaultFrictionCoefficient = 0.60;
    constexpr double defaultCohesionPascals = 20.0e6;
    constexpr double minimumYieldStressPascals = 1.0e5;
    constexpr double maximumCreepViscosityPascalSeconds = 1.0e25;

    const double safeLithosphereThickness = std::max(lithosphereThicknessMeters, 1.0);
    const double safeCrustalThickness = std::clamp(crustalThicknessMeters, 0.0, safeLithosphereThickness);
    const double safeCrustDensity = std::max(crustalDensityKilogramsPerCubicMeter, 1.0);
    const double safeMantleDensity = std::max(mantleDensityKilogramsPerCubicMeter, 1.0);
    const double safeGravity = std::max(gravityMetersPerSecondSquared, 0.0);
    const double safeSkinTemperature = std::max(surfaceSkinTemperatureKelvin, 1.0);
    const double safeBaseTemperature = std::max(lithosphereBaseTemperatureKelvin, safeSkinTemperature);
    const double effectiveStressFactor = 1.0 - std::clamp(porePressureRatio, 0.0, 0.99);
    const double clampedSolidCoherence = std::clamp(solidCoherence, 0.0, 1.0);
    const double safeStrainRate = std::max(referenceStrainRatePerSecond, 1.0e-18);

    const auto* activeCrustEquation =
        (safeCrustalThickness > 0.0 && crustEquation != nullptr) ? crustEquation : basementEquation;
    const auto* activeMantleEquation = (basementEquation != nullptr) ? basementEquation : activeCrustEquation;
    const double surfaceFriction = activeCrustEquation != nullptr
                                       ? std::max(activeCrustEquation->internalFrictionCoefficient, 0.0)
                                       : defaultFrictionCoefficient;
    const double surfaceCohesion = activeCrustEquation != nullptr
                                       ? std::max(activeCrustEquation->cohesionPascals, minimumYieldStressPascals)
                                       : defaultCohesionPascals;

    if (!(clampedSolidCoherence > 1.0e-6)) {
        return MechanicalLithosphereYieldProfile{
            .depthAveragedYieldStressPascals = surfaceCohesion,
            .thrustYieldStressPascals = surfaceCohesion,
            .strikeSlipYieldStressPascals = surfaceCohesion,
            .normalYieldStressPascals = surfaceCohesion,
            .depthIntegratedYieldForceNewtonsPerMeter = surfaceCohesion * safeLithosphereThickness,
            .brittleDuctileTransitionDepthMeters = 0.0,
            .surfaceFrictionCoefficient = surfaceFriction,
        };
    }

    const double clampedKeelThickness = std::clamp(dehydratedKeelThicknessMeters, 0.0, safeLithosphereThickness);
    const double keelStartDepthMeters =
        std::clamp(safeLithosphereThickness - clampedKeelThickness, safeCrustalThickness, safeLithosphereThickness);
    const double dehydratedKeelCreepMultiplier =
        clampedKeelThickness > 0.0 ? std::exp(cratonicCreepViscosityLogarithmBoost) : 1.0;

    // Exact piecewise-homogeneous material partition of [0, H_lith]:
    //   layer 0: [0, H_crust]             (crust, keelBoost = 1)
    //   layer 1: [H_crust, z_keel]        (normal lithospheric mantle, keelBoost = 1)
    //   layer 2: [z_keel, H_lith]         (dehydrated cratonic keel mantle, keelBoost = exp(boost))
    // Splitting quadrature endpoints directly on BOTH Moho and the keel interface eliminates all midpoint step
    // discontinuities (Astra M1: zero 18.85% jump across +-1 cm keel shifts and zero 0.999 * H_lith cliff).
    struct DepthLayerSegment {
        double startDepthMeters = 0.0;
        double endDepthMeters = 0.0;
        bool insideCrust = false;
        double keelViscosityMultiplier = 1.0;
    };

    const std::array<DepthLayerSegment, 3U> materialLayers{{
        {0.0, safeCrustalThickness, true, 1.0},
        {safeCrustalThickness, keelStartDepthMeters, false, 1.0},
        {keelStartDepthMeters, safeLithosphereThickness, false, dehydratedKeelCreepMultiplier},
    }};

    double integratedThrustForceNewtonsPerMeter = 0.0;
    double integratedStrikeSlipForceNewtonsPerMeter = 0.0;
    double integratedNormalForceNewtonsPerMeter = 0.0;
    double brittleDuctileTransitionDepthMeters = 0.0;
    double previousDepthMeters = 0.0;
    double previousBrittleMinusDuctile = 0.0;
    bool hasPreviousSample = false;
    bool crossedIntoDuctile = false;

    for (const auto& layer : materialLayers) {
        const double segmentLength = layer.endDepthMeters - layer.startDepthMeters;
        if (!(segmentLength > 0.0)) {
            continue;
        }
        const auto* localEquation = layer.insideCrust ? activeCrustEquation : activeMantleEquation;
        const double localFriction = localEquation != nullptr
                                         ? std::max(localEquation->internalFrictionCoefficient, 0.0)
                                         : defaultFrictionCoefficient;
        const double localCohesion = localEquation != nullptr
                                         ? std::max(localEquation->cohesionPascals, minimumYieldStressPascals)
                                         : defaultCohesionPascals;
        // Exact Mohr-Coulomb maximum shear stress tau_max = (sigma_1 - sigma_3)/2 in the same second-invariant
        // convention as viscous deviatoric stress tau_II = 2 * eta * eps_II (Anderson 1905; Sibson 1974; Townend 2006
        // Ch. 3):
        //   sin(phi) = mu / sqrt(1 + mu^2), cos(phi) = 1 / sqrt(1 + mu^2)
        //   tau_strikeSlip = C cos(phi) + sigma'_v sin(phi)
        //   tau_thrust     = tau_strikeSlip / (1 - sin(phi))
        //   tau_normal     = tau_strikeSlip / (1 + sin(phi))
        const double frictionHypotenuse = std::hypot(1.0, localFriction);
        const double sineFrictionAngle = localFriction / frictionHypotenuse;
        const double cosineFrictionAngle = 1.0 / frictionHypotenuse;
        const double inverseThrustDenominator = 1.0 / std::max(1.0 - sineFrictionAngle, 1.0e-6);
        const double inverseNormalDenominator = 1.0 / (1.0 + sineFrictionAngle);

        const double sliceThickness = segmentLength / static_cast<double>(segmentSampleCount);
        for (int sliceIndex = 0; sliceIndex < segmentSampleCount; ++sliceIndex) {
            const double depthMeters =
                layer.startDepthMeters + (static_cast<double>(sliceIndex) + 0.5) * sliceThickness;
            const double localPressurePascals =
                layer.insideCrust ? (safeCrustDensity * safeGravity * depthMeters)
                                  : (safeCrustDensity * safeGravity * safeCrustalThickness +
                                     safeMantleDensity * safeGravity * (depthMeters - safeCrustalThickness));
            const double localTemperatureKelvin = safeSkinTemperature + (depthMeters / safeLithosphereThickness) *
                                                                            (safeBaseTemperature - safeSkinTemperature);

            const double effectiveOverburdenPascals = effectiveStressFactor * localPressurePascals;
            const double brittleStrikeSlipPascals =
                localCohesion * cosineFrictionAngle + effectiveOverburdenPascals * sineFrictionAngle;
            const double brittleThrustPascals = brittleStrikeSlipPascals * inverseThrustDenominator;
            const double brittleNormalPascals = brittleStrikeSlipPascals * inverseNormalDenominator;

            double localCreepViscosity = maximumCreepViscosityPascalSeconds;
            if (localEquation != nullptr) {
                const double rawCreepViscosity = rheology::computeSolidCreepViscosityFromEquationOfState(
                    *localEquation, localPressurePascals, localTemperatureKelvin);
                if (rawCreepViscosity > 0.0 && std::isfinite(rawCreepViscosity)) {
                    localCreepViscosity =
                        std::min(rawCreepViscosity * layer.keelViscosityMultiplier, maximumCreepViscosityPascalSeconds);
                }
            }
            const double ductileStressPascals = 2.0 * localCreepViscosity * safeStrainRate;
            integratedThrustForceNewtonsPerMeter +=
                std::min(brittleThrustPascals, ductileStressPascals) * sliceThickness;
            integratedStrikeSlipForceNewtonsPerMeter +=
                std::min(brittleStrikeSlipPascals, ductileStressPascals) * sliceThickness;
            integratedNormalForceNewtonsPerMeter +=
                std::min(brittleNormalPascals, ductileStressPascals) * sliceThickness;

            const double brittleMinusDuctile = brittleStrikeSlipPascals - ductileStressPascals;
            if (!crossedIntoDuctile) {
                if (brittleMinusDuctile > 0.0) {
                    if (hasPreviousSample && previousBrittleMinusDuctile <= 0.0) {
                        const double span = brittleMinusDuctile - previousBrittleMinusDuctile;
                        const double crossingFraction =
                            span > 0.0 ? std::clamp(-previousBrittleMinusDuctile / span, 0.0, 1.0) : 0.0;
                        brittleDuctileTransitionDepthMeters =
                            previousDepthMeters + crossingFraction * (depthMeters - previousDepthMeters);
                    }
                    crossedIntoDuctile = true;
                } else {
                    brittleDuctileTransitionDepthMeters = depthMeters;
                }
            }
            previousDepthMeters = depthMeters;
            previousBrittleMinusDuctile = brittleMinusDuctile;
            hasPreviousSample = true;
        }
    }

    const auto blendCoherentYield = [&](double integratedForceNewtonsPerMeter) noexcept {
        const double rawDepthAveraged =
            std::max(minimumYieldStressPascals, integratedForceNewtonsPerMeter / safeLithosphereThickness);
        return std::max(minimumYieldStressPascals,
                        surfaceCohesion + clampedSolidCoherence * (rawDepthAveraged - surfaceCohesion));
    };
    const double blendedThrustYield = blendCoherentYield(integratedThrustForceNewtonsPerMeter);
    const double blendedStrikeSlipYield = blendCoherentYield(integratedStrikeSlipForceNewtonsPerMeter);
    const double blendedNormalYield = blendCoherentYield(integratedNormalForceNewtonsPerMeter);
    return MechanicalLithosphereYieldProfile{
        .depthAveragedYieldStressPascals = blendedStrikeSlipYield,
        .thrustYieldStressPascals = blendedThrustYield,
        .strikeSlipYieldStressPascals = blendedStrikeSlipYield,
        .normalYieldStressPascals = blendedNormalYield,
        .depthIntegratedYieldForceNewtonsPerMeter = blendedStrikeSlipYield * safeLithosphereThickness,
        .brittleDuctileTransitionDepthMeters = brittleDuctileTransitionDepthMeters * clampedSolidCoherence,
        .surfaceFrictionCoefficient = surfaceFriction,
    };
}

void composeZeroMeanDynamicTopographyMeters(const world::voronoiSphere::VoronoiSphereGrid& surfaceGrid,
                                            std::span<const double> mantleDynamicTopographyMeters,
                                            std::span<const double> thermalSubsidenceMetersPerThicknessMeter,
                                            std::span<const float> thermalLithosphereThicknessMeters,
                                            std::uint32_t coarseToFineSmoothingPasses,
                                            std::vector<double>& dynamicTopographyMetersOut, core::WorkQueue* workQueue,
                                            std::span<const double> keelIsopycnicUpliftMetersPerKeelMeter,
                                            std::span<const float> depletedMantleKeelThicknessMeters) {
    const std::uint32_t cellCount = surfaceGrid.totalCellCount;
    dynamicTopographyMetersOut.assign(cellCount, 0.0);
    const bool hasMantleDynamic = mantleDynamicTopographyMeters.size() == cellCount;
    const bool hasThermalSubsidence = thermalSubsidenceMetersPerThicknessMeter.size() == cellCount &&
                                      thermalLithosphereThicknessMeters.size() == cellCount;
    const bool hasKeelIsopycnicUplift = keelIsopycnicUpliftMetersPerKeelMeter.size() == cellCount &&
                                        depletedMantleKeelThicknessMeters.size() == cellCount;
    if (!hasMantleDynamic && !hasThermalSubsidence) {
        return;
    }
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const double mantleComponent = hasMantleDynamic ? mantleDynamicTopographyMeters[cellIndex] : 0.0;
        const double thermalThicknessMeters =
            hasThermalSubsidence ? std::max(static_cast<double>(thermalLithosphereThicknessMeters[cellIndex]), 0.0)
                                 : 0.0;
        const double rawThermalSubsidence =
            hasThermalSubsidence ? (thermalSubsidenceMetersPerThicknessMeter[cellIndex] * thermalThicknessMeters) : 0.0;
        const double keelThicknessMeters =
            hasKeelIsopycnicUplift ? std::clamp(static_cast<double>(depletedMantleKeelThicknessMeters[cellIndex]), 0.0,
                                                maximumDepletedMantleKeelThicknessMeters)
                                   : 0.0;
        const double keelUpliftMeters =
            hasKeelIsopycnicUplift
                ? (std::max(keelIsopycnicUpliftMetersPerKeelMeter[cellIndex], 0.0) * keelThicknessMeters)
                : 0.0;
        // Jordan (1978) isopycnic compensation offsets lithospheric thermal subsidence up to 100% (neutral buoyancy
        // relative to fertile mantle rather than sinking -2.5 km beneath cooled oceans).
        const double netThermalComponent = std::min(0.0, rawThermalSubsidence + keelUpliftMeters);
        dynamicTopographyMetersOut[cellIndex] = mantleComponent + netThermalComponent;
    }
    smoothAndCenterDynamicTopographyField(surfaceGrid, coarseToFineSmoothingPasses, dynamicTopographyMetersOut,
                                          workQueue);
}

void populateThinShellInputs(const world::voronoiSphere::VoronoiSphereGrid& surfaceGrid,
                             const sphericalMultigrid::MantleToSurfaceGridMapping& mapping,
                             const world::MaterialFields& fields,
                             std::span<const thermodynamics::ThermodynamicState> states,
                             const SpeciesPropertyLookup& lookup, const MantleColumnCouplingInputs& mantleInputs,
                             const CrustalSurfaceState& workingState, const CrustalSurfaceConfiguration& configuration,
                             ThinShellCellInputs& thinShellInputsOut, std::vector<double>& upperMantleTemperaturesOut,
                             std::vector<double>& upperMantleDensitiesOut, std::vector<double>& dynamicTopographyOut,
                             std::vector<double>& thermalLithosphereThicknessesOut,
                             std::vector<double>* thermalNegativeBuoyancyMassOut, core::WorkQueue* workQueue,
                             std::vector<double>* mantleDynamicTopographyMetersOut,
                             std::vector<double>* thermalSubsidenceMetersPerThicknessMeterOut,
                             std::vector<double>* upperMantleHorizontalDivergencesPerSecondOut,
                             std::vector<double>* thermalNegativeBuoyancyPerThicknessMeterOut,
                             std::vector<double>* localThermalKeelSurvivalOut,
                             std::vector<double>* keelIsopycnicUpliftMetersPerKeelMeterOut) {
    const auto& mantleGrid = *fields.grid;
    const std::uint32_t mantleColumnCount = mantleGrid.totalCellCount;
    const std::uint32_t layerCount = fields.radialLayerCount;
    const std::uint32_t upperMantleLayer = layerCount >= 2U ? (layerCount - 2U) : 0U;
    const double totalPlanetMass = world::componentMassKilograms(fields.components);
    constexpr double gravitationalConstant = gravity::newtonianGravitationalConstantCubicMetersPerKilogramSecondSquared;

    std::vector<double> columnSurfaceShellTemperatures(mantleColumnCount, 1200.0);
    std::vector<double> columnSurfaceShellMidDepthsMeters(mantleColumnCount, 50000.0);
    std::vector<double> columnMantleTemperatures(mantleColumnCount, 1500.0);
    std::vector<double> columnMantlePotentialTemperatures(mantleColumnCount, 1500.0);
    std::vector<double> columnMantleShellMidDepthsMeters(mantleColumnCount, 250000.0);
    std::vector<double> columnMantleDensities(mantleColumnCount, lookup.defaultMantleDensityKilogramsPerCubicMeter);
    std::vector<double> columnGravities(mantleColumnCount, 9.8);
    for (std::uint32_t columnIndex = 0U; columnIndex < mantleColumnCount; ++columnIndex) {
        const double radius = std::max(fields.surfaceRadiusMeters[columnIndex], 1.0);
        const std::uint32_t surfaceCell = world::surfaceCellIndex(columnIndex, layerCount);
        const std::uint32_t mantleCell = world::columnCellIndex(columnIndex, upperMantleLayer, layerCount);
        const double surfaceCentroidRadius = world::columnCellCentroidRadiusMeters(
            fields.innerRadiusMeters[surfaceCell], fields.outerRadiusMeters[surfaceCell]);
        const double mantleCentroidRadius = world::columnCellCentroidRadiusMeters(fields.innerRadiusMeters[mantleCell],
                                                                                  fields.outerRadiusMeters[mantleCell]);
        const double surfaceMidDepth = std::max(radius - surfaceCentroidRadius, 1.0);
        columnSurfaceShellTemperatures[columnIndex] = std::max(states[surfaceCell].temperatureKelvin, 300.0);
        columnSurfaceShellMidDepthsMeters[columnIndex] = surfaceMidDepth;
        columnMantleTemperatures[columnIndex] = std::max(states[mantleCell].temperatureKelvin, 300.0);
        columnMantleShellMidDepthsMeters[columnIndex] = std::max(radius - mantleCentroidRadius, surfaceMidDepth + 1.0);
        // Evaluate Airy chemical compensation density consistently with crustal EOS reference densities (300 K
        // zero-pressure reference of the column's dominant mantle basement species; Airy 1855; Christensen & Mooney
        // 1995), while thermal density contrast of the cooling lithosphere is tracked separately via Pratt subsidence
        // below without double-counting mantle thermal expansion against cold crustal reference densities.
        std::uint32_t dominantMantleSpecies = lookup.defaultMantleSpeciesKey;
        double bestMantleVolume = 0.0;
        for (const auto& phase : states[mantleCell].components) {
            const double phaseVolume = phase.solidVolumeCubicMeters + phase.liquidVolumeCubicMeters;
            if (phaseVolume > bestMantleVolume) {
                bestMantleVolume = phaseVolume;
                dominantMantleSpecies = phase.component;
            }
        }
        double compensatingDensity = states[mantleCell].densityKilogramsPerCubicMeter;
        const thermodynamics::MaterialEquationOfState* dominantMantleEquation = nullptr;
        if (dominantMantleSpecies < maximumIndexedSpeciesKey && lookup.equations[dominantMantleSpecies] != nullptr) {
            dominantMantleEquation = lookup.equations[dominantMantleSpecies];
            compensatingDensity =
                std::max(compensatingDensity, dominantMantleEquation->referenceDensityKilogramsPerCubicMeter);
        }
        const double mantleThermalExpansion =
            (dominantMantleEquation != nullptr && dominantMantleEquation->thermalExpansionCoefficientPerKelvin > 0.0)
                ? dominantMantleEquation->thermalExpansionCoefficientPerKelvin
                : 3.0e-5;
        const double mantleSpecificHeat = (dominantMantleEquation != nullptr &&
                                           dominantMantleEquation->specificHeatCapacityJoulesPerKilogramKelvin > 100.0)
                                              ? dominantMantleEquation->specificHeatCapacityJoulesPerKilogramKelvin
                                              : 1200.0;
        const double mantleAdiabatExponent =
            (mantleThermalExpansion * std::max(states[mantleCell].pressurePascals, 0.0)) /
            std::max(compensatingDensity * mantleSpecificHeat, 1.0);
        columnMantlePotentialTemperatures[columnIndex] = std::max(
            columnMantleTemperatures[columnIndex] * std::exp(-std::clamp(mantleAdiabatExponent, 0.0, 2.0)), 300.0);
        columnMantleDensities[columnIndex] = std::max(compensatingDensity, 1.0);
        columnGravities[columnIndex] = gravitationalConstant * totalPlanetMass / (radius * radius);
    }

    const std::uint32_t cellCount = surfaceGrid.totalCellCount;
    thinShellInputsOut.basalDragCoefficientsPascalSecondsPerMeter.resize(cellCount);
    thinShellInputsOut.basalMantleVelocityEastMetersPerSecond.resize(cellCount);
    thinShellInputsOut.basalMantleVelocityNorthMetersPerSecond.resize(cellCount);
    thinShellInputsOut.lithosphereThicknessMeters.resize(cellCount);
    thinShellInputsOut.intactCreepViscosityPascalSeconds.resize(cellCount);
    thinShellInputsOut.intactYieldStressPascals.resize(cellCount);
    thinShellInputsOut.intactThrustYieldStressPascals.resize(cellCount);
    thinShellInputsOut.intactStrikeSlipYieldStressPascals.resize(cellCount);
    thinShellInputsOut.intactNormalYieldStressPascals.resize(cellCount);
    thinShellInputsOut.asthenosphereViscosityPascalSeconds.resize(cellCount);
    thinShellInputsOut.fluidMobilityFactors.resize(cellCount);
    thinShellInputsOut.crustalThicknessMeters.resize(cellCount);
    thinShellInputsOut.crustalDensityKilogramsPerCubicMeter.resize(cellCount);
    thinShellInputsOut.upperMantleDensityKilogramsPerCubicMeter.resize(cellCount);
    thinShellInputsOut.negativeBuoyancyMassPerSquareMeter.assign(cellCount, 0.0);
    thinShellInputsOut.thermalLithospherePotentialNewtonsPerMeter.resize(cellCount);
    thinShellInputsOut.subductedSlabNegativeBuoyancyKilogramsPerSquareMeter.assign(cellCount, 0.0);
    thinShellInputsOut.subductedSlabPullDirectionEast.assign(cellCount, 0.0);
    thinShellInputsOut.subductedSlabPullDirectionNorth.assign(cellCount, 0.0);
    thinShellInputsOut.surfaceElevationMeters.resize(cellCount);
    thinShellInputsOut.surfaceGravityMetersPerSecondSquared.resize(cellCount);
    thinShellInputsOut.midLithosphereTemperatureKelvin.resize(cellCount);
    thinShellInputsOut.internalFrictionCoefficients.resize(cellCount);
    upperMantleTemperaturesOut.resize(cellCount);
    upperMantleDensitiesOut.resize(cellCount);
    dynamicTopographyOut.resize(cellCount);
    thermalLithosphereThicknessesOut.resize(cellCount);
    if (thermalNegativeBuoyancyMassOut != nullptr) {
        thermalNegativeBuoyancyMassOut->resize(cellCount);
    }
    if (thermalNegativeBuoyancyPerThicknessMeterOut != nullptr) {
        thermalNegativeBuoyancyPerThicknessMeterOut->resize(cellCount);
    }
    if (localThermalKeelSurvivalOut != nullptr) {
        localThermalKeelSurvivalOut->resize(cellCount);
    }
    const bool hasDynamicPressure = mantleInputs.upperMantleDynamicPressurePascals.size() == mantleColumnCount;
    const bool hasUpperMantleDivergence =
        mantleInputs.upperMantleHorizontalDivergencesPerSecond.size() == mantleColumnCount;
    if (mantleDynamicTopographyMetersOut != nullptr) {
        if (hasDynamicPressure) {
            mantleDynamicTopographyMetersOut->assign(cellCount, 0.0);
        } else {
            mantleDynamicTopographyMetersOut->clear();
        }
    }
    if (thermalSubsidenceMetersPerThicknessMeterOut != nullptr) {
        if (hasDynamicPressure) {
            thermalSubsidenceMetersPerThicknessMeterOut->assign(cellCount, 0.0);
        } else {
            thermalSubsidenceMetersPerThicknessMeterOut->clear();
        }
    }
    if (keelIsopycnicUpliftMetersPerKeelMeterOut != nullptr) {
        if (hasDynamicPressure) {
            keelIsopycnicUpliftMetersPerKeelMeterOut->assign(cellCount, 0.0);
        } else {
            keelIsopycnicUpliftMetersPerKeelMeterOut->clear();
        }
    }
    if (upperMantleHorizontalDivergencesPerSecondOut != nullptr) {
        if (hasUpperMantleDivergence) {
            upperMantleHorizontalDivergencesPerSecondOut->assign(cellCount, 0.0);
        } else {
            upperMantleHorizontalDivergencesPerSecondOut->clear();
        }
    }

    const double maximumLithosphereViscosityRatio =
        std::max(configuration.maximumLithosphereToAsthenosphereViscosityRatio, 1.0);
    const double lithosphericPorePressureRatio = std::clamp(configuration.lithosphericPorePressureRatio, 0.0, 0.99);
    const bool enableSubductionAndContinents =
        configuration.enableSubductionAndContinents &&
        planetInitialization::isSubductionAndContinentsEnabled(configuration.physicsStage);
    const bool hasAdvectedThermalLithosphere = workingState.thermalLithosphereThicknessMeters.size() == cellCount;
    const bool hasDepletedMantleKeel =
        enableSubductionAndContinents && workingState.depletedMantleKeelThicknessMeters.size() == cellCount;
    const bool hasSubductedSlabPullState =
        enableSubductionAndContinents &&
        workingState.subductedSlabNegativeBuoyancyKilogramsPerSquareMeter.size() == cellCount &&
        workingState.subductedSlabPullDirectionEast.size() == cellCount &&
        workingState.subductedSlabPullDirectionNorth.size() == cellCount;
    const auto& lowerCells = workingState.layerMultiSpeciesInventories[lowerCrustLayerIndex].cellIndices;
    const auto& upperCells = workingState.layerMultiSpeciesInventories[upperCrustLayerIndex].cellIndices;
    const auto& capCells = workingState.layerMultiSpeciesInventories[surfaceCapLayerIndex].cellIndices;

    const auto populateRange = [&](std::uint32_t beginCell, std::uint32_t endCell) noexcept {
        std::size_t lowerCursor = findStratigraphyInventoryCursorStart(lowerCells, beginCell);
        std::size_t upperCursor = findStratigraphyInventoryCursorStart(upperCells, beginCell);
        std::size_t capCursor = findStratigraphyInventoryCursorStart(capCells, beginCell);
        std::array<SpeciesThicknessContribution, maximumIndexedSpeciesKey> speciesEntries{};

        for (std::uint32_t cellIndex = beginCell; cellIndex < endCell; ++cellIndex) {
            const auto& stencilColumns = mapping.barycentricMantleColumns[cellIndex];
            const auto& stencilWeights = mapping.barycentricMantleWeights[cellIndex];
            core::Vector3Double basalVelocity3D{};
            double asthenosphereViscosity = 0.0;
            double basalShearThickness = 0.0;
            double conductiveThickness = 0.0;
            double intactCreep = 0.0;
            double fluidMobility = 0.0;
            double skinTemperature = 0.0;
            double surfaceShellTemperature = 0.0;
            double surfaceShellMidDepthMeters = 0.0;
            double mantleTemperature = 0.0;
            double mantlePotentialTemperature = 0.0;
            double mantleShellMidDepthMeters = 0.0;
            double mantleDensity = 0.0;
            double gravity = 0.0;
            double dynamicPressure = 0.0;
            double upperMantleDivergence = 0.0;

            for (std::size_t corner = 0U; corner < 3U; ++corner) {
                const std::uint32_t column = stencilColumns[corner];
                const double weight = stencilWeights[corner];
                basalVelocity3D = core::addVectors(
                    basalVelocity3D, core::scaleVector(mantleInputs.basalVelocitiesMetersPerSecond[column], weight));
                asthenosphereViscosity += weight * mantleInputs.upperMantleViscositiesPascalSeconds[column];
                basalShearThickness += weight * mantleInputs.basalShearThicknessesMeters[column];
                conductiveThickness += weight * mantleInputs.conductiveCrustThicknessesMeters[column];
                intactCreep += weight * mantleInputs.lithosphereCreepViscositiesPascalSeconds[column];
                fluidMobility += weight * mantleInputs.surfaceFluidMobilityFactors[column];
                skinTemperature += weight * mantleInputs.columnRadiatingSurfaceTemperaturesKelvin[column];
                surfaceShellTemperature += weight * columnSurfaceShellTemperatures[column];
                surfaceShellMidDepthMeters += weight * columnSurfaceShellMidDepthsMeters[column];
                mantleTemperature += weight * columnMantleTemperatures[column];
                mantlePotentialTemperature += weight * columnMantlePotentialTemperatures[column];
                mantleShellMidDepthMeters += weight * columnMantleShellMidDepthsMeters[column];
                mantleDensity += weight * columnMantleDensities[column];
                gravity += weight * columnGravities[column];
                if (hasDynamicPressure) {
                    dynamicPressure += weight * mantleInputs.upperMantleDynamicPressurePascals[column];
                }
                if (hasUpperMantleDivergence) {
                    upperMantleDivergence += weight * mantleInputs.upperMantleHorizontalDivergencesPerSecond[column];
                }
            }
            if (hasUpperMantleDivergence && upperMantleHorizontalDivergencesPerSecondOut != nullptr) {
                (*upperMantleHorizontalDivergencesPerSecondOut)[cellIndex] = upperMantleDivergence;
            }

            const auto& normal = surfaceGrid.cellDirections[cellIndex];
            const core::Vector3Double tangentBasalVelocity = core::projectOntoTangentPlane(basalVelocity3D, normal);
            thinShellInputsOut.basalMantleVelocityEastMetersPerSecond[cellIndex] =
                core::computeDotProduct(tangentBasalVelocity, surfaceGrid.cellEastTangents[cellIndex]);
            thinShellInputsOut.basalMantleVelocityNorthMetersPerSecond[cellIndex] =
                core::computeDotProduct(tangentBasalVelocity, surfaceGrid.cellNorthTangents[cellIndex]);

            const double safeAsthenosphereViscosity = std::max(asthenosphereViscosity, 1.0);
            const double interpolatedIntactCreep = std::max(intactCreep, safeAsthenosphereViscosity);
            const double safeShearThickness = std::max(basalShearThickness, 1000.0);
            thinShellInputsOut.asthenosphereViscosityPascalSeconds[cellIndex] = safeAsthenosphereViscosity;
            thinShellInputsOut.basalDragCoefficientsPascalSecondsPerMeter[cellIndex] =
                safeAsthenosphereViscosity / safeShearThickness;

            const double safeGravity = std::max(gravity, 0.1);
            const double safeMantleDensity = std::max(mantleDensity, 1.0);
            const double rawFluidMobility = std::clamp(fluidMobility, 0.0, 1.0);

            // Single-pass monotone CSR cursor sweep computes crustal mass and buoyant differentiated thickness.
            // Dense eclogite/restite belongs strictly to vertical Rayleigh-Taylor delamination in
            // ApplyStratigraphicPetrology rather than horizontal anti-diffusive suction.
            const std::array<std::uint32_t, 3> layerSlots{
                advanceStratigraphyInventoryCursor(lowerCells, lowerCursor, cellIndex),
                advanceStratigraphyInventoryCursor(upperCells, upperCursor, cellIndex),
                advanceStratigraphyInventoryCursor(capCells, capCursor, cellIndex),
            };
            double crustalThickness = 0.0;
            double crustalMass = 0.0;
            double buoyantDifferentiatedThickness = 0.0;
            std::uint8_t dominantCrustalSpeciesKey = 0U;
            double dominantCrustalSpeciesThickness = 0.0;
            for (std::uint32_t layerOffset = 0U; layerOffset < 3U; ++layerOffset) {
                const std::uint32_t layerIndex = lowerCrustLayerIndex + layerOffset;
                const double layerThickness =
                    std::max(static_cast<double>(workingState.layerThicknessMeters[layerIndex][cellIndex]), 0.0);
                if (!(layerThickness > 0.0)) {
                    continue;
                }
                const std::uint32_t layerSlot = layerSlots[layerOffset];
                const double layerDensity = computeLayerDensityKilogramsPerCubicMeterWithSlot(
                    workingState, lookup, layerIndex, cellIndex, layerSlot, true);
                crustalThickness += layerThickness;
                crustalMass += layerThickness * layerDensity;
                const std::uint32_t entryCount =
                    readLayerSpeciesThicknesses(workingState, layerIndex, cellIndex, speciesEntries, layerSlot, true);
                for (std::uint32_t slot = 0U; slot < entryCount; ++slot) {
                    if (speciesEntries[slot].thicknessMeters > dominantCrustalSpeciesThickness &&
                        speciesEntries[slot].speciesKey < maximumIndexedSpeciesKey &&
                        lookup.equations[speciesEntries[slot].speciesKey] != nullptr) {
                        dominantCrustalSpeciesThickness = speciesEntries[slot].thicknessMeters;
                        dominantCrustalSpeciesKey = speciesEntries[slot].speciesKey;
                    }
                    if (isSpeciesBuoyantEndmember(lookup, speciesEntries[slot].speciesKey, safeMantleDensity)) {
                        buoyantDifferentiatedThickness += speciesEntries[slot].thicknessMeters;
                    }
                }
            }

            const auto* basementEquation = (lookup.defaultMantleSpeciesKey < maximumIndexedSpeciesKey)
                                               ? lookup.equations[lookup.defaultMantleSpeciesKey]
                                               : nullptr;
            // Solid lithosphere base sits at the lithosphere-asthenosphere rheological lockup isotherm (bounded above
            // by the basement rock's lockup temperature; Turcotte & Schubert 2014 Ch. 4; Solomatov 2000), preventing
            // super-liquidus early asthenosphere temperatures from unphysically annealing solid-lid plate boundaries.
            double solidLithosphereBaseTemperature = mantleTemperature;
            if (basementEquation != nullptr) {
                const double solidusKelvin = basementEquation->solidus.referenceTemperatureKelvin;
                const double liquidusKelvin =
                    basementEquation->liquidus.has_value()
                        ? basementEquation->liquidus->referenceTemperatureKelvin
                        : (solidusKelvin + std::max(basementEquation->meltingBandKelvin, 50.0));
                const double lockupKelvin =
                    solidusKelvin + std::clamp(basementEquation->meltPercolationThreshold, 0.0, 1.0) *
                                        std::max(0.0, liquidusKelvin - solidusKelvin);
                if (lockupKelvin > skinTemperature) {
                    solidLithosphereBaseTemperature = std::min(mantleTemperature, lockupKelvin);
                }
            }

            // A cold, thick, solid differentiated crustal lid (T_skin << lockup, H_crust >= 20 km) cannot be liquefied
            // into a zero-viscosity magma ocean by deep sub-lithospheric partial melting inside the coarse L_mantle
            // top shell (Jordan 1978; Lenardic et al. 2003); thin oceanic ridges (< 6 km) and genuine hot magma oceans
            // (T_skin near lockup) remain fully mobile.
            const double authoritativeSkinTemperature =
                cellIndex < workingState.surfaceSkinTemperatureKelvin.size()
                    ? std::max(static_cast<double>(workingState.surfaceSkinTemperatureKelvin[cellIndex]), 100.0)
                    : skinTemperature;
            const double crustalThermalSolidity =
                computeCrustalThermalSolidityFactor(solidLithosphereBaseTemperature, authoritativeSkinTemperature);
            const double crustalLidThicknessFactor = std::clamp((crustalThickness - 6000.0) / 14000.0, 0.0, 1.0);
            const double clampedFluidMobility =
                rawFluidMobility * (1.0 - crustalThermalSolidity * crustalLidThicknessFactor);
            const double solidLithosphereCoherence = 1.0 - clampedFluidMobility;

            // Authoritative advected 2D oceanic thermal boundary-layer lithosphere thickness (Parsons & Sclater 1977;
            // Stein & Stein 1992) removes the 47.5 km 3D outer-shell cap while keeping mid-ocean spreading ridges hot
            // and thin (~4 km) and old oceanic basins cold and thick (~60-95 km).
            const double oceanicThermalThicknessMeters =
                solidLithosphereCoherence *
                (hasAdvectedThermalLithosphere
                     ? std::max(static_cast<double>(workingState.thermalLithosphereThicknessMeters[cellIndex]), 0.0)
                     : std::max(conductiveThickness, 0.0));
            const double effectiveMechanicalLithosphereBaseMeters =
                hasAdvectedThermalLithosphere ? oceanicThermalThicknessMeters : std::max(conductiveThickness, 0.0);

            // Strictly local same-depth Jordan (1978) / Pollack (1986) / Lenardic et al. (2003) / Rolf et al. (2012) /
            // Capitanio et al. (2020) / Pearson et al. (2021) depleted harzburgite cratonic keel: compare T(z_keel)
            // evaluated at the exact same depth z_keel = 100 km against the basement solidus/liquidus at P(z_keel),
            // driven strictly by conserved depletedMantleKeelThicknessMeters (zero conjuring from crust thickness alone
            // and zero double damage weakening; plastic damage softening applies strictly once in
            // EvaluateThinShellRheology).
            double localThermalKeelSurvival = 1.0;
            if (basementEquation != nullptr) {
                const double keelDepthTemperatureKelvin = evaluateColumnTemperatureAtDepthMeters(
                    keelThermalReferenceDepthMeters, authoritativeSkinTemperature, surfaceShellMidDepthMeters,
                    surfaceShellTemperature, mantleShellMidDepthMeters, mantleTemperature,
                    effectiveMechanicalLithosphereBaseMeters, basementEquation, safeMantleDensity, safeGravity);
                const double keelReferencePressurePascals =
                    safeMantleDensity * safeGravity * keelThermalReferenceDepthMeters;
                const double keelSolidusKelvin =
                    thermodynamics::solidusTemperatureKelvin(*basementEquation, keelReferencePressurePascals);
                const double keelLiquidusKelvin =
                    thermodynamics::liquidusTemperatureKelvin(*basementEquation, keelReferencePressurePascals);
                const double meltingSpanKelvin = std::max(keelLiquidusKelvin - keelSolidusKelvin, 100.0);
                const double rawThermalErosion =
                    std::clamp((keelDepthTemperatureKelvin - keelSolidusKelvin) / meltingSpanKelvin, 0.0, 1.0);
                const double smoothThermalErosion =
                    rawThermalErosion * rawThermalErosion * (3.0 - 2.0 * rawThermalErosion);
                localThermalKeelSurvival = 1.0 - smoothThermalErosion;
            }
            if (localThermalKeelSurvivalOut != nullptr) {
                (*localThermalKeelSurvivalOut)[cellIndex] = localThermalKeelSurvival;
            }

            const double rawDepletedKeelThicknessMeters =
                hasDepletedMantleKeel
                    ? std::clamp(static_cast<double>(workingState.depletedMantleKeelThicknessMeters[cellIndex]), 0.0,
                                 maximumDepletedMantleKeelThicknessMeters)
                    : 0.0;
            const double effectiveKeelThicknessMeters =
                rawDepletedKeelThicknessMeters * solidLithosphereCoherence * localThermalKeelSurvival;
            const double rawKeelProgress =
                std::clamp(effectiveKeelThicknessMeters / matureDepletedKeelThicknessMeters, 0.0, 1.0);
            const double cratonicKeelFactor = rawKeelProgress * rawKeelProgress * (3.0 - 2.0 * rawKeelProgress);
            const double cratonCreepMultiplier =
                cratonicKeelFactor > 0.0 ? std::exp(cratonicCreepViscosityLogarithmBoost * cratonicKeelFactor) : 1.0;
            const double crustalMeanDensity =
                crustalThickness > 0.0 ? (crustalMass / crustalThickness) : safeMantleDensity;
            const double mechanicalLithosphereThicknessMeters =
                std::max({effectiveMechanicalLithosphereBaseMeters + effectiveKeelThicknessMeters, crustalThickness,
                          minimumThinShellThicknessMeters});

            thinShellInputsOut.crustalThicknessMeters[cellIndex] = crustalThickness;
            thinShellInputsOut.crustalDensityKilogramsPerCubicMeter[cellIndex] = crustalMeanDensity;
            thinShellInputsOut.upperMantleDensityKilogramsPerCubicMeter[cellIndex] = safeMantleDensity;
            thinShellInputsOut.lithosphereThicknessMeters[cellIndex] = mechanicalLithosphereThicknessMeters;
            // Cold solid buoyant continental crust carries a conductive continental root up to ~56 km over cool
            // mantle (Jordan 1978; Chapman 1986; Rudnick & Gao 2003), thinning smoothly down to ~32 km where local
            // keel-depth heating approaches the liquidus; composed via the shared symmetric helper also used after
            // stratigraphic advection in AdvectCrustalStratigraphy.
            const double mechanicalNonThermalFloorMeters = computeMechanicalLithosphereNonThermalFloorMeters(
                crustalThickness, buoyantDifferentiatedThickness, cratonicKeelFactor, crustalThermalSolidity,
                localThermalKeelSurvival);
            thermalLithosphereThicknessesOut[cellIndex] = composeEffectiveMechanicalLithosphereThicknessMeters(
                effectiveMechanicalLithosphereBaseMeters, effectiveKeelThicknessMeters,
                mechanicalNonThermalFloorMeters);
            if (hasSubductedSlabPullState) {
                thinShellInputsOut.subductedSlabNegativeBuoyancyKilogramsPerSquareMeter[cellIndex] = std::max(
                    static_cast<double>(workingState.subductedSlabNegativeBuoyancyKilogramsPerSquareMeter[cellIndex]),
                    0.0);
                thinShellInputsOut.subductedSlabPullDirectionEast[cellIndex] =
                    static_cast<double>(workingState.subductedSlabPullDirectionEast[cellIndex]);
                thinShellInputsOut.subductedSlabPullDirectionNorth[cellIndex] =
                    static_cast<double>(workingState.subductedSlabPullDirectionNorth[cellIndex]);
            }
            // Integrate brittle-ductile yield envelope strictly over the actual 2D mechanical lithosphere [0, H_lith]
            // with explicit pore-pressure ratio lambda (eliminating both 3D K-1 shell-thickness dependence and the
            // compound H_keel + 2.5x craton yield double-boost).
            const auto* dominantCrustEquation =
                (dominantCrustalSpeciesKey > 0U && dominantCrustalSpeciesKey < maximumIndexedSpeciesKey)
                    ? lookup.equations[dominantCrustalSpeciesKey]
                    : basementEquation;
            const MechanicalLithosphereYieldProfile yieldProfile = evaluateMechanicalLithosphereYieldProfile(
                mechanicalLithosphereThicknessMeters, crustalThickness, crustalMeanDensity, safeMantleDensity,
                safeGravity, authoritativeSkinTemperature, solidLithosphereBaseTemperature,
                lithosphericPorePressureRatio, dominantCrustEquation, basementEquation, solidLithosphereCoherence,
                effectiveKeelThicknessMeters);
            thinShellInputsOut.intactYieldStressPascals[cellIndex] = yieldProfile.depthAveragedYieldStressPascals;
            thinShellInputsOut.intactThrustYieldStressPascals[cellIndex] = yieldProfile.thrustYieldStressPascals;
            thinShellInputsOut.intactStrikeSlipYieldStressPascals[cellIndex] =
                yieldProfile.strikeSlipYieldStressPascals;
            thinShellInputsOut.intactNormalYieldStressPascals[cellIndex] = yieldProfile.normalYieldStressPascals;
            thinShellInputsOut.internalFrictionCoefficients[cellIndex] = yieldProfile.surfaceFrictionCoefficient;
            const double maximumBoundedCreepViscosity = maximumLithosphereViscosityRatio * safeAsthenosphereViscosity;
            thinShellInputsOut.intactCreepViscosityPascalSeconds[cellIndex] =
                std::clamp(interpolatedIntactCreep * cratonCreepMultiplier, safeAsthenosphereViscosity,
                           maximumBoundedCreepViscosity);
            thinShellInputsOut.fluidMobilityFactors[cellIndex] = clampedFluidMobility;
            // Drive thin-shell crustal gravitational potential energy strictly from positive buoyant Airy crustal
            // height (matching BuildThinShellPlateOperator's curl-free nodal GPE potential and Kaus et al. 2010 FSSA)
            // without unadvected static impact crater relief or negative eclogite horizontal suction.
            thinShellInputsOut.surfaceElevationMeters[cellIndex] =
                std::max(0.0, crustalThickness - (crustalMass / safeMantleDensity));
            thinShellInputsOut.surfaceGravityMetersPerSecondSquared[cellIndex] = safeGravity;
            thinShellInputsOut.midLithosphereTemperatureKelvin[cellIndex] =
                0.5 * (authoritativeSkinTemperature + solidLithosphereBaseTemperature);
            upperMantleTemperaturesOut[cellIndex] = mantlePotentialTemperature;
            upperMantleDensitiesOut[cellIndex] = safeMantleDensity;
            // Physical mantle dynamic topography Delta_h_dyn = sigma_rr / (rho_mantle * g) from viscosity-stratified
            // Hager et al. (1985) upper-mantle radial normal stress, plus Parsons & Sclater (1977) / Turcotte &
            // Schubert (2014) conductive thermal lithospheric Pratt subsidence offset by Jordan (1978) / Schutt &
            // Lesher (2006) / Pearson et al. (2021) depleted harzburgite chemical buoyancy (up to 100% isopycnic
            // compensation; exact global zero-mean enforced below).
            const double mantleThermalExpansion =
                (basementEquation != nullptr && basementEquation->thermalExpansionCoefficientPerKelvin > 0.0)
                    ? basementEquation->thermalExpansionCoefficientPerKelvin
                    : 3.0e-5;
            const double linearThermalDeficitKelvin =
                0.5 * std::max(0.0, solidLithosphereBaseTemperature - authoritativeSkinTemperature);
            const double rawThermalNegativeBuoyancyMass =
                safeMantleDensity * mantleThermalExpansion * linearThermalDeficitKelvin * oceanicThermalThicknessMeters;
            const double keelChemicalBuoyancyMass =
                depletedHarzburgiteDensityDeficitKilogramsPerCubicMeter * effectiveKeelThicknessMeters;
            const double thermalLithosphereNegativeBuoyancyMass =
                std::max(0.0, rawThermalNegativeBuoyancyMass - keelChemicalBuoyancyMass);
            const double thermalSubsidenceMeters = -thermalLithosphereNegativeBuoyancyMass / safeMantleDensity;
            thinShellInputsOut.thermalLithospherePotentialNewtonsPerMeter[cellIndex] =
                (1.0 / 3.0) * safeGravity * oceanicThermalThicknessMeters * thermalLithosphereNegativeBuoyancyMass;
            if (thermalNegativeBuoyancyMassOut != nullptr) {
                (*thermalNegativeBuoyancyMassOut)[cellIndex] = thermalLithosphereNegativeBuoyancyMass;
            }
            if (thermalNegativeBuoyancyPerThicknessMeterOut != nullptr) {
                (*thermalNegativeBuoyancyPerThicknessMeterOut)[cellIndex] =
                    safeMantleDensity * mantleThermalExpansion * linearThermalDeficitKelvin * solidLithosphereCoherence;
            }
            // Hager (1984) / Hager et al. (1985) / Hoggard et al. (2016) surface dynamic topography admittance (~0.18,
            // matching observed Earth long-wavelength mantle dynamic topography amplitude ~+/-0.5-1.0 km so crustal
            // Airy isostasy and active-margin cordilleras dominate topography rather than smooth mantle plume swells).
            constexpr double hagerDynamicTopographyAdmittance = 0.18;
            const double dynamicMantleMeters =
                (hagerDynamicTopographyAdmittance * dynamicPressure) / (safeMantleDensity * safeGravity);
            const double coherentMantleDynamicMeters = solidLithosphereCoherence * dynamicMantleMeters;
            if (hasDynamicPressure) {
                if (mantleDynamicTopographyMetersOut != nullptr) {
                    (*mantleDynamicTopographyMetersOut)[cellIndex] = coherentMantleDynamicMeters;
                }
                if (thermalSubsidenceMetersPerThicknessMeterOut != nullptr) {
                    (*thermalSubsidenceMetersPerThicknessMeterOut)[cellIndex] =
                        -mantleThermalExpansion * linearThermalDeficitKelvin * solidLithosphereCoherence;
                }
                if (keelIsopycnicUpliftMetersPerKeelMeterOut != nullptr) {
                    (*keelIsopycnicUpliftMetersPerKeelMeterOut)[cellIndex] =
                        (depletedHarzburgiteDensityDeficitKilogramsPerCubicMeter / safeMantleDensity) *
                        solidLithosphereCoherence * localThermalKeelSurvival;
                }
            }
            dynamicTopographyOut[cellIndex] =
                hasDynamicPressure ? (coherentMantleDynamicMeters + thermalSubsidenceMeters) : 0.0;
        }
    };

    constexpr std::uint32_t populateChunkSize = 2048U;
    if (workQueue != nullptr && cellCount >= 2U * populateChunkSize) {
        const std::size_t chunkCount =
            (static_cast<std::size_t>(cellCount) + populateChunkSize - 1U) / populateChunkSize;
        workQueue->runBatch(chunkCount, [&](std::size_t chunkIndex) noexcept {
            const std::uint32_t begin = static_cast<std::uint32_t>(chunkIndex * populateChunkSize);
            const std::uint32_t end =
                static_cast<std::uint32_t>(std::min<std::size_t>(begin + populateChunkSize, cellCount));
            populateRange(begin, end);
        });
    } else {
        populateRange(0U, cellCount);
    }

    // Conservative C1 smoothing across the L_mantle -> L_surface refinement stride (4 fine cells per coarse edge on
    // L=5 -> L=7): 6 conservative passes at alpha = 0.75 (sigma ~ 1.22 fine cells ~ 60 km) remove piecewise-linear
    // C0 Delaunay triangle-edge creases from upperMantleDensities, thermal ridge-push potential, and dynamic
    // topography while preserving full trench/ridge relief and conserving exact integrals (< 1e-15).
    const std::uint32_t coarseToFineSmoothingPasses =
        surfaceGrid.subdivisionLevel > mantleGrid.subdivisionLevel ? 6U : 0U;
    if (coarseToFineSmoothingPasses > 0U) {
        smoothVoronoiScalarFieldConservatively(surfaceGrid, upperMantleDensitiesOut, coarseToFineSmoothingPasses, 0.75,
                                               workQueue);
        const std::uint32_t thermalPotentialSmoothingPasses =
            hasAdvectedThermalLithosphere ? 2U : (coarseToFineSmoothingPasses + 4U);
        const double thermalPotentialSmoothingStrength = hasAdvectedThermalLithosphere ? 0.50 : 0.75;
        smoothVoronoiScalarFieldConservatively(
            surfaceGrid, thinShellInputsOut.thermalLithospherePotentialNewtonsPerMeter, thermalPotentialSmoothingPasses,
            thermalPotentialSmoothingStrength, workQueue);
        thinShellInputsOut.upperMantleDensityKilogramsPerCubicMeter = upperMantleDensitiesOut;
    }

    if (hasDynamicPressure) {
        smoothAndCenterDynamicTopographyField(surfaceGrid, coarseToFineSmoothingPasses, dynamicTopographyOut,
                                              workQueue);
    }
}

} // namespace derivean::simulation::crustalSurface
