// Cohesive mantle-to-surface thin-shell coupling kernel (~285 lines): barycentrically interpolates L_mantle fields
// onto L_surface, evaluates lockup-bounded mid-lithosphere geotherms, sub-crustal Parsons & Sclater thermal Pratt
// subsidence, thermal lithospheric negative buoyancy, and Hager dynamic topography with exact zero-mean enforcement.
#include "crustal-surface/fn/PopulateThinShellInputs.hpp"

#include "gravity/constant/NewtonianGravitationalConstant.hpp"
#include "matter/fn/ColumnGeometry.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>

namespace derivean::simulation::crustalSurface {
namespace {

constexpr double minimumThinShellThicknessMeters = 1000.0;

} // namespace

void populateThinShellInputs(const world::voronoiSphere::VoronoiSphereGrid& surfaceGrid,
                             const sphericalMultigrid::MantleToSurfaceGridMapping& mapping,
                             const world::MaterialFields& fields,
                             std::span<const thermodynamics::ThermodynamicState> states,
                             const SpeciesPropertyLookup& lookup, const MantleColumnCouplingInputs& mantleInputs,
                             const CrustalSurfaceState& workingState, ThinShellCellInputs& thinShellInputsOut,
                             std::vector<double>& upperMantleTemperaturesOut,
                             std::vector<double>& upperMantleDensitiesOut, std::vector<double>& dynamicTopographyOut,
                             std::vector<double>& thermalLithosphereThicknessesOut, core::WorkQueue* workQueue) {
    const auto& mantleGrid = *fields.grid;
    const std::uint32_t mantleColumnCount = mantleGrid.totalCellCount;
    const std::uint32_t layerCount = fields.radialLayerCount;
    const std::uint32_t surfaceLayer = layerCount > 0U ? (layerCount - 1U) : 0U;
    const std::uint32_t upperMantleLayer = layerCount >= 2U ? (layerCount - 2U) : 0U;
    const double totalPlanetMass = world::componentMassKilograms(fields.components);
    constexpr double gravitationalConstant = gravity::newtonianGravitationalConstantCubicMetersPerKilogramSecondSquared;

    std::vector<double> columnSurfaceTemperatures(mantleColumnCount, 1500.0);
    std::vector<double> columnMantleTemperatures(mantleColumnCount, 1500.0);
    std::vector<double> columnMantleDensities(mantleColumnCount, lookup.defaultMantleDensityKilogramsPerCubicMeter);
    std::vector<double> columnGravities(mantleColumnCount, 9.8);
    for (std::uint32_t columnIndex = 0U; columnIndex < mantleColumnCount; ++columnIndex) {
        const double radius = std::max(fields.surfaceRadiusMeters[columnIndex], 1.0);
        const std::uint32_t surfaceCell = world::columnCellIndex(columnIndex, surfaceLayer, layerCount);
        const std::uint32_t mantleCell = world::columnCellIndex(columnIndex, upperMantleLayer, layerCount);
        columnSurfaceTemperatures[columnIndex] = std::max(states[surfaceCell].temperatureKelvin, 200.0);
        columnMantleTemperatures[columnIndex] = std::max(states[mantleCell].temperatureKelvin, 300.0);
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
        if (dominantMantleSpecies < maximumIndexedSpeciesKey && lookup.equations[dominantMantleSpecies] != nullptr) {
            compensatingDensity = std::max(
                compensatingDensity, lookup.equations[dominantMantleSpecies]->referenceDensityKilogramsPerCubicMeter);
        }
        columnMantleDensities[columnIndex] = std::max(compensatingDensity, 1.0);
        columnGravities[columnIndex] = gravitationalConstant * totalPlanetMass / (radius * radius);
    }

    const std::uint32_t cellCount = surfaceGrid.totalCellCount;
    thinShellInputsOut.basalDragCoefficientsPascalSecondsPerMeter.assign(cellCount, 1.0);
    thinShellInputsOut.basalMantleVelocityEastMetersPerSecond.assign(cellCount, 0.0);
    thinShellInputsOut.basalMantleVelocityNorthMetersPerSecond.assign(cellCount, 0.0);
    thinShellInputsOut.lithosphereThicknessMeters.assign(cellCount, minimumThinShellThicknessMeters);
    thinShellInputsOut.intactCreepViscosityPascalSeconds.assign(cellCount, 1.0e21);
    thinShellInputsOut.intactYieldStressPascals.assign(cellCount, 1.0e7);
    thinShellInputsOut.asthenosphereViscosityPascalSeconds.assign(cellCount, 1.0e19);
    thinShellInputsOut.fluidMobilityFactors.assign(cellCount, 0.0);
    thinShellInputsOut.crustalThicknessMeters.assign(cellCount, 0.0);
    thinShellInputsOut.crustalDensityKilogramsPerCubicMeter.assign(cellCount,
                                                                   lookup.defaultMantleDensityKilogramsPerCubicMeter);
    thinShellInputsOut.upperMantleDensityKilogramsPerCubicMeter.assign(
        cellCount, lookup.defaultMantleDensityKilogramsPerCubicMeter);
    thinShellInputsOut.negativeBuoyancyMassPerSquareMeter.assign(cellCount, 0.0);
    thinShellInputsOut.surfaceElevationMeters.assign(cellCount, 0.0);
    thinShellInputsOut.surfaceGravityMetersPerSecondSquared.assign(cellCount, 9.8);
    thinShellInputsOut.midLithosphereTemperatureKelvin.assign(cellCount, 900.0);
    upperMantleTemperaturesOut.assign(cellCount, 1500.0);
    upperMantleDensitiesOut.assign(cellCount, lookup.defaultMantleDensityKilogramsPerCubicMeter);
    dynamicTopographyOut.assign(cellCount, 0.0);
    thermalLithosphereThicknessesOut.assign(cellCount, minimumThinShellThicknessMeters);

    const bool hasDynamicPressure = mantleInputs.upperMantleDynamicPressurePascals.size() == mantleColumnCount;

    const auto populateRange = [&](std::uint32_t beginCell, std::uint32_t endCell) noexcept {
        for (std::uint32_t cellIndex = beginCell; cellIndex < endCell; ++cellIndex) {
            const auto& stencilColumns = mapping.barycentricMantleColumns[cellIndex];
            const auto& stencilWeights = mapping.barycentricMantleWeights[cellIndex];
            core::Vector3Double basalVelocity3D{};
            double asthenosphereViscosity = 0.0;
            double basalShearThickness = 0.0;
            double conductiveThickness = 0.0;
            double intactYield = 0.0;
            double intactCreep = 0.0;
            double fluidMobility = 0.0;
            double skinTemperature = 0.0;
            double surfaceLayerTemperature = 0.0;
            double mantleTemperature = 0.0;
            double mantleDensity = 0.0;
            double gravity = 0.0;
            double dynamicPressure = 0.0;

            for (std::size_t corner = 0U; corner < 3U; ++corner) {
                const std::uint32_t column = stencilColumns[corner];
                const double weight = stencilWeights[corner];
                basalVelocity3D = core::addVectors(
                    basalVelocity3D, core::scaleVector(mantleInputs.basalVelocitiesMetersPerSecond[column], weight));
                asthenosphereViscosity += weight * mantleInputs.upperMantleViscositiesPascalSeconds[column];
                basalShearThickness += weight * mantleInputs.basalShearThicknessesMeters[column];
                conductiveThickness += weight * mantleInputs.conductiveCrustThicknessesMeters[column];
                intactYield += weight * mantleInputs.intactYieldStressPascals[column];
                intactCreep += weight * mantleInputs.lithosphereCreepViscositiesPascalSeconds[column];
                fluidMobility += weight * mantleInputs.surfaceFluidMobilityFactors[column];
                skinTemperature += weight * mantleInputs.columnRadiatingSurfaceTemperaturesKelvin[column];
                surfaceLayerTemperature += weight * columnSurfaceTemperatures[column];
                mantleTemperature += weight * columnMantleTemperatures[column];
                mantleDensity += weight * columnMantleDensities[column];
                gravity += weight * columnGravities[column];
                if (hasDynamicPressure) {
                    dynamicPressure += weight * mantleInputs.upperMantleDynamicPressurePascals[column];
                }
            }

            const auto& normal = surfaceGrid.cellDirections[cellIndex];
            const core::Vector3Double tangentBasalVelocity = core::projectOntoTangentPlane(basalVelocity3D, normal);
            thinShellInputsOut.basalMantleVelocityEastMetersPerSecond[cellIndex] =
                core::computeDotProduct(tangentBasalVelocity, surfaceGrid.cellEastTangents[cellIndex]);
            thinShellInputsOut.basalMantleVelocityNorthMetersPerSecond[cellIndex] =
                core::computeDotProduct(tangentBasalVelocity, surfaceGrid.cellNorthTangents[cellIndex]);

            const double safeAsthenosphereViscosity = std::max(asthenosphereViscosity, 1.0);
            const double safeShearThickness = std::max(basalShearThickness, 1000.0);
            thinShellInputsOut.asthenosphereViscosityPascalSeconds[cellIndex] = safeAsthenosphereViscosity;
            thinShellInputsOut.basalDragCoefficientsPascalSecondsPerMeter[cellIndex] =
                safeAsthenosphereViscosity / safeShearThickness;

            double crustalThickness = 0.0;
            double crustalMass = 0.0;
            for (std::uint32_t layerIndex = lowerCrustLayerIndex; layerIndex < crustalStratigraphyLayerCount;
                 ++layerIndex) {
                const double layerThickness =
                    std::max(static_cast<double>(workingState.layerThicknessMeters[layerIndex][cellIndex]), 0.0);
                crustalThickness += layerThickness;
                crustalMass += layerThickness *
                               computeLayerDensityKilogramsPerCubicMeter(workingState, lookup, layerIndex, cellIndex);
            }
            thinShellInputsOut.crustalThicknessMeters[cellIndex] = crustalThickness;
            thinShellInputsOut.crustalDensityKilogramsPerCubicMeter[cellIndex] =
                crustalThickness > 0.0 ? (crustalMass / crustalThickness) : mantleDensity;
            thinShellInputsOut.upperMantleDensityKilogramsPerCubicMeter[cellIndex] = mantleDensity;
            thinShellInputsOut.lithosphereThicknessMeters[cellIndex] =
                std::max({conductiveThickness, crustalThickness, minimumThinShellThicknessMeters});
            thermalLithosphereThicknessesOut[cellIndex] =
                std::max(conductiveThickness, minimumThinShellThicknessMeters);
            thinShellInputsOut.intactYieldStressPascals[cellIndex] = std::max(intactYield, 1.0e5);
            thinShellInputsOut.intactCreepViscosityPascalSeconds[cellIndex] =
                std::max(intactCreep, safeAsthenosphereViscosity);
            thinShellInputsOut.fluidMobilityFactors[cellIndex] = std::clamp(fluidMobility, 0.0, 1.0);
            thinShellInputsOut.negativeBuoyancyMassPerSquareMeter[cellIndex] =
                computeCellNegativeBuoyancyMassPerSquareMeter(workingState, lookup, cellIndex, mantleDensity);
            const double safeGravity = std::max(gravity, 0.1);
            const double safeMantleDensity = std::max(mantleDensity, 1.0);
            const double bakedImpactReliefMeters =
                cellIndex < workingState.impactCatalog.cellBakedImpactReliefMeters.size()
                    ? static_cast<double>(workingState.impactCatalog.cellBakedImpactReliefMeters[cellIndex])
                    : 0.0;
            // Drive thin-shell crustal gravitational potential energy strictly from Airy crustal thickness/density
            // buoyancy (matching the Kaus et al. 2010 FSSA operator in BuildThinShellPlateOperator) rather than
            // double-counting mantle dynamic topography already transmitted via basal mantle viscous drag.
            thinShellInputsOut.surfaceElevationMeters[cellIndex] =
                (crustalThickness - (crustalMass / safeMantleDensity)) + bakedImpactReliefMeters;
            thinShellInputsOut.surfaceGravityMetersPerSecondSquared[cellIndex] = safeGravity;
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
            thinShellInputsOut.midLithosphereTemperatureKelvin[cellIndex] =
                0.5 * (skinTemperature + solidLithosphereBaseTemperature);
            upperMantleTemperaturesOut[cellIndex] = mantleTemperature;
            upperMantleDensitiesOut[cellIndex] = safeMantleDensity;
            // Physical mantle dynamic topography Delta_h_dyn = sigma_rr / (rho_mantle * g) from viscosity-stratified
            // Hager et al. (1985) upper-mantle radial normal stress, plus Parsons & Sclater (1977) / Turcotte &
            // Schubert (2014) conductive thermal lithospheric Pratt subsidence -0.5 * alpha * (T_m - T_s) * H_cond
            // (both modulated by solid lithospheric coherence; exact global zero-mean enforced below).
            const double solidLithosphereCoherence = 1.0 - std::clamp(fluidMobility, 0.0, 1.0);
            const double mantleThermalExpansion =
                (basementEquation != nullptr && basementEquation->thermalExpansionCoefficientPerKelvin > 0.0)
                    ? basementEquation->thermalExpansionCoefficientPerKelvin
                    : 3.0e-5;
            // Exact piecewise-linear integral of conductive thermal Pratt subsidence across the sub-crustal mantle
            // lithosphere below the Airy-compensated crust (Parsons & Sclater 1977; Jordan 1975; Turcotte & Schubert
            // 2014 Eq. 4.132): thin oceanic plates undergo full thermal subsidence and generate strong negative
            // thermal buoyancy, while thick buoyant crustal columns replace the shallow mantle thermal boundary layer
            // without double-counting the crustal depth interval.
            const double safeConductiveThickness = std::max(conductiveThickness, 0.0);
            const double subCrustalMantleThickness = std::max(0.0, safeConductiveThickness - crustalThickness);
            const double surfaceLayerThermalDeficitKelvin =
                std::max(0.0, solidLithosphereBaseTemperature - surfaceLayerTemperature);
            const double linearThermalDeficitKelvin =
                0.5 * std::max(0.0, solidLithosphereBaseTemperature - skinTemperature);
            const double thermalSubsidenceMeters = -mantleThermalExpansion *
                                                   (linearThermalDeficitKelvin + surfaceLayerThermalDeficitKelvin) *
                                                   subCrustalMantleThickness;
            // Exact depth-integrated thermal lithospheric ridge-push / cold-slab buoyancy force (Turcotte & Schubert
            // 2014 Eq. 6.382; Parsons & Richter 1980; Forsyth & Uyeda 1975): depends strictly on authoritative 3D
            // thermal boundary-layer cooling (independent of 2D crustal thickness) so it drives oceanic plates from hot
            // thin upwellings toward cold dense downwellings without artificially spreading convergent mountains.
            const double thermalLithosphereNegativeBuoyancyMass =
                solidLithosphereCoherence * safeMantleDensity * mantleThermalExpansion *
                ((2.0 / 3.0) * linearThermalDeficitKelvin + surfaceLayerThermalDeficitKelvin) * safeConductiveThickness;
            thinShellInputsOut.negativeBuoyancyMassPerSquareMeter[cellIndex] += thermalLithosphereNegativeBuoyancyMass;
            // Hager (1984) / Hager et al. (1985) / Hoggard et al. (2016) surface dynamic topography admittance (~0.35,
            // matching analytical surface normal-stress kernel 0.30-0.45 for a 30x-50x viscosity-stratified mantle and
            // Earth's ~+/-1.5-2.0 km long-wavelength mantle dynamic topography / subduction trench drawdown).
            constexpr double hagerDynamicTopographyAdmittance = 0.35;
            const double dynamicMantleMeters =
                (hagerDynamicTopographyAdmittance * dynamicPressure) / (safeMantleDensity * safeGravity);
            dynamicTopographyOut[cellIndex] =
                hasDynamicPressure ? (solidLithosphereCoherence * (dynamicMantleMeters + thermalSubsidenceMeters))
                                   : 0.0;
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

    if (hasDynamicPressure) {
        world::CompensatedSum weightedDynamicSum{};
        world::CompensatedSum solidAngleSum{};
        for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
            const double solidAngle = surfaceGrid.cellSolidAnglesSteradians[cellIndex];
            world::accumulate(weightedDynamicSum, solidAngle * dynamicTopographyOut[cellIndex]);
            world::accumulate(solidAngleSum, solidAngle);
        }
        const double totalSolidAngle = world::combined(solidAngleSum);
        const double meanDynamicTopography =
            totalSolidAngle > 0.0 ? (world::combined(weightedDynamicSum) / totalSolidAngle) : 0.0;
        if (meanDynamicTopography != 0.0) {
            for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
                dynamicTopographyOut[cellIndex] -= meanDynamicTopography;
            }
        }
    }
}

} // namespace derivean::simulation::crustalSurface
