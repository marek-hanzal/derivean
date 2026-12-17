// Cohesive mantle-to-surface thin-shell coupling kernel (416 lines): barycentrically interpolates L_mantle fields,
// applies strictly local solid crustal lid shielding and modest Jordan/Pollack/Lenardic dehydrated continental keel
// physics, conservative C1 smoothing across coarse-to-fine strides, Turcotte & Schubert Eq. 6.382 thermal GPE, and
// Hager/Hoggard dynamic topography with exact zero mean.
#include "crustal-surface/fn/PopulateThinShellInputs.hpp"

#include "crustal-surface/fn/SmoothVoronoiScalarField.hpp"
#include "crustal-surface/fn/StratigraphyMultiSpeciesInventory.hpp"
#include "gravity/constant/NewtonianGravitationalConstant.hpp"
#include "matter/fn/ColumnGeometry.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "thermodynamics/fn/MaterialEvaluation.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <array>
#include <cmath>

namespace derivean::simulation::crustalSurface {
namespace {

constexpr double minimumThinShellThicknessMeters = 1000.0;
// Mature cratonic buoyant-crust thickness ramp [m] (Rudnick & Gao 2003; Moyen & Martin 2012) and modest local
// Jordan (1978) / Pollack (1986) / Lenardic et al. (2003) depleted continental tectosphere keel physics.
constexpr double cratonicOnsetBuoyantThicknessMeters = 4500.0;
constexpr double cratonicMatureBuoyantThicknessMeters = 11500.0;
constexpr double maximumCratonicKeelExtensionMeters = 50000.0;
constexpr double keelThermalReferenceDepthMeters = 100000.0;
constexpr double cratonicYieldStrengthBoostFactor = 0.75;                   // <= 1.75x dehydrated craton yield boost
constexpr double cratonicCreepViscosityLogarithmBoost = 2.0794415416798357; // ln(8) <= 8x keel creep boost
constexpr double maximumIntactCreepToAsthenosphereRatio = 1.0e4;

} // namespace

void populateThinShellInputs(const world::voronoiSphere::VoronoiSphereGrid& surfaceGrid,
                             const sphericalMultigrid::MantleToSurfaceGridMapping& mapping,
                             const world::MaterialFields& fields,
                             std::span<const thermodynamics::ThermodynamicState> states,
                             const SpeciesPropertyLookup& lookup, const MantleColumnCouplingInputs& mantleInputs,
                             const CrustalSurfaceState& workingState, ThinShellCellInputs& thinShellInputsOut,
                             std::vector<double>& upperMantleTemperaturesOut,
                             std::vector<double>& upperMantleDensitiesOut, std::vector<double>& dynamicTopographyOut,
                             std::vector<double>& thermalLithosphereThicknessesOut,
                             std::vector<double>* thermalNegativeBuoyancyMassOut, core::WorkQueue* workQueue) {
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
    thinShellInputsOut.basalDragCoefficientsPascalSecondsPerMeter.resize(cellCount);
    thinShellInputsOut.basalMantleVelocityEastMetersPerSecond.resize(cellCount);
    thinShellInputsOut.basalMantleVelocityNorthMetersPerSecond.resize(cellCount);
    thinShellInputsOut.lithosphereThicknessMeters.resize(cellCount);
    thinShellInputsOut.intactCreepViscosityPascalSeconds.resize(cellCount);
    thinShellInputsOut.intactYieldStressPascals.resize(cellCount);
    thinShellInputsOut.asthenosphereViscosityPascalSeconds.resize(cellCount);
    thinShellInputsOut.fluidMobilityFactors.resize(cellCount);
    thinShellInputsOut.crustalThicknessMeters.resize(cellCount);
    thinShellInputsOut.crustalDensityKilogramsPerCubicMeter.resize(cellCount);
    thinShellInputsOut.upperMantleDensityKilogramsPerCubicMeter.resize(cellCount);
    thinShellInputsOut.negativeBuoyancyMassPerSquareMeter.assign(cellCount, 0.0);
    thinShellInputsOut.thermalLithospherePotentialNewtonsPerMeter.resize(cellCount);
    thinShellInputsOut.surfaceElevationMeters.resize(cellCount);
    thinShellInputsOut.surfaceGravityMetersPerSecondSquared.resize(cellCount);
    thinShellInputsOut.midLithosphereTemperatureKelvin.resize(cellCount);
    upperMantleTemperaturesOut.resize(cellCount);
    upperMantleDensitiesOut.resize(cellCount);
    dynamicTopographyOut.resize(cellCount);
    thermalLithosphereThicknessesOut.resize(cellCount);
    if (thermalNegativeBuoyancyMassOut != nullptr) {
        thermalNegativeBuoyancyMassOut->resize(cellCount);
    }

    const bool hasDynamicPressure = mantleInputs.upperMantleDynamicPressurePascals.size() == mantleColumnCount;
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
                std::clamp((solidLithosphereBaseTemperature - 250.0 - authoritativeSkinTemperature) / 400.0, 0.0, 1.0);
            const double crustalLidThicknessFactor = std::clamp((crustalThickness - 6000.0) / 14000.0, 0.0, 1.0);
            const double clampedFluidMobility =
                rawFluidMobility * (1.0 - crustalThermalSolidity * crustalLidThicknessFactor);
            const double solidLithosphereCoherence = 1.0 - clampedFluidMobility;

            // Strictly local Jordan (1978) / Pollack (1986) / Lenardic et al. (2003) depleted continental tectosphere
            // keel: thermal keel survival depends strictly on local upper-mantle temperature vs. the basement rock's
            // local keel-depth solidus/liquidus (zero global planetary mean and zero double damage weakening; plastic
            // damage softening applies strictly once in EvaluateThinShellRheology).
            const double rawCompositionProgress =
                std::clamp((buoyantDifferentiatedThickness - cratonicOnsetBuoyantThicknessMeters) /
                               (cratonicMatureBuoyantThicknessMeters - cratonicOnsetBuoyantThicknessMeters),
                           0.0, 1.0);
            const double cratonCompositionFactor =
                rawCompositionProgress * rawCompositionProgress * (3.0 - 2.0 * rawCompositionProgress);
            double localThermalKeelSurvival = 1.0;
            if (basementEquation != nullptr) {
                const double keelReferencePressurePascals =
                    safeMantleDensity * safeGravity * keelThermalReferenceDepthMeters;
                const double keelSolidusKelvin =
                    thermodynamics::solidusTemperatureKelvin(*basementEquation, keelReferencePressurePascals);
                const double keelLiquidusKelvin =
                    thermodynamics::liquidusTemperatureKelvin(*basementEquation, keelReferencePressurePascals);
                const double meltingSpanKelvin = std::max(keelLiquidusKelvin - keelSolidusKelvin, 100.0);
                const double rawThermalErosion =
                    std::clamp((mantleTemperature - keelSolidusKelvin) / meltingSpanKelvin, 0.0, 1.0);
                const double smoothThermalErosion =
                    rawThermalErosion * rawThermalErosion * (3.0 - 2.0 * rawThermalErosion);
                localThermalKeelSurvival = 1.0 - smoothThermalErosion;
            }
            const double cratonicKeelFactor =
                cratonCompositionFactor * solidLithosphereCoherence * localThermalKeelSurvival;
            const double cratonicKeelMeters = cratonicKeelFactor * maximumCratonicKeelExtensionMeters;
            const double cratonYieldMultiplier = 1.0 + cratonicYieldStrengthBoostFactor * cratonicKeelFactor;
            const double cratonCreepMultiplier =
                cratonicKeelFactor > 0.0 ? std::exp(cratonicCreepViscosityLogarithmBoost * cratonicKeelFactor) : 1.0;
            const double crustalMeanDensity =
                crustalThickness > 0.0 ? (crustalMass / crustalThickness) : safeMantleDensity;

            thinShellInputsOut.crustalThicknessMeters[cellIndex] = crustalThickness;
            thinShellInputsOut.crustalDensityKilogramsPerCubicMeter[cellIndex] = crustalMeanDensity;
            thinShellInputsOut.upperMantleDensityKilogramsPerCubicMeter[cellIndex] = safeMantleDensity;
            thinShellInputsOut.lithosphereThicknessMeters[cellIndex] =
                std::max({conductiveThickness + cratonicKeelMeters, crustalThickness, minimumThinShellThicknessMeters});
            // Cold solid buoyant continental crust carries a conductive continental root up to ~56 km over cool
            // mantle (Jordan 1978; Chapman 1986; Rudnick & Gao 2003), thinning smoothly down to ~32 km where local
            // upper-mantle heating approaches the keel liquidus.
            const double continentalRootShieldCeilingMeters = 32000.0 + 24000.0 * localThermalKeelSurvival;
            const double protectedContinentalColumnMeters =
                buoyantDifferentiatedThickness +
                cratonCompositionFactor * std::max(crustalThickness - buoyantDifferentiatedThickness, 4000.0);
            const double buoyantContinentalShieldThickness =
                crustalThermalSolidity * std::min(protectedContinentalColumnMeters, continentalRootShieldCeilingMeters);
            const double coldSurfaceChillFloorMeters = 10000.0 * crustalThermalSolidity;
            thermalLithosphereThicknessesOut[cellIndex] =
                std::max({conductiveThickness + 0.5 * cratonicKeelMeters, buoyantContinentalShieldThickness,
                          coldSurfaceChillFloorMeters, minimumThinShellThicknessMeters});
            thinShellInputsOut.intactYieldStressPascals[cellIndex] =
                std::max(intactYield * cratonYieldMultiplier, 1.0e5);
            const double maximumBoundedCreepViscosity =
                maximumIntactCreepToAsthenosphereRatio * safeAsthenosphereViscosity;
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
                0.5 * (skinTemperature + solidLithosphereBaseTemperature);
            upperMantleTemperaturesOut[cellIndex] = mantleTemperature;
            upperMantleDensitiesOut[cellIndex] = safeMantleDensity;
            // Physical mantle dynamic topography Delta_h_dyn = sigma_rr / (rho_mantle * g) from viscosity-stratified
            // Hager et al. (1985) upper-mantle radial normal stress, plus Parsons & Sclater (1977) / Turcotte &
            // Schubert (2014) conductive thermal lithospheric Pratt subsidence -0.5 * alpha * (T_m - T_s) * H_cond
            // (both modulated by solid lithospheric coherence; exact global zero-mean enforced below).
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
            // Exact linear conductive thermal boundary-layer mass excess M_th = (1/2) * rho_m * alpha * (T_b - T_s) *
            // H_sub [kg/m^2] and depth-integrated oceanic ridge-push GPE potential Phi_th = (1/3) * g * H_sub * M_th
            // (Turcotte & Schubert 2014 Eq. 6.382; Parsons & Sclater 1977; Jordan 1978 isopycnic tectosphere):
            // computed strictly on the sub-crustal mantle thermal boundary layer (H_sub = max(0, H_cond - H_crust))
            // matching thermalSubsidenceMeters above, so neutrally buoyant continents do not carry fake oceanic thermal
            // slab-pull cliffs that explode into 360-degree moat rings around sub-continental mantle plumes.
            const double thermalLithosphereNegativeBuoyancyMass = solidLithosphereCoherence * safeMantleDensity *
                                                                  mantleThermalExpansion * linearThermalDeficitKelvin *
                                                                  subCrustalMantleThickness;
            thinShellInputsOut.thermalLithospherePotentialNewtonsPerMeter[cellIndex] =
                (1.0 / 3.0) * safeGravity * subCrustalMantleThickness * thermalLithosphereNegativeBuoyancyMass;
            if (thermalNegativeBuoyancyMassOut != nullptr) {
                (*thermalNegativeBuoyancyMassOut)[cellIndex] = thermalLithosphereNegativeBuoyancyMass;
            }
            // Hager (1984) / Hager et al. (1985) / Hoggard et al. (2016) surface dynamic topography admittance (~0.18,
            // matching observed Earth long-wavelength mantle dynamic topography amplitude ~+/-0.5-1.0 km so crustal
            // Airy isostasy and active-margin cordilleras dominate topography rather than smooth mantle plume swells).
            constexpr double hagerDynamicTopographyAdmittance = 0.18;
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

    // Conservative C1 smoothing across the L_mantle -> L_surface refinement stride (4 fine cells per coarse edge on
    // L=5 -> L=7): 6 conservative passes at alpha = 0.75 (sigma ~ 1.22 fine cells ~ 60 km) remove piecewise-linear
    // C0 Delaunay triangle-edge creases from upperMantleDensities, thermal ridge-push potential, and dynamic
    // topography while preserving full trench/ridge relief and conserving exact integrals (< 1e-15).
    const std::uint32_t coarseToFineSmoothingPasses =
        surfaceGrid.subdivisionLevel > mantleGrid.subdivisionLevel ? 6U : 0U;
    if (coarseToFineSmoothingPasses > 0U) {
        smoothVoronoiScalarFieldConservatively(surfaceGrid, upperMantleDensitiesOut, coarseToFineSmoothingPasses, 0.75,
                                               workQueue);
        smoothVoronoiScalarFieldConservatively(surfaceGrid,
                                               thinShellInputsOut.thermalLithospherePotentialNewtonsPerMeter,
                                               coarseToFineSmoothingPasses + 4U, 0.75, workQueue);
        thinShellInputsOut.upperMantleDensityKilogramsPerCubicMeter = upperMantleDensitiesOut;
    }

    if (hasDynamicPressure) {
        if (coarseToFineSmoothingPasses > 0U) {
            smoothVoronoiScalarFieldConservatively(surfaceGrid, dynamicTopographyOut, coarseToFineSmoothingPasses, 0.75,
                                                   workQueue);
        }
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
