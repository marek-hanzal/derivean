// Cohesive Slice 4.3 (#95) 3-layer Crust/Lithosphere/Asthenosphere separation, Shaw (1970) batch partitioning & mantle felsic mass reservoir, emergent Peridotite->Basalt->Granite differentiation, crust age resurfacing, and incremental Airy + thermal isostasy (404 lines).
#include "interior/fn/CrustalDifferentiationAndIsostasy.hpp"

#include "interior/fn/InteriorThermalEngine.hpp"
#include "material/fn/MaterialCatalog.hpp"
#include "material/fn/PhaseEquilibrium.hpp"

#include <algorithm>
#include <cmath>
#include <numbers>

namespace derivean::simulation::interior {

namespace {

double computeOneMinusExpMinus(double x) noexcept {
    if (x <= 0.0) {
        return 0.0;
    }
    if (x < 1.0e-4) {
        return x * (1.0 - x * (0.5 - x * (1.0 / 6.0)));
    }
    return -std::expm1(-x);
}

bool isSilicateMagmaRegime(material::MaterialIdentifier primaryFluidMaterial) noexcept {
    const auto baseMat = material::extractBaseMaterial(primaryFluidMaterial);
    return baseMat == material::MaterialIdentifier::Peridotite ||
           baseMat == material::MaterialIdentifier::Basalt ||
           baseMat == material::MaterialIdentifier::Andesite ||
           baseMat == material::MaterialIdentifier::Granite ||
           baseMat == material::MaterialIdentifier::Rhyolite ||
           baseMat == material::MaterialIdentifier::Komatiite ||
           baseMat == material::MaterialIdentifier::SilicateMagma;
}

} // namespace

double computeCrustBulkDensityKilogramsPerCubicMeter(
    const PlanetInteriorConfiguration& configuration,
    double crustFelsicFraction
) noexcept {
    const double rhoUltramafic = std::max(configuration.mantleReferenceAsthenosphereDensityKilogramsPerCubicMeter, 1000.0);
    const double rhoFelsic = std::max(configuration.felsicCrustReferenceDensityKilogramsPerCubicMeter, 1000.0);
    const double f = std::clamp(crustFelsicFraction, 0.0, 1.0);
    // Exact volume-conserving two-endmember harmonic mixture: 1/rho(f) = f/rho_felsic + (1-f)/rho_mantle.
    // f=0.0 -> 3300 kg/m^3 (Peridotite), f=0.50 -> 2958 kg/m^3 (Basalt), f=1.0 -> 2680 kg/m^3 (Granite) (Schon 2015).
    const double specificVolume = f / rhoFelsic + (1.0 - f) / rhoUltramafic;
    return 1.0 / std::max(specificVolume, 1.0e-12);
}

double computeInitialUpperMantleSourceMassKilogramsPerSquareMeter(
    const PlanetInteriorConfiguration& configuration
) noexcept {
    const double rhoMantle = std::max(configuration.mantleReferenceAsthenosphereDensityKilogramsPerCubicMeter, 1000.0);
    const double upperFraction = isTwoLayerMantleConvectionActive(configuration)
        ? std::clamp(configuration.upperMantleHeatCapacityFraction, 0.01, 0.99)
        : 1.0;
    const double upperThicknessMeters =
        std::max(configuration.mantleEffectiveThermalThicknessMeters, 1000.0) * upperFraction;
    return rhoMantle * upperThicknessMeters;
}

double computeInitialUpperMantleFelsicMassKilogramsPerSquareMeter(
    const PlanetInteriorConfiguration& configuration
) noexcept {
    // Primitive upper-mantle fertile felsic-component mass fraction f_m0 = 0.10 so Shaw (1970) equilibrium
    // batch partitioning with D_eff = f_m0 / (1 - f_m0) = 1/9 extracts f_ext = 0.50 Basalt on fresh mantle.
    constexpr double kPrimitiveMantleFelsicFraction = 0.10;
    return kPrimitiveMantleFelsicFraction * computeInitialUpperMantleSourceMassKilogramsPerSquareMeter(configuration);
}

double computeAsthenosphereLog10ViscosityPascalSeconds(
    const PlanetInteriorConfiguration& configuration,
    double upperMantleTemperatureKelvin
) noexcept {
    const double etaRef = std::max(configuration.mantleReferenceViscosityPascalSeconds, 1.0e15);
    const double log10Ref = std::log10(etaRef);
    const double thetaFk = std::max(configuration.mantleViscosityTemperatureScaleKelvin, 1.0);
    const double upperRefTemp = computeUpperMantleInitialReferenceTemperatureKelvin(configuration);
    const double deltaLog10 = -(upperMantleTemperatureKelvin - upperRefTemp) / (thetaFk * std::numbers::ln10);
    // Solid creeping asthenosphere bounded in [10^18, 10^25] Pa*s (Solomatov 2000; Turcotte & Schubert 2014).
    return std::clamp(log10Ref + deltaLog10, 18.0, 25.0);
}

double computeMechanicalLithosphereThicknessMeters(
    const PlanetInteriorConfiguration& configuration,
    double conductiveLidThicknessMeters,
    double chemicalCrustThicknessMeters,
    double surfaceTemperatureKelvin,
    double upperMantleTemperatureKelvin
) noexcept {
    const double safeLid = std::max(conductiveLidThicknessMeters, 0.0);
    const double safeChem = std::max(chemicalCrustThicknessMeters, 0.0);
    const double maxLith = std::max(configuration.maximumLithosphereThicknessMeters, 1.0);
    const double lithIsotherm = configuration.lithosphericIsothermTemperatureKelvin;

    // Conductive lithospheric isotherm depth: scales the chilled boundary lid to the 1473 K (1200 C)
    // mechanical strength isotherm and adds mechanically rigid mantle root beneath chemical crust (Turcotte & Schubert 2014).
    double thermalRigidDepth = 0.0;
    if (surfaceTemperatureKelvin < lithIsotherm) {
        const double denom = std::max(upperMantleTemperatureKelvin - surfaceTemperatureKelvin, 50.0);
        const double isothermRatio = std::clamp((lithIsotherm - surfaceTemperatureKelvin) / denom, 0.0, 1.5);
        thermalRigidDepth = safeLid * (1.0 + 0.35 * isothermRatio);
    }
    return std::clamp(std::max(safeChem, thermalRigidDepth), 0.0, maxLith);
}

material::MaterialIdentifier resolveDifferentiatedCrustLithology(
    material::MaterialIdentifier primaryFluidMaterial,
    double chemicalCrustThicknessMeters,
    double crustFelsicFraction
) noexcept {
    const auto baseSolid = material::extractBaseMaterial(primaryFluidMaterial);
    if (!isSilicateMagmaRegime(primaryFluidMaterial)) {
        return baseSolid;
    }
    // Preserve early chilled Peridotite crust before mature volcanic/felsic differentiation builds thick edifices.
    // Harmonic mixture: fresh mafic basalt enters at f=0.50 (rho=2958 kg/m^3); reworked felsic granite >= 0.70.
    if (chemicalCrustThicknessMeters >= 2000.0 && crustFelsicFraction >= 0.70) {
        return material::MaterialIdentifier::Granite;
    }
    if (chemicalCrustThicknessMeters >= 400.0 && crustFelsicFraction >= 0.30) {
        return material::MaterialIdentifier::Basalt;
    }
    return baseSolid;
}

double computeIsostaticElevationMeters(
    const PlanetInteriorConfiguration& configuration,
    double chemicalCrustThicknessMeters,
    double crustFelsicFraction,
    double lithosphereThicknessMeters,
    double surfaceTemperatureKelvin,
    double upperMantleTemperatureKelvin
) noexcept {
    const double upperRefTemp = computeUpperMantleInitialReferenceTemperatureKelvin(configuration);
    const double rhoCrust = computeCrustBulkDensityKilogramsPerCubicMeter(configuration, crustFelsicFraction);
    const double rhoMantle = std::max(configuration.mantleReferenceAsthenosphereDensityKilogramsPerCubicMeter, 1000.0);
    const double alphaM = std::max(configuration.mantleThermalExpansivityPerKelvin, 0.0);
    const double airyChemicalElevation =
        std::max(chemicalCrustThicknessMeters, 0.0) * ((rhoMantle - rhoCrust) / rhoMantle);
    const double dynamicPlumeSwell =
        alphaM * std::max(configuration.plumeDynamicSwellDepthMeters, 0.0) *
        (upperMantleTemperatureKelvin - upperRefTemp);
    const double thermalLithosphereSubsidence =
        alphaM * std::max(lithosphereThicknessMeters, 0.0) * 0.5 * std::max(0.0, upperRefTemp - surfaceTemperatureKelvin);
    return airyChemicalElevation + dynamicPlumeSwell - thermalLithosphereSubsidence;
}

CrustalIsostasyStepResult advanceCrustalDifferentiationAndIsostasy(
    const PlanetInteriorConfiguration& configuration,
    material::MaterialIdentifier primaryFluidMaterial,
    double previousConductiveLidThicknessMeters,
    double updatedConductiveLidThicknessMeters,
    double currentChemicalCrustThicknessMeters,
    double currentCrustFelsicFraction,
    double currentCrustAgeSeconds,
    double currentIsostaticElevationMeters,
    double currentBedrockElevationMeters,
    double surfaceTemperatureKelvin,
    double surfaceSolidFraction,
    double upperMantleTemperatureKelvin,
    double deltaSeconds,
    double currentMantleSourceMassDeltaKilogramsPerSquareMeter,
    double currentMantleFelsicMassDeltaKilogramsPerSquareMeter,
    double currentChemicalCrustMassKilogramsPerSquareMeter
) noexcept {
    CrustalIsostasyStepResult result{};
    const double maxChemCrust = std::max(configuration.maximumChemicalCrustThicknessMeters, 100.0);
    const double upperRefTemp = computeUpperMantleInitialReferenceTemperatureKelvin(configuration);
    const bool isSilicate = isSilicateMagmaRegime(primaryFluidMaterial);
    const double safeLid = std::max(updatedConductiveLidThicknessMeters, 0.0);
    double felsicFrac = std::clamp(currentCrustFelsicFraction, 0.0, 1.0);
    double crustAge = std::max(currentCrustAgeSeconds, 0.0);
    const double initialRhoCrust = computeCrustBulkDensityKilogramsPerCubicMeter(configuration, felsicFrac);

    // Shared mass/volume/composition authority (identical on CPU and GPU, #95): never destructively
    // clamp stored thickness on input without returning mass to the mantle; derive thickness strictly
    // from authoritative crust mass and harmonic bulk density.
    const double safeInputThickness = std::max(currentChemicalCrustThicknessMeters, 0.0);
    double crustMass = (currentChemicalCrustMassKilogramsPerSquareMeter >= 0.0 &&
                        (currentChemicalCrustMassKilogramsPerSquareMeter > 0.0 || safeInputThickness <= 0.0))
        ? currentChemicalCrustMassKilogramsPerSquareMeter
        : (safeInputThickness * initialRhoCrust);
    double chemCrust = crustMass / initialRhoCrust;
    double mantleSourceMassDelta = currentMantleSourceMassDeltaKilogramsPerSquareMeter;
    double mantleFelsicMassDelta = currentMantleFelsicMassDeltaKilogramsPerSquareMeter;
    double delaminatedRestiteMass = 0.0;
    const double initialMantleSourceMass = computeInitialUpperMantleSourceMassKilogramsPerSquareMeter(configuration);
    const double initialMantleFelsicMass = computeInitialUpperMantleFelsicMassKilogramsPerSquareMeter(configuration);
    constexpr double kFelsicMeltPartitionCoefficient = 1.0 / 9.0; // Shaw (1970): f_m=0.10 -> f_ext=0.50

    const double asthenosphereLog10Vis =
        computeAsthenosphereLog10ViscosityPascalSeconds(configuration, upperMantleTemperatureKelvin);

    if (!configuration.enableInteriorGeothermalHeat || !configuration.enableDifferentiationAndIsostasy || !isSilicate) {
        const double lithThickness = computeMechanicalLithosphereThicknessMeters(
            configuration, safeLid, chemCrust, surfaceTemperatureKelvin, upperMantleTemperatureKelvin
        );
        result.updatedChemicalCrustThicknessMeters = chemCrust;
        result.updatedChemicalCrustMassKilogramsPerSquareMeter = crustMass;
        result.updatedMantleSourceMassDeltaKilogramsPerSquareMeter = mantleSourceMassDelta;
        result.updatedMantleFelsicMassDeltaKilogramsPerSquareMeter = mantleFelsicMassDelta;
        result.delaminatedRestiteMassKilogramsPerSquareMeter = 0.0;
        result.updatedCrustFelsicFraction = felsicFrac;
        result.updatedCrustAgeSeconds = crustAge;
        result.updatedLithosphereThicknessMeters = lithThickness;
        result.updatedCrustBulkDensityKilogramsPerCubicMeter = initialRhoCrust;
        result.updatedAsthenosphereLog10ViscosityPascalSeconds = asthenosphereLog10Vis;
        result.updatedDynamicTopographyMeters = 0.0;
        result.updatedIsostaticElevationMeters = currentIsostaticElevationMeters;
        result.updatedBedrockElevationMeters = currentBedrockElevationMeters;
        result.resolvedSolidLithology = material::extractBaseMaterial(primaryFluidMaterial);
        return result;
    }

    if (deltaSeconds > 0.0) {
        const bool isLockedSolid = (surfaceSolidFraction >= material::rheologicalLockupSolidFraction);
        const double rhoFelsic = std::max(configuration.felsicCrustReferenceDensityKilogramsPerCubicMeter, 1000.0);
        const double rhoMantle = std::max(configuration.mantleReferenceAsthenosphereDensityKilogramsPerCubicMeter, 1000.0);

        // 1. Primary solidification extraction from freshly grown conductive lid (Mantle -> Crust).
        const double lidGrowth = std::max(0.0, safeLid - std::max(previousConductiveLidThicknessMeters, 0.0));
        const double primaryExtractMeters =
            isLockedSolid ? (std::clamp(configuration.primaryCrustExtractionFraction, 0.0, 1.0) * lidGrowth) : 0.0;

        // 2. Plume decompression volcanism / shield edifice emplacement above hot asthenosphere (McKenzie & Bickle 1988; Sleep 1990).
        double volcanicExtractMeters = 0.0;
        const double plumeExcessKelvin = std::max(0.0, upperMantleTemperatureKelvin - upperRefTemp);
        if (plumeExcessKelvin > 0.0 && configuration.plumeVolcanicExtractionRateMetersPerSecondAt100K > 0.0) {
            const double normThickness = std::min(chemCrust / maxChemCrust, 1.0);
            const double capTransmission = std::max(0.0, 1.0 - normThickness * normThickness);
            const double rawRate =
                configuration.plumeVolcanicExtractionRateMetersPerSecondAt100K *
                (plumeExcessKelvin / 100.0) * capTransmission;
            volcanicExtractMeters = std::min(rawRate * deltaSeconds, std::max(0.0, maxChemCrust - chemCrust - primaryExtractMeters));
        }

        // Remelting surface magma ocean returns both total and felsic crust mass back to the mantle source reservoir (#95).
        const bool activeSurfaceRemelt =
            (!isLockedSolid && surfaceTemperatureKelvin > configuration.crustSolidusTemperatureKelvin && crustMass > 0.0);
        if (activeSurfaceRemelt && volcanicExtractMeters <= 0.0) {
            const double remeltDecay = computeOneMinusExpMinus(deltaSeconds / (50.0 * 365.25 * 86400.0));
            const double returnedMass = (0.5 * remeltDecay) * crustMass;
            const double returnedFelsicMass = returnedMass * felsicFrac;
            crustMass -= returnedMass;
            mantleSourceMassDelta += returnedMass;
            mantleFelsicMassDelta += returnedFelsicMass;
            crustAge *= (1.0 - remeltDecay);
            chemCrust = crustMass / initialRhoCrust;
        }

        const double totalExtractMeters = std::max(0.0, primaryExtractMeters + volcanicExtractMeters);
        if (totalExtractMeters > 0.0) {
            const double availableMantleMass = std::max(0.0, initialMantleSourceMass + mantleSourceMassDelta);
            const double availableMantleFelsicMass = std::clamp(
                initialMantleFelsicMass + mantleFelsicMassDelta,
                0.0,
                availableMantleMass
            );
            const double availableMantleUltramaficMass = std::max(0.0, availableMantleMass - availableMantleFelsicMass);
            const double mantleFelsicFrac =
                (availableMantleMass > 1.0e-6) ? (availableMantleFelsicMass / availableMantleMass) : 0.0;

            // Shaw (1970) equilibrium batch partial-melting partitioning: primitive mantle (f_m = 0.10) yields
            // fresh basalt (f_ext = 0.50); remelted felsic crust enriches f_m (> 0.50); depleted mantle lowers f_ext.
            const double extractFelsicFracTarget = (mantleFelsicFrac > 0.0)
                ? std::clamp(
                      mantleFelsicFrac /
                          (mantleFelsicFrac + kFelsicMeltPartitionCoefficient * (1.0 - mantleFelsicFrac)),
                      0.0,
                      1.0
                  )
                : 0.0;
            const double rhoExtractTarget =
                computeCrustBulkDensityKilogramsPerCubicMeter(configuration, extractFelsicFracTarget);

            // Exact harmonic volume-conserving thickness cap: h_new = h_old + dM_f/rho_f + dM_u/rho_m <= maxChemCrust.
            const double remainingThicknessCapMeters = std::max(0.0, maxChemCrust - chemCrust);
            const double cappedExtractMeters = std::min(totalExtractMeters, remainingThicknessCapMeters);
            double extractedMass = std::min(cappedExtractMeters * rhoExtractTarget, availableMantleMass);
            if (extractedMass > 0.0) {
                const double minFelsicMass = std::max(0.0, extractedMass - availableMantleUltramaficMass);
                const double maxFelsicMass = std::min(extractedMass, availableMantleFelsicMass);
                double extractedFelsicMass = std::clamp(
                    extractedMass * extractFelsicFracTarget,
                    minFelsicMass,
                    maxFelsicMass
                );
                const double addedThicknessMeters =
                    extractedFelsicMass / rhoFelsic + (extractedMass - extractedFelsicMass) / rhoMantle;
                if (addedThicknessMeters > remainingThicknessCapMeters && addedThicknessMeters > 1.0e-12) {
                    const double volumeScale = remainingThicknessCapMeters / addedThicknessMeters;
                    extractedMass *= volumeScale;
                    extractedFelsicMass *= volumeScale;
                }
                if (extractedMass > 0.0) {
                    const double oldCrustMass = crustMass;
                    const double newCrustMass = oldCrustMass + extractedMass;
                    felsicFrac = std::clamp(
                        (oldCrustMass * felsicFrac + extractedFelsicMass) / newCrustMass,
                        0.0,
                        1.0
                    );
                    // Active volcanic emplacement resurfaces the column, resetting age proportionally to mass fraction.
                    const double survivingFraction = oldCrustMass / newCrustMass;
                    crustAge = (crustAge + deltaSeconds) * survivingFraction;
                    crustMass = newCrustMass;
                    mantleSourceMassDelta -= extractedMass;
                    mantleFelsicMassDelta -= extractedFelsicMass;
                } else if (isLockedSolid) {
                    crustAge += deltaSeconds;
                }
            } else if (isLockedSolid) {
                crustAge += deltaSeconds;
            }
        } else if (isLockedSolid) {
            crustAge += deltaSeconds;
        } else {
            crustAge = 0.0;
        }

        // Update thickness before reworking threshold check.
        const double preReworkRho = computeCrustBulkDensityKilogramsPerCubicMeter(configuration, felsicFrac);
        chemCrust = crustMass / preReworkRho;

        // 3. Basal crustal anatexis + dense ultramafic restite delamination (Taylor & McLennan 1985; Hawkesworth & Kemp 2006).
        //    Strictly conserves BOTH total silicate mass (M_crust + M_mantle_source == const) and felsic component mass
        //    (M_felsic = f * M_crust == const) by returning pure ultramafic restite (f_restite = 0) to the mantle.
        if (chemCrust >= configuration.crustalReworkingThresholdThicknessMeters &&
            upperMantleTemperatureKelvin > configuration.crustalReworkingTemperatureThresholdKelvin &&
            configuration.crustalReworkingTimescaleSeconds > 0.0 &&
            felsicFrac > 1.0e-6) {
            const double thermalDrive = std::clamp(
                (upperMantleTemperatureKelvin - configuration.crustalReworkingTemperatureThresholdKelvin) / 150.0,
                0.0,
                3.0
            );
            const double thicknessDrive = std::clamp(
                (chemCrust - configuration.crustalReworkingThresholdThicknessMeters) / 6000.0,
                0.15,
                2.0
            );
            const double reworkFactor = computeOneMinusExpMinus(
                (deltaSeconds / configuration.crustalReworkingTimescaleSeconds) * thermalDrive * thicknessDrive
            );
            constexpr double kTargetEvolvedFelsicFraction = 0.85;
            if (felsicFrac < kTargetEvolvedFelsicFraction) {
                const double updatedFelsicFrac = felsicFrac + reworkFactor * (kTargetEvolvedFelsicFraction - felsicFrac);
                const double conservedFelsicMass = crustMass * felsicFrac;
                const double reworkedCrustMass = conservedFelsicMass / updatedFelsicFrac;
                delaminatedRestiteMass = std::max(0.0, crustMass - reworkedCrustMass);
                crustMass = reworkedCrustMass;
                mantleSourceMassDelta += delaminatedRestiteMass;
                felsicFrac = updatedFelsicFrac;
            }
        }
    }

    const double rhoCrust = computeCrustBulkDensityKilogramsPerCubicMeter(configuration, felsicFrac);
    chemCrust = crustMass / rhoCrust;
    const double lithThickness = computeMechanicalLithosphereThicknessMeters(
        configuration, safeLid, chemCrust, surfaceTemperatureKelvin, upperMantleTemperatureKelvin
    );
    const double rhoMantle = std::max(configuration.mantleReferenceAsthenosphereDensityKilogramsPerCubicMeter, 1000.0);
    const double alphaM = std::max(configuration.mantleThermalExpansivityPerKelvin, 0.0);

    // 4. Airy chemical isostatic buoyancy + dynamic asthenospheric plume swell - thermal lithospheric subsidence
    //    (Airy 1855; Turcotte & Schubert 2014 Ch. 2 & 4; Sleep 1990).
    //    Apply incrementally onto currentBedrockElevationMeters so pre-existing baseline topography is preserved.
    const double airyChemicalElevation = chemCrust * ((rhoMantle - rhoCrust) / rhoMantle);
    const double dynamicPlumeSwell =
        alphaM * std::max(configuration.plumeDynamicSwellDepthMeters, 0.0) *
        (upperMantleTemperatureKelvin - upperRefTemp);
    const double thermalLithosphereSubsidence =
        alphaM * lithThickness * 0.5 * std::max(0.0, upperRefTemp - surfaceTemperatureKelvin);
    const double newIsostaticElevation = airyChemicalElevation + dynamicPlumeSwell - thermalLithosphereSubsidence;
    const double maxRelief = std::max(configuration.maximumIsostaticReliefMeters, 100.0);
    const double totalBedrock = std::clamp(
        currentBedrockElevationMeters + (newIsostaticElevation - currentIsostaticElevationMeters),
        -maxRelief,
        maxRelief
    );

    result.updatedChemicalCrustThicknessMeters = chemCrust;
    result.updatedChemicalCrustMassKilogramsPerSquareMeter = crustMass;
    result.updatedMantleSourceMassDeltaKilogramsPerSquareMeter = mantleSourceMassDelta;
    result.updatedMantleFelsicMassDeltaKilogramsPerSquareMeter = mantleFelsicMassDelta;
    result.delaminatedRestiteMassKilogramsPerSquareMeter = delaminatedRestiteMass;
    result.updatedCrustFelsicFraction = felsicFrac;
    result.updatedCrustAgeSeconds = crustAge;
    result.updatedLithosphereThicknessMeters = lithThickness;
    result.updatedCrustBulkDensityKilogramsPerCubicMeter = rhoCrust;
    result.updatedAsthenosphereLog10ViscosityPascalSeconds = asthenosphereLog10Vis;
    result.updatedDynamicTopographyMeters = dynamicPlumeSwell;
    result.updatedIsostaticElevationMeters = newIsostaticElevation;
    result.updatedBedrockElevationMeters = totalBedrock;
    result.resolvedSolidLithology =
        resolveDifferentiatedCrustLithology(primaryFluidMaterial, chemCrust, felsicFrac);
    return result;
}

} // namespace derivean::simulation::interior
