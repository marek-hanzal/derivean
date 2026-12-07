// Cohesive Slice 4.3 (#95) 3-layer Crust/Lithosphere/Asthenosphere separation, emergent Peridotite->Basalt->Granite differentiation, crust age resurfacing, and incremental Airy + thermal isostasy (291 lines).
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
    const double rhoMafic = std::max(configuration.maficCrustReferenceDensityKilogramsPerCubicMeter, 1000.0);
    const double rhoFelsic = std::max(configuration.felsicCrustReferenceDensityKilogramsPerCubicMeter, 1000.0);
    const double f = std::clamp(crustFelsicFraction, 0.0, 1.0);
    // Piecewise-linear petrophysical curve: 0.0 = Peridotite (3300), 0.25 = Basalt (2950), 1.0 = Granite (2680) (Schon 2015).
    if (f <= 0.25) {
        const double t = f * 4.0;
        return rhoUltramafic + t * (rhoMafic - rhoUltramafic);
    }
    const double t = (f - 0.25) / 0.75;
    return rhoMafic + t * (rhoFelsic - rhoMafic);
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
    if (chemicalCrustThicknessMeters >= 2000.0 && crustFelsicFraction >= 0.55) {
        return material::MaterialIdentifier::Granite;
    }
    if (chemicalCrustThicknessMeters >= 400.0 && crustFelsicFraction >= 0.15) {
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
    double deltaSeconds
) noexcept {
    CrustalIsostasyStepResult result{};
    const double maxChemCrust = std::max(configuration.maximumChemicalCrustThicknessMeters, 100.0);
    const double upperRefTemp = computeUpperMantleInitialReferenceTemperatureKelvin(configuration);
    const bool isSilicate = isSilicateMagmaRegime(primaryFluidMaterial);
    const double safeLid = std::max(updatedConductiveLidThicknessMeters, 0.0);
    double chemCrust = std::clamp(currentChemicalCrustThicknessMeters, 0.0, maxChemCrust);
    double felsicFrac = std::clamp(currentCrustFelsicFraction, 0.0, 1.0);
    double crustAge = std::max(currentCrustAgeSeconds, 0.0);

    const double asthenosphereLog10Vis =
        computeAsthenosphereLog10ViscosityPascalSeconds(configuration, upperMantleTemperatureKelvin);

    if (!configuration.enableInteriorGeothermalHeat || !configuration.enableDifferentiationAndIsostasy || !isSilicate) {
        const double lithThickness = computeMechanicalLithosphereThicknessMeters(
            configuration, safeLid, chemCrust, surfaceTemperatureKelvin, upperMantleTemperatureKelvin
        );
        result.updatedChemicalCrustThicknessMeters = chemCrust;
        result.updatedCrustFelsicFraction = felsicFrac;
        result.updatedCrustAgeSeconds = crustAge;
        result.updatedLithosphereThicknessMeters = lithThickness;
        result.updatedCrustBulkDensityKilogramsPerCubicMeter =
            computeCrustBulkDensityKilogramsPerCubicMeter(configuration, felsicFrac);
        result.updatedAsthenosphereLog10ViscosityPascalSeconds = asthenosphereLog10Vis;
        result.updatedDynamicTopographyMeters = 0.0;
        result.updatedIsostaticElevationMeters = currentIsostaticElevationMeters;
        result.updatedBedrockElevationMeters = currentBedrockElevationMeters;
        result.resolvedSolidLithology = material::extractBaseMaterial(primaryFluidMaterial);
        return result;
    }

    if (deltaSeconds > 0.0) {
        const bool isLockedSolid = (surfaceSolidFraction >= material::rheologicalLockupSolidFraction);
        // 1. Primary solidification extraction from freshly grown conductive lid (mafic basaltic melt, f = 0.25).
        const double lidGrowth = std::max(0.0, safeLid - std::max(previousConductiveLidThicknessMeters, 0.0));
        const double primaryExtract =
            isLockedSolid ? (std::clamp(configuration.primaryCrustExtractionFraction, 0.0, 1.0) * lidGrowth) : 0.0;

        // 2. Plume decompression volcanism / shield edifice emplacement above hot asthenosphere (McKenzie & Bickle 1988; Sleep 1990).
        double volcanicExtract = 0.0;
        const double plumeExcessKelvin = std::max(0.0, upperMantleTemperatureKelvin - upperRefTemp);
        if (plumeExcessKelvin > 0.0 && configuration.plumeVolcanicExtractionRateMetersPerSecondAt100K > 0.0) {
            const double normThickness = chemCrust / maxChemCrust;
            const double capTransmission = std::max(0.0, 1.0 - normThickness * normThickness);
            const double rawRate =
                configuration.plumeVolcanicExtractionRateMetersPerSecondAt100K *
                (plumeExcessKelvin / 100.0) * capTransmission;
            volcanicExtract = std::min(rawRate * deltaSeconds, std::max(0.0, maxChemCrust - chemCrust - primaryExtract));
        }

        // Remelting surface magma ocean erodes exposed thin primary crust and resets surface age.
        const bool activeSurfaceRemelt =
            (!isLockedSolid && surfaceTemperatureKelvin > configuration.crustSolidusTemperatureKelvin && chemCrust > 0.0);
        if (activeSurfaceRemelt && volcanicExtract <= 0.0) {
            const double remeltDecay = computeOneMinusExpMinus(deltaSeconds / (50.0 * 365.25 * 86400.0));
            chemCrust *= (1.0 - 0.5 * remeltDecay);
            crustAge *= (1.0 - remeltDecay);
        }

        const double totalAddedCrust = std::max(0.0, primaryExtract + volcanicExtract);
        if (totalAddedCrust > 0.0) {
            const double newChemCrust = std::min(maxChemCrust, chemCrust + totalAddedCrust);
            const double addedActual = std::max(0.0, newChemCrust - chemCrust);
            constexpr double kFreshMaficBasaltFelsicFraction = 0.25;
            if (newChemCrust > 1.0e-6) {
                felsicFrac = std::clamp(
                    (chemCrust * felsicFrac + addedActual * kFreshMaficBasaltFelsicFraction) / newChemCrust,
                    0.0,
                    1.0
                );
                // Active volcanic emplacement resurfaces the column, resetting age proportionally to erupted fraction.
                const double survivingFraction = chemCrust / newChemCrust;
                crustAge = (crustAge + deltaSeconds) * survivingFraction;
            }
            chemCrust = newChemCrust;
        } else if (isLockedSolid) {
            crustAge += deltaSeconds;
        } else {
            crustAge = 0.0;
        }

        // 3. Basal crustal anatexis / fractional reworking of thick reheated mafic crust toward felsic Granite proto-crust
        //    (Taylor & McLennan 1985; Hawkesworth & Kemp 2006).
        if (chemCrust >= configuration.crustalReworkingThresholdThicknessMeters &&
            upperMantleTemperatureKelvin > configuration.crustalReworkingTemperatureThresholdKelvin &&
            configuration.crustalReworkingTimescaleSeconds > 0.0) {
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
                felsicFrac += reworkFactor * (kTargetEvolvedFelsicFraction - felsicFrac);
            }
        }
    }

    const double lithThickness = computeMechanicalLithosphereThicknessMeters(
        configuration, safeLid, chemCrust, surfaceTemperatureKelvin, upperMantleTemperatureKelvin
    );
    const double rhoCrust = computeCrustBulkDensityKilogramsPerCubicMeter(configuration, felsicFrac);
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
