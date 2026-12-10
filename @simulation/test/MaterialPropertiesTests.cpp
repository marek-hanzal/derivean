#include "material/constant/ThermodynamicConstants.hpp"
#include "material/fn/BlackbodyRadiation.hpp"
#include "material/fn/MaterialCatalog.hpp"
#include "material/fn/PhaseEquilibrium.hpp"
#include "material/type/MaterialIdentifier.hpp"

#include <cmath>
#include <cstdio>

namespace derivean::simulation::test {
namespace {

void requireCondition(int& failureCount, bool condition, const char* description) {
    if (!condition) {
        std::fprintf(stderr, "[FAIL] %s\n", description);
        ++failureCount;
    } else {
        std::printf("[PASS] %s\n", description);
    }
}

} // namespace

int runMaterialPropertiesTests() {
    int failureCount = 0;
    const auto moltenPeridotite = material::makeMoltenMaterial(material::MaterialIdentifier::Peridotite);
    const double viscosityCool = material::computeDynamicViscosityPascalSeconds(moltenPeridotite, 1600.0);
    const double viscosityHot = material::computeDynamicViscosityPascalSeconds(moltenPeridotite, 2400.0);
    requireCondition(failureCount, viscosityCool > viscosityHot * 100.0 && viscosityHot > 0.0,
                     "Giordano-Russell-Dingwell VFT viscosity increases strongly as molten silicate cools");

    const double waterViscosity =
        material::computeDynamicViscosityPascalSeconds(material::MaterialIdentifier::Water, 293.15);
    const double sandFrictionTangent = material::computeCoulombFrictionTangent(material::MaterialIdentifier::Sand);
    requireCondition(failureCount,
                     waterViscosity > 0.0008 && waterViscosity < 0.0012 && sandFrictionTangent > 0.60 &&
                         sandFrictionTangent < 0.70,
                     "Material catalog provides realistic Water Newtonian viscosity (~1e-3 Pa*s) and Sand Coulomb "
                     "friction (~tan 33 deg)");

    const auto waterViscosityAt = [](double temperatureKelvin) {
        return material::computeDynamicViscosityPascalSeconds(material::MaterialIdentifier::Water, temperatureKelvin);
    };
    // Pátek et al. (2009), Table 8 published verification values in Pa s.
    requireCondition(failureCount,
                     std::abs(waterViscosityAt(260.0) - 3058.36075e-6) < 1.0e-11 &&
                         std::abs(waterViscosityAt(298.15) - 889.996774e-6) < 1.0e-11 &&
                         std::abs(waterViscosityAt(375.0) - 276.207245e-6) < 1.0e-11 &&
                         waterViscosityAt(200.0) == waterViscosityAt(253.15) &&
                         waterViscosityAt(600.0) == waterViscosityAt(383.15),
                     "#146: Liquid-water viscosity matches IAPWS reference values and holds the interval endpoints");

    const material::LinearRgbColor colorCool = material::computeBlackbodyLinearRgb(1600.0);
    const material::LinearRgbColor colorHot = material::computeBlackbodyLinearRgb(2500.0);
    requireCondition(failureCount,
                     colorHot.redChannel > colorCool.redChannel && colorHot.greenChannel > colorCool.greenChannel,
                     "Planck blackbody emission intensity increases monotonically with temperature");

    const double flux2250 = material::computeRadiativeHeatFluxWattsPerSquareMeter(
        0.96, 2250.0, material::cosmicMicrowaveBackgroundTemperatureKelvin);
    const double expectedFlux2250 =
        0.96 * material::stefanBoltzmannConstantWattsPerSquareMeterKelvinFourth *
        (std::pow(2250.0, 4.0) - std::pow(material::cosmicMicrowaveBackgroundTemperatureKelvin, 4.0));
    requireCondition(failureCount, std::abs(flux2250 - expectedFlux2250) / expectedFlux2250 < 1.0e-14,
                     "Stefan-Boltzmann radiative flux matches sigma * epsilon * (T^4 - T_space^4) to 1e-14");

    const double waterAlbedo =
        material::computeSurfaceSolarAlbedo(material::getMaterialProperties(material::MaterialIdentifier::Water));
    const double iceAlbedo =
        material::computeSurfaceSolarAlbedo(material::getMaterialProperties(material::MaterialIdentifier::Ice));
    requireCondition(failureCount, iceAlbedo > waterAlbedo + 0.3 && waterAlbedo > 0.0 && iceAlbedo <= 0.95,
                     "Broadband solar albedo distinguishes high-albedo Ice from darker liquid Water");

    const auto waterProperties = material::getMaterialProperties(material::MaterialIdentifier::Water);
    const auto iceProperties = material::getMaterialProperties(material::MaterialIdentifier::Ice);
    const auto snowProperties = material::getMaterialProperties(material::MaterialIdentifier::Snow);
    const auto airProperties = material::getMaterialProperties(material::MaterialIdentifier::Air);
    const auto timberProperties = material::getMaterialProperties(material::MaterialIdentifier::Timber);
    const auto coalProperties = material::getMaterialProperties(material::MaterialIdentifier::Coal);
    const auto mossProperties = material::getMaterialProperties(material::MaterialIdentifier::Moss);
    const auto rockSaltProperties = material::getMaterialProperties(material::MaterialIdentifier::RockSalt);
    const auto limestoneProperties = material::getMaterialProperties(material::MaterialIdentifier::Limestone);

    const bool waterIceSnowFusionConsistent =
        std::abs(waterProperties.latentHeatFusionJoulesPerKilogram - 333550.0) <= 100.0 &&
        iceProperties.latentHeatFusionJoulesPerKilogram == waterProperties.latentHeatFusionJoulesPerKilogram &&
        snowProperties.latentHeatFusionJoulesPerKilogram == waterProperties.latentHeatFusionJoulesPerKilogram &&
        iceProperties.latentHeatFusionJoulesPerKilogram < 350000.0 &&
        std::abs(waterProperties.thermalEmissivity - 0.96) < 1.0e-9 &&
        std::abs(iceProperties.thermalEmissivity - 0.97) < 1.0e-9 &&
        std::abs(snowProperties.thermalEmissivity - 0.985) < 1.0e-9;
    requireCondition(failureCount, waterIceSnowFusionConsistent,
                     "#118: Water, Ice, and Snow share consistent 333.5 kJ/kg fusion enthalpy (Feistel 2003) and "
                     "cryosphere emissivities");

    const bool nonSilicatesHaveNoSilicateInheritance =
        airProperties.latentHeatFusionJoulesPerKilogram == 0.0 && airProperties.solidusTemperatureKelvin == 0.0 &&
        airProperties.vogelFulcherConstantB == 0.0 && iceProperties.vogelFulcherConstantB == 0.0 &&
        iceProperties.surfaceTensionNewtonsPerMeter == 0.0 && snowProperties.vogelFulcherConstantB == 0.0 &&
        timberProperties.latentHeatFusionJoulesPerKilogram == 0.0 && timberProperties.vogelFulcherConstantB == 0.0 &&
        coalProperties.latentHeatFusionJoulesPerKilogram == 0.0 && coalProperties.vogelFulcherConstantB == 0.0 &&
        mossProperties.latentHeatFusionJoulesPerKilogram == 0.0 && mossProperties.vogelFulcherConstantB == 0.0 &&
        rockSaltProperties.vogelFulcherConstantB == 0.0 && limestoneProperties.vogelFulcherConstantB == 0.0;
    requireCondition(failureCount, nonSilicatesHaveNoSilicateInheritance,
                     "#118: Non-silicate materials never silently inherit silicate fusion enthalpy, surface tension, "
                     "or VFT parameters");

    bool allCatalogEmissivitiesAndAlbedosValid = true;
    const std::size_t baseMaterialCount = static_cast<std::size_t>(material::MaterialIdentifier::BaseMaterialCount);
    for (std::size_t materialSlot = 0U; materialSlot < baseMaterialCount; ++materialSlot) {
        const auto identifier = static_cast<material::MaterialIdentifier>(materialSlot);
        const auto entryProperties = material::getMaterialProperties(identifier);
        const double entryAlbedo = material::computeSurfaceSolarAlbedo(entryProperties);
        if (identifier == material::MaterialIdentifier::Air) {
            if (entryProperties.thermalEmissivity != 0.0) {
                allCatalogEmissivitiesAndAlbedosValid = false;
            }
        } else if (entryProperties.thermalEmissivity < 0.80 || entryProperties.thermalEmissivity > 0.99 ||
                   entryAlbedo < 0.0 || entryAlbedo > 0.95) {
            allCatalogEmissivitiesAndAlbedosValid = false;
        }
    }
    requireCondition(
        failureCount, allCatalogEmissivitiesAndAlbedosValid,
        "#118: Every base material catalog entry has physically bounded thermal emissivity and solar albedo");

    const auto moltenBasalt = material::makeMoltenMaterial(material::MaterialIdentifier::Basalt);
    const auto moltenAndesite = material::makeMoltenMaterial(material::MaterialIdentifier::Andesite);
    const auto moltenGranite = material::makeMoltenMaterial(material::MaterialIdentifier::Granite);
    const auto moltenRhyolite = material::makeMoltenMaterial(material::MaterialIdentifier::Rhyolite);
    const double viscosityPeridotite1600 = material::computeDynamicViscosityPascalSeconds(moltenPeridotite, 1600.0);
    const double viscosityBasalt1600 = material::computeDynamicViscosityPascalSeconds(moltenBasalt, 1600.0);
    const double viscosityAndesite1600 = material::computeDynamicViscosityPascalSeconds(moltenAndesite, 1600.0);
    const double viscosityGranite1600 = material::computeDynamicViscosityPascalSeconds(moltenGranite, 1600.0);
    const double viscosityRhyolite1600 = material::computeDynamicViscosityPascalSeconds(moltenRhyolite, 1600.0);
    const auto graniteProperties = material::getMaterialProperties(material::MaterialIdentifier::Granite);
    const auto basaltProperties = material::getMaterialProperties(material::MaterialIdentifier::Basalt);
    const auto peridotiteProperties = material::getMaterialProperties(material::MaterialIdentifier::Peridotite);
    requireCondition(
        failureCount,
        viscosityPeridotite1600 > 0.5 && viscosityPeridotite1600 < viscosityBasalt1600 &&
            viscosityBasalt1600 < viscosityAndesite1600 && viscosityAndesite1600 < viscosityGranite1600 &&
            viscosityGranite1600 < viscosityRhyolite1600 && peridotiteProperties.vogelFulcherConstantA == -4.55 &&
            basaltProperties.vogelFulcherConstantA == -4.55 && graniteProperties.vogelFulcherConstantA == -4.55 &&
            peridotiteProperties.vogelFulcherConstantB < basaltProperties.vogelFulcherConstantB &&
            basaltProperties.vogelFulcherConstantB < graniteProperties.vogelFulcherConstantB &&
            peridotiteProperties.vogelFulcherConstantC > basaltProperties.vogelFulcherConstantC &&
            basaltProperties.vogelFulcherConstantC > graniteProperties.vogelFulcherConstantC,
        "#118: Giordano et al. (2008) Table 1 VFT melts are strictly monotonic Peridotite < Basalt < Andesite < "
        "Granite < Rhyolite");

    const bool thermodynamicParentConsistent =
        material::resolveThermodynamicMaterialIdentifier(material::MaterialIdentifier::Water) ==
            material::MaterialIdentifier::Water &&
        material::resolveThermodynamicMaterialIdentifier(material::MaterialIdentifier::Ice) ==
            material::MaterialIdentifier::Water &&
        material::resolveThermodynamicMaterialIdentifier(material::MaterialIdentifier::Basalt) == moltenBasalt &&
        material::resolveThermodynamicMaterialIdentifier(moltenBasalt) == moltenBasalt &&
        std::abs(material::computeSpecificEnthalpyEquivalentKelvin(280.0, material::MaterialIdentifier::Water) -
                 material::computeSpecificEnthalpyEquivalentKelvin(280.0, material::MaterialIdentifier::Ice)) < 1.0e-12;
    requireCondition(
        failureCount, thermodynamicParentConsistent,
        "#118: Water and Ice resolve to identical thermodynamic parent and enthalpy scale across phase transitions");
    return failureCount;
}

} // namespace derivean::simulation::test
