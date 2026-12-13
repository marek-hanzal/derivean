#pragma once

#include "planet-probe/fn/DescribeOxideBalance.hpp"
#include "planet-probe/schema/SilicateProfile.hpp"

#include <nlohmann/json.hpp>

namespace derivean::simulation::planet {

[[nodiscard]] inline nlohmann::json describeSilicate(const SilicateProfile& profile) {
    nlohmann::json result{{"phaseBasis", "dry-peridotite-from-potential-enthalpy"},
                          {"shellSamplePressurePascals", profile.samplePressurePascals},
                          {"shellReferenceDensityKilogramsPerCubicMeter", profile.shellDensityKilogramsPerCubicMeter},
                          {"storedDensityKilogramsPerCubicMeter", nullptr},
                          {"homogeneousLiquid", nullptr},
                          {"oxideComparison", nullptr},
                          {"liquidViscosity", nullptr},
                          {"fixedCrystalAssemblage", profile.fixedCrystalAssemblage},
                          {"extrapolatedLiquidPressure", profile.extrapolatedLiquidPressure},
                          {"dryDensityKilogramsPerCubicMeter", nullptr}};
    if (profile.dryDensityKilogramsPerCubicMeter) {
        result["dryDensityKilogramsPerCubicMeter"] = *profile.dryDensityKilogramsPerCubicMeter;
    }
    if (profile.storedDensityKilogramsPerCubicMeter) {
        result["storedDensityKilogramsPerCubicMeter"] = *profile.storedDensityKilogramsPerCubicMeter;
    }
    if (profile.homogeneousLiquid) {
        const auto& liquid = *profile.homogeneousLiquid;
        const auto& properties = liquid.properties;
        auto& comparison = result["homogeneousLiquid"];
        comparison = {{"basis", "pyrolite-at-shell-pressure"},
                      {"extrapolatedThermalPressure", liquid.extrapolatedThermalPressure},
                      {"densityKilogramsPerCubicMeter", liquid.densityKilogramsPerCubicMeter},
                      {"relativeTo", "liquid-at-3500-K-and-zero-pressure"},
                      {"relativeInternalEnergyJoulesPerKilogram", liquid.relativeInternalEnergyJoulesPerKilogram},
                      {"relativeEnthalpyJoulesPerKilogram", liquid.relativeEnthalpyJoulesPerKilogram},
                      {"relativeEntropyJoulesPerKilogramKelvin", liquid.relativeEntropyJoulesPerKilogramKelvin},
                      {"isobaricHeatCapacityJoulesPerKilogramKelvin", properties.heatCapacityJoulesPerKilogramKelvin},
                      {"isothermalCompressibilityPerPascal", 1. / properties.isothermalBulkModulusPascals},
                      {"thermalExpansionPerKelvin", properties.thermalExpansionPerKelvin}};
        if (profile.storedDensityKilogramsPerCubicMeter) {
            comparison["requiredToStoredVolumeRatio"] =
                *profile.storedDensityKilogramsPerCubicMeter / liquid.densityKilogramsPerCubicMeter;
        }
    }
    if (profile.oxideComparison) {
        result["oxideComparison"] = describeOxideBalance(*profile.oxideComparison);
    }
    if (profile.response.liquidViscosityPascalSeconds) {
        result["liquidViscosity"] = {{"pascalSeconds", *profile.response.liquidViscosityPascalSeconds},
                                     {"extrapolated", profile.response.extrapolatedLiquidViscosity}};
    }
    return result;
}

} // namespace derivean::simulation::planet
