#pragma once

#include "planet-probe/schema/SilicateProfile.hpp"

#include <nlohmann/json.hpp>

namespace derivean::simulation::planet {

[[nodiscard]] inline nlohmann::json describeSilicate(const SilicateProfile& profile) {
    nlohmann::json result{{"phaseBasis", "dry-peridotite-from-density-and-internal-energy"},
                          {"pressurePascals", profile.pressurePascals},
                          {"soundSpeedMetersPerSecond", profile.soundSpeedMetersPerSecond},
                          {"shellSamplePressurePascals", profile.samplePressurePascals},
                          {"shellReferenceDensityKilogramsPerCubicMeter", profile.shellDensityKilogramsPerCubicMeter},
                          {"storedDensityKilogramsPerCubicMeter", nullptr},
                          {"fixedCrystalAssemblage", profile.fixedCrystalAssemblage},
                          {"extrapolatedLiquidPressure", profile.extrapolatedLiquidPressure},
                          {"meltVolumeFraction", nullptr},
                          {"effectiveViscosityPascalSeconds", nullptr},
                          {"extrapolatedLiquidViscosity", nullptr},
                          {"dryDensityKilogramsPerCubicMeter", nullptr}};
    if (profile.dryVolume) {
        result["dryDensityKilogramsPerCubicMeter"] = profile.dryVolume->densityKilogramsPerCubicMeter;
        result["meltVolumeFraction"] = profile.dryVolume->meltVolumeFraction;
    }
    if (profile.viscosity) {
        result["effectiveViscosityPascalSeconds"] = profile.viscosity->effectivePascalSeconds;
        result["extrapolatedLiquidViscosity"] = profile.viscosity->extrapolatedLiquidViscosity;
    }
    if (profile.storedDensityKilogramsPerCubicMeter) {
        result["storedDensityKilogramsPerCubicMeter"] = *profile.storedDensityKilogramsPerCubicMeter;
    }
    return result;
}

} // namespace derivean::simulation::planet
