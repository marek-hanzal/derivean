#pragma once

#include "planet-probe/fn/SilicateProfile.hpp"
#include "planet-surface-map/schema/PlanetSurfaceMap.hpp"
#include "ui/binding/fn/SetDocumentElementText.hpp"
#include "world-balance/schema/PortionAddress.hpp"

#include <format>

namespace derivean::application::ui {

inline void clearSilicateProfile(Rml::ElementDocument& document) {
    setDocumentElementText(document, "material-phase", "");
    setDocumentElementText(document, "material-oxides", "");
    setDocumentElementText(document, "material-density", "");
    setDocumentElementText(document, "material-viscosity", "");
}

inline void publishSilicateProfile(Rml::ElementDocument& document, const render::world::PlanetSurfaceMap& map,
                                   const world::MaterialView& view, const world::PortionAddress& address) {
    const auto* stationary = std::get_if<world::VolumeAddress>(&address.owner);
    const auto shell = map.silicateShells.find(view.owner.root[2]);
    if (!stationary || *stationary != view.owner || shell == map.silicateShells.end()) {
        return clearSilicateProfile(document);
    }
    const auto profile = simulation::planet::silicateProfile(view, address.ordinal, shell->second,
                                                             map.referencePotentialTemperatureKelvin);
    if (!profile) {
        return clearSilicateProfile(document);
    }
    const auto phase =
        std::format("Dry model · {:.1f} K · {:.1f}% melt by mass · {:.4g} GPa", profile->phase.temperatureKelvin,
                    100. * profile->phase.meltFraction, profile->samplePressurePascals / 1.e9);
    setDocumentElementText(document, "material-phase", phase.c_str());
    std::string oxides = "MgO + FeO + SiO₂ · comparison unavailable";
    if (profile->oxideComparison) {
        const auto& balance = *profile->oxideComparison;
        const auto& condensed = balance.condensed;
        oxides = std::format("Oxides · {:.1f}% of mass · {:.1f}% melt · U {:.2f} MJ/kg",
                             100. * balance.coveredMassFraction, 100. * balance.liquidMassFraction,
                             condensed.internalEnergyJoules / (condensed.massKilograms * 1.e6));
        oxides += balance.extrapolatedMagnesiaMeltingCurve       ? " · MgO extrapolated"
                  : balance.extrapolatedFerrousOxideMeltingCurve ? " · FeO extrapolated"
                                                                 : " · MgO + FeO + SiO₂";
    }
    setDocumentElementText(document, "material-oxides", oxides.c_str());
    std::string density = "Stored density unavailable";
    if (profile->storedDensityKilogramsPerCubicMeter) {
        density = std::format("Stored {:.1f} kg/m³", *profile->storedDensityKilogramsPerCubicMeter);
    }
    if (profile->dryDensityKilogramsPerCubicMeter) {
        density += std::format(" · Dry {:.1f} kg/m³", *profile->dryDensityKilogramsPerCubicMeter);
        if (profile->fixedCrystalAssemblage) {
            density += " · Fixed minerals";
        }
        if (profile->extrapolatedLiquidPressure) {
            density += " · Melt extrapolated";
        }
    }
    setDocumentElementText(document, "material-density", density.c_str());
    std::string viscosity = "Viscosity unavailable";
    if (profile->response.liquidViscosityPascalSeconds) {
        viscosity =
            std::format("Liquid viscosity (H as H₂O) · {:.4g} Pa·s{}", *profile->response.liquidViscosityPascalSeconds,
                        profile->response.extrapolatedLiquidViscosity ? " (extrapolated)" : "");
    }
    setDocumentElementText(document, "material-viscosity", viscosity.c_str());
}

} // namespace derivean::application::ui
