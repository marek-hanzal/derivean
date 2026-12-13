#pragma once

#include "planet-probe/fn/SilicateProfile.hpp"
#include "planet-surface-map/schema/PlanetSurfaceMap.hpp"
#include "ui/binding/fn/SetDocumentElementText.hpp"
#include "world-balance/schema/PortionAddress.hpp"

#include <algorithm>
#include <format>

namespace derivean::application::ui {

inline void clearSilicateProfile(Rml::ElementDocument& document) {
    setDocumentElementText(document, "material-phase", "");
    setDocumentElementText(document, "material-melt", "");
    setDocumentElementText(document, "material-viscosity", "");
    setDocumentElementText(document, "material-density", "");
}

inline void publishSilicateProfile(Rml::ElementDocument& document, const render::world::PlanetSurfaceMap& map,
                                   const world::MaterialView& view, const world::PortionAddress& address) {
    const auto* stationary = std::get_if<world::VolumeAddress>(&address.owner);
    if (!map.materials || !stationary || *stationary != view.owner) {
        return clearSilicateProfile(document);
    }
    const auto& ocean = map.materials->magmaOcean;
    const auto layer =
        std::ranges::find(ocean.layers, view.owner.root[2], &simulation::magma::MantleLayer::radialIndex);
    if (layer == ocean.layers.end()) {
        return clearSilicateProfile(document);
    }
    const auto profile = simulation::planet::silicateProfile(view, address.ordinal, layer->shell,
                                                             ocean.referencePotentialTemperatureKelvin);
    if (!profile) {
        return clearSilicateProfile(document);
    }
    const auto phase = std::format("Dry silicate · {:.1f} K · {:.4g} GPa", profile->phase.temperatureKelvin,
                                   profile->pressurePascals / 1.e9);
    setDocumentElementText(document, "material-phase", phase.c_str());
    auto melt = std::format("Melt · {:.2f}% by mass", 100. * profile->phase.meltFraction);
    melt += profile->dryVolume ? std::format(" · {:.2f}% by volume", 100. * profile->dryVolume->meltVolumeFraction)
                               : " · Volume unavailable";
    setDocumentElementText(document, "material-melt", melt.c_str());
    std::string viscosity = "Effective viscosity unavailable";
    if (profile->viscosity) {
        viscosity = std::format("Effective viscosity · {:.4g} Pa·s{}", profile->viscosity->effectivePascalSeconds,
                                profile->viscosity->extrapolatedLiquidViscosity ? " · Extrapolated" : "");
    }
    setDocumentElementText(document, "material-viscosity", viscosity.c_str());
    std::string density = "Stored density unavailable";
    if (profile->storedDensityKilogramsPerCubicMeter) {
        density = std::format("Stored {:.1f} kg/m³", *profile->storedDensityKilogramsPerCubicMeter);
    }
    if (profile->dryVolume) {
        density += std::format(" · Dry {:.1f} kg/m³", profile->dryVolume->densityKilogramsPerCubicMeter);
        if (profile->fixedCrystalAssemblage) {
            density += " · Fixed minerals";
        }
        if (profile->extrapolatedLiquidPressure) {
            density += " · Melt extrapolated";
        }
    } else {
        density += " · Dry model outside range";
    }
    setDocumentElementText(document, "material-density", density.c_str());
}

} // namespace derivean::application::ui
