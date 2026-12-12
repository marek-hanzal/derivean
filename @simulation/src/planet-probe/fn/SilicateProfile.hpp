#pragma once

#include "interior/schema/MantleShell.hpp"
#include "planet-probe/schema/SilicateProfile.hpp"
#include "world-material/schema/MaterialView.hpp"

namespace derivean::simulation::planet {

// The selected portion supplies the stocks. Its current position supplies the pressure reference.
[[nodiscard]] std::optional<SilicateProfile> silicateProfile(const world::MaterialView& view, std::size_t ordinal,
                                                             const interior::MantleShell& shell,
                                                             double referencePotentialTemperatureKelvin);

} // namespace derivean::simulation::planet
