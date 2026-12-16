#pragma once

#include "crustal-impacts/fn/ImpactCraterScaling.hpp"
#include "surface-bolides/constant/SurfaceBolideConstants.hpp"
#include "surface-bolides/schema/BolideMeteoriteClass.hpp"
#include "surface-bolides/schema/BolideMeteoriteProfile.hpp"
#include "surface-bolides/schema/UpcomingBolideForecast.hpp"

#include <cstdint>

namespace derivean::engine::surfaceBolides {

[[nodiscard]] constexpr bool isMetallicMeteoriteClass(BolideMeteoriteClass meteoriteClass) noexcept {
    return meteoriteClass == BolideMeteoriteClass::IronNickel ||
           meteoriteClass == BolideMeteoriteClass::StonyIronPallasite;
}

// Deterministically partitions metallic-iron EOS bolides (~85% Iron-Nickel, ~15% Stony-Iron Pallasite) and silicate
// EOS bolides (~50% Ordinary Chondrite, ~30% Carbonaceous Chondrite, ~20% Achondrite Breccia).
[[nodiscard]] inline BolideMeteoriteClass classifyBolideMeteorite(std::uint64_t eventIdentifier,
                                                                  bool isMetallicIron) noexcept {
    const std::uint64_t hashValue =
        simulation::crustalImpacts::advanceDeterministicImpactHash(eventIdentifier ^ 0x517CC1B727220A95ULL);
    const double subclassRoll = simulation::crustalImpacts::hashToUnitOpenClosedDouble(hashValue);
    if (isMetallicIron) {
        return subclassRoll < 0.15 ? BolideMeteoriteClass::StonyIronPallasite : BolideMeteoriteClass::IronNickel;
    }
    if (subclassRoll < 0.50) {
        return BolideMeteoriteClass::OrdinaryChondrite;
    }
    if (subclassRoll < 0.80) {
        return BolideMeteoriteClass::CarbonaceousChondrite;
    }
    return BolideMeteoriteClass::AchondriteBreccia;
}

// Respects an explicitly populated meteoriteClass while resolving legacy metallic fixtures that only set
// isMetallicIron = true.
[[nodiscard]] inline BolideMeteoriteClass resolveEffectiveBolideMeteoriteClass(
    const UpcomingBolideForecast& forecast) noexcept {
    if (forecast.isMetallicIron && !isMetallicMeteoriteClass(forecast.meteoriteClass)) {
        return classifyBolideMeteorite(forecast.eventIdentifier, true);
    }
    return forecast.meteoriteClass;
}

[[nodiscard]] constexpr BolideMeteoriteProfile describeBolideMeteoriteProfile(
    BolideMeteoriteClass meteoriteClass) noexcept {
    switch (meteoriteClass) {
    case BolideMeteoriteClass::IronNickel:
        return BolideMeteoriteProfile{
            .meteoriteClass = BolideMeteoriteClass::IronNickel,
            .shortLabel = "Fe-Ni Iron",
            .displayName = "Fe-Ni Iron Meteorite",
            .matteAlbedoRgb = {0.25f, 0.27f, 0.31f},
            .radiativeEmissivity = static_cast<float>(bolideMetallicIronRadiativeEmissivity),
            .hasMetallicIronPhase = true,
        };
    case BolideMeteoriteClass::StonyIronPallasite:
        return BolideMeteoriteProfile{
            .meteoriteClass = BolideMeteoriteClass::StonyIronPallasite,
            .shortLabel = "Pallasite",
            .displayName = "Stony-Iron Pallasite",
            .matteAlbedoRgb = {0.22f, 0.28f, 0.14f},
            .radiativeEmissivity = 0.68f,
            .hasMetallicIronPhase = true,
        };
    case BolideMeteoriteClass::CarbonaceousChondrite:
        return BolideMeteoriteProfile{
            .meteoriteClass = BolideMeteoriteClass::CarbonaceousChondrite,
            .shortLabel = "Carbonaceous",
            .displayName = "Carbonaceous Chondrite (CI/CM)",
            .matteAlbedoRgb = {0.036f, 0.035f, 0.037f},
            .radiativeEmissivity = 0.94f,
            .hasMetallicIronPhase = false,
        };
    case BolideMeteoriteClass::AchondriteBreccia:
        return BolideMeteoriteProfile{
            .meteoriteClass = BolideMeteoriteClass::AchondriteBreccia,
            .shortLabel = "Achondrite",
            .displayName = "Achondrite Breccia",
            .matteAlbedoRgb = {0.42f, 0.40f, 0.36f},
            .radiativeEmissivity = 0.88f,
            .hasMetallicIronPhase = false,
        };
    case BolideMeteoriteClass::OrdinaryChondrite:
    default:
        return BolideMeteoriteProfile{
            .meteoriteClass = BolideMeteoriteClass::OrdinaryChondrite,
            .shortLabel = "Chondrite",
            .displayName = "Ordinary Chondrite",
            .matteAlbedoRgb = {0.34f, 0.29f, 0.22f},
            .radiativeEmissivity = static_cast<float>(bolideSilicateRadiativeEmissivity),
            .hasMetallicIronPhase = false,
        };
    }
}

} // namespace derivean::engine::surfaceBolides
