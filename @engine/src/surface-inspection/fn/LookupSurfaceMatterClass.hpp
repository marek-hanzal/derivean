#pragma once

#include "string-identifier/fn/StringIdentifierOperations.hpp"
#include "string-identifier/schema/StringIdentifier.hpp"
#include "surface-inspection/constant/SurfaceMatterClassLabels.hpp"
#include "surface-relief/constant/SurfaceMatterClassConstants.hpp"

#include <cstdint>
#include <optional>
#include <string_view>

namespace derivean::engine::surfaceInspection {

// O(1) compile-time 64-bit StringIdentifier lookup for the canonical 28-row surface matter inventory.
[[nodiscard]] constexpr std::optional<std::uint8_t> findSurfaceMatterClassByStringIdentifier(
    stringIdentifier::StringIdentifier identifier) noexcept {
    using namespace surfaceExplorer;
    switch (identifier.value) {
    case surfaceMatterClassDescriptors[surfaceMatterClassIgneousGranite].stableKeyIdentifier.value:
        return surfaceMatterClassIgneousGranite;
    case surfaceMatterClassDescriptors[surfaceMatterClassSandstoneSedimentary].stableKeyIdentifier.value:
        return surfaceMatterClassSandstoneSedimentary;
    case surfaceMatterClassDescriptors[surfaceMatterClassMaficCrystalline].stableKeyIdentifier.value:
        return surfaceMatterClassMaficCrystalline;
    case surfaceMatterClassDescriptors[surfaceMatterClassCarbonateLimestone].stableKeyIdentifier.value:
        return surfaceMatterClassCarbonateLimestone;
    case surfaceMatterClassDescriptors[surfaceMatterClassShaleFine].stableKeyIdentifier.value:
        return surfaceMatterClassShaleFine;
    case surfaceMatterClassDescriptors[surfaceMatterClassEvaporiteSalt].stableKeyIdentifier.value:
        return surfaceMatterClassEvaporiteSalt;
    case surfaceMatterClassDescriptors[surfaceMatterClassTalusScree].stableKeyIdentifier.value:
        return surfaceMatterClassTalusScree;
    case surfaceMatterClassDescriptors[surfaceMatterClassSoilClayLoam].stableKeyIdentifier.value:
        return surfaceMatterClassSoilClayLoam;
    case surfaceMatterClassDescriptors[surfaceMatterClassSandAeolian].stableKeyIdentifier.value:
        return surfaceMatterClassSandAeolian;
    case surfaceMatterClassDescriptors[surfaceMatterClassOrganicTurfMoss].stableKeyIdentifier.value:
        return surfaceMatterClassOrganicTurfMoss;
    case surfaceMatterClassDescriptors[surfaceMatterClassSnowFirn].stableKeyIdentifier.value:
        return surfaceMatterClassSnowFirn;
    case surfaceMatterClassDescriptors[surfaceMatterClassGlacialBlueIce].stableKeyIdentifier.value:
        return surfaceMatterClassGlacialBlueIce;
    case surfaceMatterClassDescriptors[surfaceMatterClassMoltenSilicateCrust].stableKeyIdentifier.value:
        return surfaceMatterClassMoltenSilicateCrust;
    case surfaceMatterClassDescriptors[surfaceMatterClassMetamorphicGneiss].stableKeyIdentifier.value:
        return surfaceMatterClassMetamorphicGneiss;
    case surfaceMatterClassDescriptors[surfaceMatterClassMetamorphicMarble].stableKeyIdentifier.value:
        return surfaceMatterClassMetamorphicMarble;
    case surfaceMatterClassDescriptors[surfaceMatterClassMetamorphicQuartzite].stableKeyIdentifier.value:
        return surfaceMatterClassMetamorphicQuartzite;
    case surfaceMatterClassDescriptors[surfaceMatterClassDarkSlate].stableKeyIdentifier.value:
        return surfaceMatterClassDarkSlate;
    case surfaceMatterClassDescriptors[surfaceMatterClassPeatHumus].stableKeyIdentifier.value:
        return surfaceMatterClassPeatHumus;
    case surfaceMatterClassDescriptors[surfaceMatterClassCarbonaceousCoalSeam].stableKeyIdentifier.value:
        return surfaceMatterClassCarbonaceousCoalSeam;
    case surfaceMatterClassDescriptors[surfaceMatterClassFerruginousLaterite].stableKeyIdentifier.value:
        return surfaceMatterClassFerruginousLaterite;
    case surfaceMatterClassDescriptors[surfaceMatterClassIronOxideHematite].stableKeyIdentifier.value:
        return surfaceMatterClassIronOxideHematite;
    case surfaceMatterClassDescriptors[surfaceMatterClassCrystallineQuartzVein].stableKeyIdentifier.value:
        return surfaceMatterClassCrystallineQuartzVein;
    case surfaceMatterClassDescriptors[surfaceMatterClassCopperSulfideOre].stableKeyIdentifier.value:
        return surfaceMatterClassCopperSulfideOre;
    case surfaceMatterClassDescriptors[surfaceMatterClassNativeMetalQuartzVein].stableKeyIdentifier.value:
        return surfaceMatterClassNativeMetalQuartzVein;
    case surfaceMatterClassDescriptors[surfaceMatterClassRiverCobbleGravel].stableKeyIdentifier.value:
        return surfaceMatterClassRiverCobbleGravel;
    case surfaceMatterClassDescriptors[surfaceMatterClassChalkTravertine].stableKeyIdentifier.value:
        return surfaceMatterClassChalkTravertine;
    case surfaceMatterClassDescriptors[surfaceMatterClassVolcanicTuffScoria].stableKeyIdentifier.value:
        return surfaceMatterClassVolcanicTuffScoria;
    case surfaceMatterClassDescriptors[surfaceMatterClassDesiccatedClayCrust].stableKeyIdentifier.value:
        return surfaceMatterClassDesiccatedClayCrust;
    default:
        return std::nullopt;
    }
}

[[nodiscard]] constexpr std::optional<std::uint8_t> findSurfaceMatterClassByKey(std::string_view stableKey) noexcept {
    const auto matched = findSurfaceMatterClassByStringIdentifier(stringIdentifier::hashStringIdentifier(stableKey));
    if (matched.has_value() && surfaceMatterClassDescriptors[*matched].stableKey == stableKey) {
        return matched;
    }
    return std::nullopt;
}

} // namespace derivean::engine::surfaceInspection
