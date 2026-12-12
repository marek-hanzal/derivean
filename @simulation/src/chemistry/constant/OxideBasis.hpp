#pragma once
#include "chemistry/schema/OxideFormula.hpp"

namespace derivean::simulation::chemistry {

// Reporting convention only. Iron is expressed as FeO, dissolved H and C as H2O and CO2.
// See "Formation chemistry" in docs/architecture.md for the alternate ferric endpoint.
inline constexpr auto oxideBasis = std::to_array<OxideFormula>({
    {hydrogen, "H2O", 2, 1},
    {carbon, "CO2", 1, 2},
    {sodium, "Na2O", 2, 1},
    {magnesium, "MgO", 1, 1},
    {aluminium, "Al2O3", 2, 3},
    {silicon, "SiO2", 1, 2},
    {phosphorus, "P2O5", 2, 5},
    {potassium, "K2O", 2, 1},
    {calcium, "CaO", 1, 1},
    {titanium, "TiO2", 1, 2},
    {chromium, "Cr2O3", 2, 3},
    {manganese, "MnO", 1, 1},
    {iron, "FeO", 1, 1},
    {cobalt, "CoO", 1, 1},
    {nickel, "NiO", 1, 1},
});

static_assert([] {
    std::array<bool, elementCount> assigned{};
    for (const auto& entry : oxideBasis) {
        if (entry.element == oxygen || assigned[entry.element] || !entry.elementAtoms || !entry.oxygenAtoms) {
            return false;
        }
        assigned[entry.element] = true;
    }
    return true;
}());

} // namespace derivean::simulation::chemistry
