#pragma once

#include <array>
#include <cstddef>

namespace derivean::simulation::chemistry {

enum Element : std::size_t {
    hydrogen,
    carbon,
    nitrogen,
    oxygen,
    fluorine,
    sodium,
    magnesium,
    aluminium,
    silicon,
    phosphorus,
    sulfur,
    chlorine,
    potassium,
    calcium,
    titanium,
    vanadium,
    chromium,
    manganese,
    iron,
    cobalt,
    nickel,
    copper,
    zinc,
    thorium,
    uranium,
    elementCount
};

inline constexpr std::array elementNames{
    "hydrogen",   "carbon", "nitrogen", "oxygen",    "fluorine", "sodium",   "magnesium", "aluminium", "silicon",
    "phosphorus", "sulfur", "chlorine", "potassium", "calcium",  "titanium", "vanadium",  "chromium",  "manganese",
    "iron",       "cobalt", "nickel",   "copper",    "zinc",     "thorium",  "uranium"};
static_assert(elementNames.size() == elementCount);

// Kilograms, regardless of bonding or phase.
using ElementMasses = std::array<double, elementCount>;

} // namespace derivean::simulation::chemistry
