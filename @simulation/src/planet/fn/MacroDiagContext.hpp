#pragma once

#include "geomorphology/type/MacroDiagnostics.hpp"

namespace derivean::planet {

struct Planet;

// Builds the read-only macro-geomorphology diagnostic view for a committed Planet snapshot.
geomorphology::MacroDiagInput planetMacroDiagInput(const Planet& planet);

} // namespace derivean::planet
